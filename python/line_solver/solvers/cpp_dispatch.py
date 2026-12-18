"""
Delegation to the C++ multiprecision solver (`line-cli`), for `options.lang='cpp'`.

Transport is subprocess + JSON, the SAME transport `jar_dispatch` uses for
lang='java':

    native model --(linemodel_io.save_model)--> model.json
        --> line-cli -f model.json -i json -s <solver> -a avg -o json
        --> {"avg": {...}} --(avg_matrices_from_results)--> result container

WHY A SUBPROCESS AND NOT AN EXTENSION MODULE. The C++ port's whole host boundary
is one function, `line::reg::api_invoke`, plus the CLI's model-solving path; a
nanobind module would call exactly the same code behind exactly the same JSON
conversion policy (`cpp/include/line/reg/api_json.h`). Starting with the
subprocess costs one process per solve and buys: no build-time dependency on the
Python headers, no ABI coupling, no wheel to publish per interpreter, and an
identical code path to the already-proven lang='java' route. An in-process
binding is a drop-in replacement for `_run_line_cli` when the numbers are worth
the packaging -- nothing above that function knows how the JSON arrived.

WHAT FALLS BACK AND WHAT DOES NOT. `lang='cpp'` is an assertion about what
produced the numbers, so this module degrades to native Python for exactly one
reason: NO BINARY CAN BE HAD ON THIS PLATFORM -- `line_cli_platform_tag()` knows
no build for this host triple, or the user refused the download. Every other
failure -- a construct the C++ analyzer refuses, a non-zero exit, unparseable
output, and since the fetch exists a DOWNLOAD THAT FAILED ON A PLATFORM THAT HAS
A BUILD -- is raised. Silently answering with a different engine than the one the
caller named would hide precisely the class of defect that cross-solver
comparison exists to find, and "absent" stopped meaning "impossible here" the
moment find_line_cli could fetch one.
"""

import json
import os
import platform
import shutil
import subprocess
import tempfile

import numpy as np

from .jar_dispatch import (_JavaAvgResult, _extract_json_object, _note_timed_out, _forward_if_overridden,
                           _get_model, _resolve_struct, avg_matrices_from_results,
                           _LN_COLS, _NATIVE_DEFAULT_ITER_MAX, _NATIVE_DEFAULT_ITER_TOL,
                           _NATIVE_DEFAULT_TOL, station_col_ranges_from_widths,
                           node_space_width_from_widths)
from line_solver.api.io.errors import LineExternalError, LineInputError, LineUnsupportedError
from line_solver.api.io.error_bridge import foreign_line_error
from line_solver import _timeutil


class LineCliNotAvailable(RuntimeError):
    """The `line-cli` binary could not be located or executed on this platform."""


# The C++ model-solving path's own method name set (`solve_model_dispatch`), which is
# NOT the JAR's: it has `ba`, which the JAR CLI's validateSolver lacks.
# Resolved here rather than through `jar_dispatch._solver_token` so an
# unsupported solver is refused with the reason that applies to THIS backend.
#
# `jmt` USED TO BE MISSING FROM THIS TABLE, with a comment saying the port did
# not carry it. It does: `line-cli -s jmt` drives JSIM through the same JMT jar
# this wrapper does, and its own `-s jmt -a prob` arm reads the simulation logs.
# The table is the authority for what lang='cpp' will accept, so a token absent
# from it makes the CLI's arm unreachable no matter what the CLI grows -- which
# is the decay this whole file's refusals are prone to. Checked against the
# CLI's own list, which is: mva, nc, ctmc, mam, ba, ssa, fluid, ldes, jmt, uq,
# env and lqns (its qns methods on a flat Network). `ldes` and `lqns` are
# deliberately still absent: the Python LDES and LQNS wrappers are ALREADY
# subprocess clients of the same external programs, so lang='cpp' there would
# name the backend they are on.
_CPP_SOLVER_TOKENS = {
    'MVA': 'mva',
    'NC': 'nc',
    'CTMC': 'ctmc',
    'MAM': 'mam',
    'FLUID': 'fluid',
    'FLD': 'fluid',
    'SSA': 'ssa',
    'BA': 'ba',
    'AG': 'ag',
    'AUTO': 'auto',
    'JMT': 'jmt',
}


def _cpp_solver_name(solver):
    """
    The solver's short name, with any `Solver` prefix stripped.

    getName() is NOT uniform across the native solvers: SolverMVA answers 'MVA'
    and SolverBA answers 'SolverBA'. Normalising here is what keeps the method name map
    keyed by the solver and not by that inconsistency.
    """
    name = None
    if hasattr(solver, 'getName'):
        name = solver.getName()
    if name is None:
        name = type(solver).__name__
    name = str(name)
    return name[6:] if name.upper().startswith('SOLVER') else name


def _cpp_token(solver):
    """Resolve the `line-cli -s` method name from a native solver instance."""
    name = _cpp_solver_name(solver)
    token = _CPP_SOLVER_TOKENS.get(str(name).upper())
    if token is None:
        raise LineUnsupportedError(
            "lang='cpp' is not available for solver '%s': the C++ model-solving path serves "
            "%s here. The LQNS and LDES wrappers are already subprocess clients of the same "
            "external programs, so lang='cpp' would name the backend they are on; and a "
            "LayeredNetwork goes through the layered path instead. Use lang='python' or "
            "lang='java'." % (name, ', '.join(sorted(set(_CPP_SOLVER_TOKENS.values())))), error_id='LINE:unsupported:Lang')
    return token


def cpp_unsupported(solver, method, reason):
    """
    Raise for a getter this bridge cannot serve, naming the getter and the reason.

    THE REASON IS THE POINT. It used to be one reason for every refusal --
    `line-cli` printed `-o json` for `-a avg` only -- and that is no longer true:
    every analysis the CLI implements now emits a payload, so what is left
    unreachable is unreachable for a SPECIFIC, per-getter cause, and collapsing
    those into "avg only" would tell a caller to stop asking for something the
    port may in fact be one arm away from answering. The three causes that
    actually arise:

    * the C++ port has no such function at all (the CTMC per-state `getProb`
      family and `getTranAvg`'s transient means used to be the examples, and are
      served now: `prob_*_via_cpp`, `tran_avg_via_cpp`);
    * the CLI arm exists but not for this solver (`-a prob` under MAM or SSA:
      only mva and nc have it);
    * the quantity would have to be computed here, from another engine's numbers,
      to be returned at all -- which is the one thing `lang='cpp'` may not do.
    """
    name = _cpp_solver_name(solver)
    raise LineUnsupportedError(
        "lang='cpp' cannot serve %s%s: %s. Use lang='python' or lang='java' for it."
        % (('Solver%s.' % name) if name else '', method, reason), error_id='LINE:unsupported:Lang')


# Kept as the old name so a caller that still imports it gets the same refusal
# with the same message shape; new call sites name their own reason.
def cpp_only_avg(solver, method, analysis=None):
    """Refuse a getter whose analysis the C++ CLI serves for other solvers only."""
    return cpp_unsupported(
        solver, method if analysis is None else '%s (-a %s)' % (method, analysis),
        "the C++ solver does not implement this analysis for this solver")


def _payload(results, analysis):
    """
    The payload of the analysis that was ASKED FOR, or a refusal naming what came.

    Every `line-cli` answer is keyed by its own `-a`, so this is also the check
    that the process answered the question the caller put: a payload under
    another key is a wrong answer, and reading it positionally would turn that
    into wrong numbers instead of an error.
    """
    if not isinstance(results, dict) or analysis not in results:
        raise LineExternalError(
            "line-cli did not answer -a %s (keys: %s)."
            % (analysis, list(results.keys()) if isinstance(results, dict) else type(results)), error_id='LINE:external:Cpp')
    p = results[analysis]
    if not isinstance(p, dict):
        raise LineExternalError("line-cli's -a %s payload is not an object (got %s)."
                           % (analysis, type(p)), error_id='LINE:external:Cpp')
    return p


def _assert_default_state(solver, what):
    """
    Refuse a state-dependent analysis whose initial state the wire cannot carry.

    THE SINGLE STATE NOW TRAVELS. `linemodel_save` emits the (stateSpace,
    statePrior) pair for every stateful node that carries a state, including the
    one-row space with prior [1] that `setState` and `initFromMarginal` leave,
    and the C++ `network_reader` stores it; `analyzer_detail::default_init_state`
    takes that row in preference to the default marking. So `-a prob`, the
    transient arms and a sampled trajectory all start where the caller put the
    jobs, and this used to refuse them all.

    WHAT IS STILL REFUSED IS A GENUINE DISTRIBUTION over several rows, AND ONLY
    ON THE ARMS THAT SEED ONE STATE. `analyzer_detail::init_state_index`, which
    `-a sample` walks from and `-a prob` reports about, takes the DEFAULT
    marking, so a prior over k > 1 states would be answered as one state under
    the name of a question about a mixture -- the silent substitution this guard
    exists to prevent.

    IT DOES NOT APPLY TO THE TRANSIENT ARMS. `solver_ctmc_transient_analyzer`
    seeds `analyzer_detail::init_state_distribution`, the product of the
    declared per-node priors over the enumerated space, and integrates the
    forward equation from it; every quantity it reports is linear in pi(t) and
    pi(t) in pi(0), so that single integration IS the reference's weighted sum
    over the prior's support. `-a tran`, `-a tranprob` and `-a tranreward`
    therefore take a mixture and must not be gated here.
    """
    model = _get_model(solver)
    named = []
    for node in list(model.get_nodes()):
        prior = getattr(node, '_state_prior', None)
        space = getattr(node, '_state_space', None)
        rows = 0
        if space is not None:
            space = np.atleast_2d(np.asarray(space))
            rows = space.shape[0] if space.size else 0
        if (prior is not None and np.asarray(prior).size > 1) or rows > 1:
            named.append(str(getattr(node, 'name', '?')))
    if named:
        raise LineUnsupportedError(
            "lang='cpp' cannot serve %s on a model whose initial state is a distribution over "
            "several states (%s): the C++ reader takes a one-row state space as the initial "
            "state and rebuilds the default marking for any other, so it would answer for one "
            "state under a question about a mixture. The reference weights the analysis over "
            "the prior's support; use lang='python' or lang='java' for it."
            % (what, ', '.join(named)), error_id='LINE:unsupported:Lang')


def analysis_via_cpp(solver, analysis, timeout=None, flags=None):
    """Run one non-average `line-cli` analysis and return its payload."""
    return _payload(solve_via_cpp(solver, analysis=analysis, timeout=timeout, flags=flags),
                    analysis)


# Host triple of the `line-cli` builds published under
# https://line-solver.sourceforge.net/latest/. One entry per build that
# upload-line-cli.sh actually uploads: a platform absent from this table has no
# binary to fetch, which is the ONE condition this module degrades on.
_LINE_CLI_PLATFORMS = {
    ('Linux', 'x86_64'): 'linux-x86_64',
    ('Linux', 'amd64'): 'linux-x86_64',
}

_LINE_CLI_URL_BASE = 'https://line-solver.sourceforge.net/latest'


def line_cli_platform_tag():
    """The published `line-cli` build for this platform, or None when there is none.

    A BINARY IS NOT A JAR: jline.jar runs wherever a JVM does, so jar_dispatch
    needs no such table, while line-cli is one ELF per host triple and asking
    for the wrong one downloads something that cannot start. Fetching is
    therefore gated on a name this table knows, not attempted and diagnosed
    afterwards from an exec failure.
    """
    return _LINE_CLI_PLATFORMS.get((platform.system(), platform.machine().lower()))


def _find_existing_line_cli():
    """Return an already-present `line-cli`, or None. Downloads nothing.

    Looks in the checkout's ``common/`` and ``cpp/build`` directories, then the
    download cache, then PATH. ``common/`` comes before ``cpp/build`` because
    ``cpp/make.sh`` installs there: a stale ``cpp/build`` left over from an
    earlier manual build must not shadow the fresh artifact. PATH is last
    because it is the least attributable.

    The directories are found by WALKING UP from this file rather than by a
    fixed number of ``dirname()`` steps. Three steps name ``<repo>`` only while
    line_solver sits in a monorepo checkout beside cpp/ and matlab/; under
    ``pip install line-solver`` the same arithmetic yields a path inside the
    venv that no build ever writes to, which is the defect jar_dispatch's
    find_existing_jar already had to fix for the jars.
    """
    from .jar_dispatch import jar_cache_dir

    exe = 'line-cli.exe' if platform.system() == 'Windows' else 'line-cli'

    d = os.path.dirname(os.path.abspath(__file__))
    for _ in range(8):
        for rel in (os.path.join('common', exe),
                    os.path.join('cpp', 'build', exe),
                    os.path.join('cpp', 'build-gmp', exe)):
            cand = os.path.join(d, rel)
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                return cand
        parent = os.path.dirname(d)
        if parent == d:
            break
        d = parent

    cand = os.path.join(jar_cache_dir(), exe)
    if os.path.isfile(cand) and os.access(cand, os.X_OK):
        return cand

    found = shutil.which(exe)
    if found:
        return found

    return None


def _extract_line_cli(zip_path, exdir):
    """Extract the published archive's single `line-cli` entry into `exdir`.

    THE MAGIC-BYTE CHECK IS NOT CEREMONY. A web host that answers a missing file
    with a 200 and an HTML error page hands urlretrieve a perfectly good file,
    and zipfile's complaint about it reads as a corrupt download rather than as
    a name that is not published. Four bytes tell those apart, and the
    difference decides whether the caller should try the next name or stop.

    zipfile does not carry the exec bit across, which costs nothing here: the
    chmod in the caller was always unconditional.
    """
    import zipfile

    exe = 'line-cli.exe' if platform.system() == 'Windows' else 'line-cli'

    with open(zip_path, 'rb') as fh:
        if fh.read(4) != b'PK\x03\x04':
            raise LineExternalError(
                "the download is not a zip archive (the server may have served an error page)", error_id='LINE:external:Cpp')

    with zipfile.ZipFile(zip_path) as zf:
        members = [n for n in zf.namelist() if os.path.basename(n) == exe]
        if not members:
            raise LineExternalError("the archive holds no '%s' entry (found: %s)"
                               % (exe, ', '.join(zf.namelist())), error_id='LINE:external:Cpp')
        return zf.extract(members[0], exdir)


def _download_line_cli(tag):
    """Fetch the published `line-cli` for host triple `tag` and return its path.

    Versioned name first, un-versioned as the fallback, exactly as
    jar_dispatch._download_jline_jar resolves jline.jar: a solver binary that
    does not match the package it is driven by answers with a different
    engine's feature set, and the un-versioned name serves whatever release is
    current rather than this one.

    WITHIN ONE VERSION the `.zip` comes first and the uncompressed copy second:
    the binary is ~94 MB stripped and ~36 MB deflated, and upload-line-cli.sh
    publishes both so that releases older than the archive keep working. THE
    VERSION STAYS THE PRIMARY KEY, though, so the versioned uncompressed name is
    tried BEFORE the rolling archive. Putting both `.zip` names first would look
    like a size optimization and would in fact silently pin a different release
    whenever the server carries the rolling archive and this release's binary
    only uncompressed.

    The file is chmod'd executable on arrival. It is downloaded to a temporary
    name and renamed only once complete, because a half-written binary left in
    the cache is found by _find_existing_line_cli on the next call and handed to
    subprocess as a solver. An archive is extracted into a temporary directory
    INSIDE the cache, so that the rename into place is within one filesystem.
    """
    import urllib.request

    from .jar_dispatch import jar_cache_dir

    cache = jar_cache_dir()
    os.makedirs(cache, exist_ok=True)

    version = None
    from ..constants import GlobalConstants
    version = GlobalConstants.Version

    names = []
    if version:
        names.append('line-cli-%s-%s.zip' % (version, tag))
        names.append('line-cli-%s-%s' % (version, tag))
    names.append('line-cli-%s.zip' % tag)
    names.append('line-cli-%s' % tag)

    target = os.path.join(cache, 'line-cli')
    errors = []
    for name in names:
        url = '%s/%s' % (_LINE_CLI_URL_BASE, name)
        tmp = target + '.part'
        exdir = None
        try:
            print("Downloading %s from SourceForge..." % name)
            urllib.request.urlretrieve(url, tmp)
            size = os.path.getsize(tmp)
            if size == 0:
                raise LineExternalError("download completed but the file is empty", error_id='LINE:external:Cpp')
            if name.endswith('.zip'):
                exdir = tempfile.mkdtemp(prefix='line-cli-unzip-', dir=cache)
                src = _extract_line_cli(tmp, exdir)
                print("Downloaded %s (%.1f MB), extracted %.1f MB"
                      % (name, size / (1024 * 1024), os.path.getsize(src) / (1024 * 1024)))
            else:
                src = tmp
                print("Downloaded %s (%.1f MB)" % (name, size / (1024 * 1024)))
            os.chmod(src, 0o755)
            os.replace(src, target)
            print("Installed line-cli at %s" % target)
            return target
        except Exception as e:  # noqa: BLE001 - per-mirror failure collected; all of them are raised after the loop
            errors.append("%s: %s" % (url, e))
        finally:
            if os.path.exists(tmp):
                try:
                    os.remove(tmp)
                except OSError:
                    pass
            if exdir is not None and os.path.isdir(exdir):
                shutil.rmtree(exdir, ignore_errors=True)

    raise LineExternalError("; ".join(errors), error_id='LINE:external:Cpp')


def find_line_cli():
    """
    Locate the `line-cli` binary, downloading the published build if needed.

    Search order, most explicit first: the LINE_CLI_BINARY environment variable,
    the checkout's common/ and cpp/build directories, the download cache, PATH,
    and finally SourceForge. This is the order of MATLAB's CPPLINE.findLineCli.

    THE TWO FAILURES ARE DIFFERENT AND HAVE DIFFERENT TYPES, because the nine
    callers that catch LineCliNotAvailable answer with native Python numbers
    under a lang the caller set to 'cpp':

      * LineCliNotAvailable -- this platform has NO published build, or the user
        refused the download with LINE_CLI_DOWNLOAD=0. Nothing here can produce
        a binary, which is the documented degradation at the top of this file.
      * RuntimeError -- this platform HAS a build and it could not be obtained.
        That is not a platform limit, it is a broken fetch, and answering it
        with a silent fallback is what let a Linux x86_64 user believe the C++
        engine had run when it never had.
    """
    env = os.environ.get('LINE_CLI_BINARY')
    if env:
        if os.path.isfile(env) and os.access(env, os.X_OK):
            return env
        raise LineCliNotAvailable(
            "LINE_CLI_BINARY is set to '%s', which is not an executable file." % env)

    found = _find_existing_line_cli()
    if found:
        return found

    tag = line_cli_platform_tag()
    if tag is None:
        raise LineCliNotAvailable(
            "no 'line-cli' build is published for %s/%s, so lang='cpp' cannot run here. "
            "Build one with `cpp/make.sh -O` and set LINE_CLI_BINARY to it, or put it "
            "on PATH." % (platform.system(), platform.machine()))

    if os.environ.get('LINE_CLI_DOWNLOAD', '').strip() == '0':
        raise LineCliNotAvailable(
            "'line-cli' was not found and LINE_CLI_DOWNLOAD=0 refuses the download. "
            "Set LINE_CLI_BINARY to an existing binary, put it on PATH, or unset "
            "LINE_CLI_DOWNLOAD to fetch the published %s build." % tag)

    try:
        return _download_line_cli(tag)
    except Exception as e:
        raise LineExternalError(
            "lang='cpp' requires the 'line-cli' binary, but it was not found and the "
            "download failed.\nError: %s\nOptions:\n"
            "  1. Set LINE_CLI_BINARY to the path of line-cli\n"
            "  2. Build it: cpp/make.sh -O\n"
            "  3. Download manually: %s/line-cli-%s\n"
            "  4. Use native solving (lang='python'), which needs no binary"
            % (e, _LINE_CLI_URL_BASE, tag), error_id='LINE:external:Cpp') from e


def _run_line_cli(binary, cmd, timeout=None):
    """
    Run one `line-cli` invocation and return its parsed JSON object.

    THE SEAM AN IN-PROCESS BINDING WOULD REPLACE. Everything above this call
    works on the parsed object and does not know a process was involved.
    """
    # The armed wall-clock budget travels as --timeout (what is LEFT of it, so
    # a delegated solve never restarts the clock), and bounds the subprocess by
    # that plus a grace. A run killed on it has no result: LINE:numerical:Timeout.
    rem = _timeutil.remaining()
    if rem != float('inf'):
        cmd = list(cmd) + ['--timeout', '%.10g' % max(rem, 1e-3)]
    bound = _timeutil.kill_bound()
    sub = timeout if bound is None else (bound if timeout is None else min(timeout, bound))
    try:
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              timeout=sub)
    except subprocess.TimeoutExpired:
        if bound is None or (sub < bound and not _timeutil.exceeded()):
            raise
        _timeutil.raise_timeout(
            "line-cli overran the wall-clock time budget (options.timeout) and was "
            "killed; it wrote no results.")
    except OSError as e:
        # An unrunnable binary is the platform failure lang='cpp' may degrade
        # from; a solver refusal below is not.
        raise LineCliNotAvailable("could not execute '%s': %s" % (binary, e))

    stdout = proc.stdout.decode('utf-8', errors='replace')
    stderr = proc.stderr.decode('utf-8', errors='replace')
    if proc.returncode != 0:
        # A STALE BINARY IS THE FIRST THING TO RULE OUT, and it announces itself
        # with one specific refusal: `-o json` on the model-solving path did not
        # exist before the wrapper needed it, so a binary predating it says so.
        # Reported as its own message because the raw refusal reads like a
        # missing feature rather than an out-of-date build, and this harness hit
        # it the first time it ran against the tree's `common/line-cli`.
        if 'prints only -o readable' in stderr:
            raise LineExternalError(
                "'%s' is a STALE line-cli: it predates the -o json output path this "
                "wrapper needs. Rebuild it (`cmake --build <builddir> --target line-cli`) "
                "and refresh the copy this wrapper resolves to, or point LINE_CLI_BINARY "
                "at the fresh one." % binary, error_id='LINE:external:Cpp')
        # exit 2 is line-cli's `line::Error` channel: a refusal by name, with the
        # construct in the message. It is relayed verbatim rather than
        # translated, because the message IS the port's contract with a caller. Its
        # [LINE:...] id is carried over, so the refusal stays a refusal on this side.
        raise foreign_line_error(
            "line-cli exited with code %d.\nstderr:\n%s" % (proc.returncode, stderr.strip()), stderr, 'Cpp')
    if stderr.strip():
        import warnings
        warnings.warn("line-cli: %s" % stderr.strip())
    try:
        # A solve the budget cut short says so as a top-level "timedOut": trip
        # this side's frame so the solver flags the interim result.
        return _note_timed_out(_extract_json_object(stdout))
    except Exception as e:
        # THE SECOND STALE-BINARY SIGNATURE, and it is silent where the one above
        # is loud: `-s ssa` and `-s fluid` used to ACCEPT `-o json` and print the
        # readable table anyway (their arms hand-rolled a printer that never
        # consulted the output mode). A binary predating that fix exits 0 and
        # emits a table with no brace in it, so the failure surfaces here as an
        # unparseable answer rather than as the out-of-date build it is.
        if 'Station' in stdout and 'JobClass' in stdout and '{' not in stdout:
            raise LineExternalError(
                "'%s' answered -o json with the READABLE table, which means it predates the "
                "shared JSON emitter for the -s ssa and -s fluid arms. Rebuild it "
                "(`cpp/make.sh`, or `cmake --build <builddir> --target line-cli`) and point "
                "LINE_CLI_BINARY at the fresh one." % binary, error_id='LINE:external:Cpp') from e
        raise LineExternalError(
            "could not parse line-cli JSON output: %s\nstdout:\n%s\nstderr:\n%s"
            % (e, stdout.strip(), stderr.strip()), error_id='LINE:external:Cpp') from e


def _qrf_params_json(qp):
    """options.config.qrf_params as the --qrf-params document.

    ZM is not sent: the CLI derives it from ZZ, as every codebase now does.
    The tables go out as arrays of rows, so a one-row table stays a table.
    """
    get = qp.get if isinstance(qp, dict) else lambda k, d=None: getattr(qp, k, d)
    missing = [k for k in ('f', 'MR', 'BB', 'MM', 'MM1', 'ZZ') if get(k) is None]
    if missing:
        raise ValueError(
            'options.config.qrf_params must contain field(s) %s for the QRF blocking bounds'
            % ', '.join(missing))
    doc = {
        'f': int(get('f')),
        'MR': int(get('MR')),
        'BB': np.atleast_2d(np.asarray(get('BB'), dtype=int)).tolist(),
        'MM': np.atleast_2d(np.asarray(get('MM'), dtype=int)).tolist(),
        'MM1': np.atleast_2d(np.asarray(get('MM1'), dtype=int)).tolist(),
        'ZZ': np.asarray(get('ZZ'), dtype=int).ravel().tolist(),
    }
    F = get('F')
    if F is not None and len(np.asarray(F).ravel()) > 0:
        doc['F'] = np.asarray(F, dtype=int).ravel().tolist()
    return json.dumps(doc)


def _cpp_config_get(cfg, key):
    """options.config[key] for a dict or attribute config, None when absent."""
    if cfg is None:
        return None
    return cfg.get(key) if isinstance(cfg, dict) else getattr(cfg, key, None)


def _scalar_pstar(v):
    arr = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
    if arr.size == 0 or not np.all(arr == arr[0]):
        return None
    return ['--pstar', repr(float(arr[0]))]


_CPP_TRAN = ('tran', 'tranprob', 'tranreward')
_NOT_ENV = lambda t, a, m: t not in ('ba', 'env')  # noqa: E731
# options.config key -> (does THIS call read it, its line-cli argv or None when no flag carries it).
# A key whose first test is False is one the native solver would not read for this call either.
# The flags and their token/analysis gates are line-cli's own (cpp/src/cli/line_cli.cpp).
_CPP_CONFIG = {
    'fork_join': (lambda t, a, m: t in ('mva', 'nc'), lambda v: ['--fork-join', str(v)]),
    'map_env': (_NOT_ENV, lambda v: ['--map-env', str(v)]),
    'map_env_method': (_NOT_ENV, lambda v: ['--map-env-method', str(v)]),
    'map_env_maxstages': (_NOT_ENV, lambda v: ['--map-env-maxstages', str(int(v))]),
    'pstar': (lambda t, a, m: t in ('fluid', 'fld'), _scalar_pstar),
    # the C++ analyzers that run sn_nonmarkov_toph; auto passes it on to the chosen one that does
    'nonmkv': (lambda t, a, m: t in ('ctmc', 'mam', 'fluid', 'fld', 'ag', 'auto'), lambda v: ['--nonmkv', str(v)]),
    'slotted': (lambda t, a, m: t in ('nc', 'mam', 'ldes'), lambda v: ['--slotted'] if v else []),
    'slotlength': (lambda t, a, m: t in ('nc', 'mam', 'ldes'), lambda v: ['--slotlength', repr(float(v))]),
    'timescale': (lambda t, a, m: t in ('nc', 'mam', 'ldes'), lambda v: ['--timescale', str(v)]),
    'fj_accuracy': (lambda t, a, m: t == 'mam', lambda v: ['--fj-accuracy', str(int(v))]),
    'fj_tmode': (lambda t, a, m: t == 'mam', lambda v: ['--fj-tmode', str(v)]),
    'sync_phases': (lambda t, a, m: t == 'mam' and str(m).startswith('sync.'),
                    lambda v: ['--sync-phases', str(int(v))]),
    'mapmsg_quantization': (lambda t, a, m: t == 'mam' and str(m) in ('default', 'retrial'),
                            lambda v: ['--mapmsg-quantization', str(int(v))]),
    'symbolic': (lambda t, a, m: t in ('fluid', 'fld', 'ctmc'), None),
    'nreplicas': (lambda t, a, m: t == 'ssa' and a == 'tran',
                  lambda v: ['--ssa-replications', str(int(v))]),
    'transient_method': (lambda t, a, m: t == 'ctmc' and a in _CPP_TRAN,
                         lambda v: ['--transient-method', str(v)]),
    'fau_epsilon': (lambda t, a, m: t == 'ctmc' and a in _CPP_TRAN, lambda v: ['--fau-epsilon', repr(float(v))]),
    'fau_delta': (lambda t, a, m: t == 'ctmc' and a in _CPP_TRAN, lambda v: ['--fau-delta', repr(float(v))]),
    'rate_sched': (lambda t, a, m: t == 'ctmc' and a in _CPP_TRAN, None),
    'ctmc_tv_ngrid': (lambda t, a, m: t == 'ctmc' and a in _CPP_TRAN, None),
    'algorithm': (lambda t, a, m: t == 'nc' and a == 'cdf', lambda v: ['--cdf-algorithm', str(v)]),
    'passage_method': (lambda t, a, m: t == 'ctmc' and a == 'firstpasst',
                       lambda v: ['--passage-method', str(v)]),
    'mdd_tol': (lambda t, a, m: t == 'ctmc' and m == 'mdd', lambda v: ['--mdd-tol', repr(float(v))]),
    'mdd_maxiter': (lambda t, a, m: t == 'ctmc' and m == 'mdd', lambda v: ['--mdd-maxiter', str(int(v))]),
    'warmupfrac': (lambda t, a, m: t == 'ssa', lambda v: ['--warmupfrac', repr(float(v))]),
    'replications': (lambda t, a, m: t == 'jmt', lambda v: ['--jmt-replications', str(int(v))]),
    'remote': (lambda t, a, m: t in ('jmt', 'lqns'), None),
    'remote_url': (lambda t, a, m: t in ('jmt', 'lqns'), None),
    # forwarded by solve_via_cpp's own code above, where a call reads them
    'multiserver': (lambda t, a, m: True, 'forwarded'),
    # line-cli reads --highvar for NC only (solve_model_nc, solve_model_normconst); gated below so a
    # non-default value for any other solver is refused rather than silently dropped
    'highvar': (lambda t, a, m: True, None),
    'qrf_params': (lambda t, a, m: t in ('ba', 'ctmc'), None),
    'qrf_alpha': (lambda t, a, m: t in ('ba', 'ctmc'), None),
    'maxStates': (lambda t, a, m: t == 'ag', 'forwarded'),
    'exec': (lambda t, a, m: t == 'ag', 'forwarded'),
    'nworkers': (lambda t, a, m: t == 'ag', 'forwarded'),
    'endpoints': (lambda t, a, m: t == 'ag', 'forwarded'),
}
# Keys a flag carries for SOME of the calls that read them: symbolic for the fluid Jacobian only, qrf_*
# for -s ba only (forwarded above, hence the empty argv); None means no flag carries it for this call.
_CPP_GATED = {'symbolic': lambda t, a, m, v: ['--symbolic', str(v)] if t in ('fluid', 'fld') and a == 'jacobian'
              else None,
              'qrf_params': lambda t, a, m, v: [] if t == 'ba' else None,
              'qrf_alpha': lambda t, a, m, v: [] if t == 'ba' else None,
              'highvar': lambda t, a, m, v: ['--highvar', str(v)] if t == 'nc' else None}


def _cpp_config_args(solver, opts, token, analysis):
    """line-cli argv for options.config, refusing a non-default key no flag carries for this call.

    The config is first validated against the schema's cpp column. A key line-cli has a flag for is
    forwarded when this call reads it; one the call does not read is left, as the native solver
    leaves it; every other key at a non-default value is refused rather than dropped.
    """
    from .config_validate import lookup, refuse_unforwarded, validate_options, config_items
    if opts is None:
        return []
    name = solver.getName() if hasattr(solver, 'getName') else None
    validate_options(opts, solver=name, lang='cpp')
    cfg = opts.get('config') if isinstance(opts, dict) else getattr(opts, 'config', None)
    method = str((opts.get('method') if isinstance(opts, dict) else getattr(opts, 'method', None))
                 or 'default').lower()
    args, carried = [], []
    for key, value in config_items(cfg):
        canonical = lookup(str(key))[0]
        entry = _CPP_CONFIG.get(canonical)
        if entry is None:
            continue
        reads, to_args = entry
        if not reads(token, analysis, method):
            carried.append(canonical)
            continue
        if to_args == 'forwarded':
            carried.append(canonical)
            continue
        if value is None:
            carried.append(canonical)
            continue
        if canonical in _CPP_GATED:
            out = _CPP_GATED[canonical](token, analysis, method, value)
        else:
            out = to_args(value) if to_args is not None else None
        if out is None:
            continue
        if _cpp_is_default(canonical, value, name):
            carried.append(canonical)
            continue
        args += out
        carried.append(canonical)
    refuse_unforwarded(cfg, carried, "line-cli command line (lang='cpp')", solver=name,
                       hint="Use lang='python' for it.")
    return args


def _cpp_is_default(canonical, value, solver_name):
    """True when *value* is the default line-cli would apply anyway, so no flag needs to carry it.

    highvar is judged against the per-solver default only: its generic 'default' is a real
    choice for SolverNC, whose own default is 'interp', and dropping an explicit 'default'
    made the P2C row of mqn_singleserver_fcfs run 'interp' (2026-12-14).
    """
    from .config_validate import _equals, _is_default, lookup
    entry = lookup(canonical)[1]
    sd = entry.get('solver_defaults') or {}
    if canonical == 'highvar' and solver_name is not None and str(solver_name).upper() in sd:
        return value is None or _equals(value, sd[str(solver_name).upper()])
    return _is_default(canonical, entry, value, solver_name, None)


def solve_via_cpp(solver, analysis='avg', timeout=None, arith=None, flags=None):
    """
    Serialize the solver's model, run `line-cli` on it, return the parsed results.

    Only the knobs the C++ CLI actually honours are forwarded, and only when the
    caller overrode the native default -- an untouched option lets the port apply
    its own SolverOptions default rather than having the wrapper's default
    imposed on it. That is the same rule `solve_via_jar` follows.

    `flags` are the analysis's OWN argv entries, assembled by the caller that
    knows the getter: `--tspan` for a transient query, `--node` for a per-node
    one, `--notation` for the ODE export. They are passed through rather than
    derived from options because they are arguments of the CALL and not settings
    of the solver -- `getTranProbSys(t)` names its horizon in the call, and there
    is no `options.tspan` to read it from.

    KNOBS ARE ALSO GATED BY TOKEN, which the JAR route does not have to do.
    line-cli REFUSES an option the chosen solver does not have (`--tol` on `-s
    ba`: "a bound is a closed form, with nothing to converge"; `--samples` on
    anything but `ssa`; `--cutoff` outside `ctmc`). That discipline is what makes
    its answers attributable, but it means a solver whose native default merely
    differs from the generic one would be refused for an option the caller never
    set. So each flag is sent only to the tokens that have it.
    """
    from ..io.linemodel_io import save_model

    binary = find_line_cli()
    token = _cpp_token(solver)
    model = _get_model(solver)

    method = None
    tol = iter_tol = iter_max = samples = seed = cutoff = None
    opts = getattr(solver, 'options', None)
    if opts is not None:
        m = getattr(opts, 'method', None)
        if m is not None and str(m) and str(m) != 'default':
            method = str(m)
        # NOTHING IS RESOLVED HERE FOR THE FLUID SOLVER ANY MORE. It used to be:
        # the two ports resolved 'default' differently, because the reference (and
        # the native solver, and the JAR) prefer the second-order closure
        # 'minnormal' wherever it applies while the C++ resolved to 'matrix', so a
        # closed PS network came back QLen [2, 1] under lang='cpp' against
        # [1.575, 1.425] under lang='python' -- both correct for the method that
        # ran. The C++ port now carries fluid_resolve_default_method and
        # fluid_minnormal_applicable, so `line-cli` resolves 'default' itself and
        # forwarding a name computed on this side would OVERRIDE that resolution
        # with one taken from a different model struct.
        # ba/ssa/ctmc have no convergence loop to control; mam and ag carry tol
        # and iter_max but not iter_tol.
        if token not in ('ba', 'ssa', 'ctmc'):
            tol = _forward_if_overridden(getattr(opts, 'tol', None), _NATIVE_DEFAULT_TOL)
            # SolverAGOptions and SolverMAMOptions spell the sweep budget
            # `max_iter`; every other options class spells it `iter_max`.
            # Reading one name only dropped the other's budget SILENTLY -- a
            # caller who asked for 500 sweeps got the port's own default and was
            # told nothing. Both ports default to 100 there, so the alias
            # changes no existing answer, only whether an override arrives.
            im = _forward_if_overridden(
                getattr(opts, 'iter_max', None) if getattr(opts, 'iter_max', None) is not None
                else getattr(opts, 'max_iter', None),
                _NATIVE_DEFAULT_ITER_MAX)
            if im is not None:
                try:
                    iter_max = int(im)
                except (TypeError, ValueError):
                    iter_max = None
            if token not in ('mam', 'ag'):
                iter_tol = _forward_if_overridden(getattr(opts, 'iter_tol', None),
                                                 _NATIVE_DEFAULT_ITER_TOL)
        # A sample path has a length and a stream; nothing else does. events
        # overrides samples for the DES solvers, matching solve_via_jar. `-s ctmc
        # -a sample` takes both too, but they arrive through `flags`: its length
        # is an argument of sampleSys(numEvents) and not an option, and the CLI
        # refuses --samples on every other CTMC analysis.
        if token == 'ssa':
            s = getattr(opts, 'events', None) or getattr(opts, 'samples', None)
            if s is not None:
                try:
                    samples = int(s)
                except (TypeError, ValueError):
                    samples = None
            sd = getattr(opts, 'seed', None)
            if sd is not None:
                try:
                    sd = int(sd)
                except (TypeError, ValueError):
                    sd = None
                # SolverSSAOptions.seed defaults to 0, which means "unset" here and
                # not "seed zero": line-cli requires a positive integer and refuses
                # 0 outright, so forwarding the default would fail every SSA solve
                # that passed no seed at all.
                seed = sd if sd and sd > 0 else None
        # The cutoff bounds an open population inside a state space. It is a
        # SolverCTMC option and reaches every CTMC analysis, unlike the sample
        # length above.
        if token == 'ctmc':
            c = getattr(opts, 'cutoff', None)
            if c is not None:
                try:
                    c = float(np.max(np.asarray(c, dtype=float)))
                except (TypeError, ValueError):  # non-numeric cutoff: no bound sent
                    c = None
                if c is not None and c > 0:
                    cutoff = c
        if arith is None:
            arith = getattr(opts, 'arith', None)

    tmpdir = tempfile.mkdtemp(prefix='line_cpp_')
    model_path = os.path.join(tmpdir, 'model.json')
    try:
        save_model(model, model_path)
        cmd = [binary, '-f', model_path, '-i', 'json', '-s', token, '-a', analysis, '-o', 'json']
        # --arith is the one flag with no JAR counterpart: it is what the C++
        # port exists for. Absent, the port runs in double, which is the only
        # setting comparable with lang='python' or lang='java'.
        if arith:
            cmd += ['--arith', str(arith)]
        if method is not None:
            cmd += ['--method', method]
        if tol is not None:
            cmd += ['--tol', repr(float(tol))]
        if iter_tol is not None:
            cmd += ['--iter_tol', repr(float(iter_tol))]
        if iter_max is not None and iter_max > 0:
            cmd += ['--iter_max', str(iter_max)]
        # AMVA multiserver rule: same reason as the JAR transport -- a rule that
        # does not reach the solver leaves it answering under 'default' while the
        # caller believes its own choice was applied.
        _cfg = getattr(opts, 'config', None) if opts is not None else None
        _ms = None
        if isinstance(_cfg, dict):
            _ms = _cfg.get('multiserver')
        elif _cfg is not None:
            _ms = getattr(_cfg, 'multiserver', None)
        if _ms is not None and str(_ms) and str(_ms) != 'default':
            cmd += ['--multiserver', str(_ms)]
        # The QRF reduction bounds of SolverBA read their blocking tables and
        # their load-dependent scaling from options.config. Without them the
        # port refuses qrf.bas and qrf.rsrd, so a caller that set them and saw
        # them dropped here would get a refusal it did not cause.
        if token == 'ba':
            _lvl = getattr(opts, 'level', None) if opts is not None else None
            if _lvl is not None and int(_lvl) > 0:
                cmd += ['--level', str(int(_lvl))]
            _qp = _cfg.get('qrf_params') if isinstance(_cfg, dict) else getattr(
                _cfg, 'qrf_params', None) if _cfg is not None else None
            if _qp is not None:
                cmd += ['--qrf-params', _qrf_params_json(_qp)]
            _qa = _cfg.get('qrf_alpha') if isinstance(_cfg, dict) else getattr(
                _cfg, 'qrf_alpha', None) if _cfg is not None else None
            if _qa is not None and len(_qa) > 0:
                cmd += ['--qrf-alpha', json.dumps(np.atleast_2d(np.asarray(
                    _qa, dtype=float)).tolist())]
        # SolverAG's own knob. maxStates is a TRUNCATION LEVEL and so part of
        # the answer, not a budget: a run truncated at the port's 100 when the
        # caller asked for 500 is a different number reported as theirs. The
        # execution backends (config 'exec', 'nworkers', 'endpoints') travel as
        # --exec/--nworkers/--endpoints; they place the work, not the iterates.
        if token == 'ag':
            _mx = _cfg.get('maxStates') if isinstance(_cfg, dict) else getattr(
                _cfg, 'maxStates', None) if _cfg is not None else None
            if _mx is not None and int(_mx) > 0 and int(_mx) != 100:
                cmd += ['--max-states', str(int(_mx))]
            _exec = _cfg.get('exec') if isinstance(_cfg, dict) else getattr(
                _cfg, 'exec', None) if _cfg is not None else None
            if _exec is not None and str(_exec) and str(_exec).lower() != 'serial':
                cmd += ['--exec', str(_exec).lower()]
                _nw = _cfg.get('nworkers') if isinstance(_cfg, dict) else getattr(
                    _cfg, 'nworkers', None) if _cfg is not None else None
                if _nw is not None and int(_nw) > 0:
                    cmd += ['--nworkers', str(int(_nw))]
                _ep = _cfg.get('endpoints') if isinstance(_cfg, dict) else getattr(
                    _cfg, 'endpoints', None) if _cfg is not None else None
                if _ep:
                    cmd += ['--endpoints', ','.join(str(e) for e in _ep)]
        # After the refusals above, which say more than the generic one about their own keys.
        cmd += _cpp_config_args(solver, opts, token, analysis)
        if token == 'ssa' and _cpp_config_get(_cfg, 'warmupfrac') is None:
            # the native SSA spells it top-level; the C++ engine reads it through --warmupfrac
            _wf = getattr(opts, 'warmupfrac', None) if opts is not None else None
            if _wf is not None:  # unset leaves line-cli to the shared open-model default; explicit 0 crosses
                cmd += ['--warmupfrac', repr(float(_wf))]
        if token == 'ssa' and opts is not None and getattr(opts, 'confint', None):
            # options.confint (True = 95%, or a level): batch-means half-widths from the C++ engines
            from .base import parse_confint
            _ci_on, _ci_level = parse_confint(getattr(opts, 'confint'))
            if _ci_on:
                cmd += ['--confint', repr(float(_ci_level))]
        if samples is not None and samples > 0:
            cmd += ['--samples', str(samples)]
        if seed is not None:
            cmd += ['--seed', str(seed)]
        if cutoff is not None:
            cmd += ['--cutoff', repr(float(cutoff))]
        if flags:
            cmd += [str(f) for f in flags]
        with _timeutil.arm(_timeutil.budget_of(opts)):
            return _run_line_cli(binary, cmd, timeout=timeout)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def station_matrices_via_cpp(solver, sn, timeout=None):
    """Run the C++ avg analysis and reduce it to station x class matrices."""
    results = solve_via_cpp(solver, analysis='avg', timeout=timeout)
    mats = avg_matrices_from_results(results, sn, source='line-cli')
    mats['_method'] = results.get('method') if isinstance(results, dict) else None
    mats['_arith'] = results.get('arith') if isinstance(results, dict) else None
    # Per-Cache hit/miss/delayed-hit vectors ride with the avg body; None when the
    # solver computed none, which the consumer reads as "clear the node".
    _avg = results.get('avg') if isinstance(results, dict) else None
    mats['_cache'] = _avg.get('Cache') if isinstance(_avg, dict) else None
    # Simulator half-widths (`-s ssa --confint`, JMT, LDES) ride INSIDE the avg body
    # as station x class matrices under QNCI/UNCI/RNCI/TNCI/ANCI/WNCI.
    mats['_ci'] = _avg.get('CI') if isinstance(_avg, dict) else None
    return mats


def _attach_cpp_ci(container, ci, sn):
    """
    Attach the `avg.CI` block of a `line-cli` answer to a result container under the
    field names the native simulators fill (`QNCI`..`WNCI`, and the `Q_ci`..`T_ci`
    aliases SolverSSA.getConfidenceIntervals reads), so a `lang='cpp'` run with
    options.confint reports the same CI columns as the native path.

    The matrices are (station x class) in the C++ struct's own order, which the
    block names in its `Station` and `JobClass` arrays; rows and columns are placed
    by those names, as the average table's rows are. A name this struct does not
    have, or a shape that does not match the names, is an error rather than a
    silent misalignment.
    """
    if not isinstance(ci, dict) or not ci:
        return
    M, K = int(sn.nstations), int(sn.nclasses)
    st_names = [str(sn.nodenames[int(n)]) for n in np.ravel(np.asarray(sn.stationToNode, dtype=int))]
    cl_names = [str(x) for x in sn.classnames]

    def _placement(sent, own, what):
        if sent is None:
            raise LineExternalError(
                "line-cli sent a CI block without its %s names; it cannot be placed." % what,
                error_id='LINE:external:Cpp')
        sent = [str(x) for x in sent]
        if sorted(sent) != sorted(own) or len(set(sent)) != len(sent):
            raise LineExternalError(
                "line-cli's CI block names the %ss %s, which are not this model's %s."
                % (what, sent, own), error_id='LINE:external:Cpp')
        return [own.index(x) for x in sent]

    rows = _placement(ci.get('Station'), st_names, 'station')
    cols = _placement(ci.get('JobClass'), cl_names, 'class')
    for key in ('QNCI', 'UNCI', 'RNCI', 'TNCI', 'ANCI', 'WNCI'):
        if key not in ci:
            continue
        A = np.asarray(ci[key], dtype=float)
        if A.shape != (len(rows), len(cols)):
            raise LineExternalError(
                "line-cli sent a %s block of shape %s beside %d station and %d class names; "
                "it cannot be aligned with the average table."
                % (key, A.shape, len(rows), len(cols)), error_id='LINE:external:Cpp')
        B = np.full((M, K), np.nan)
        B[np.ix_(rows, cols)] = A
        container.__dict__[key] = B
    for alias, key in (('Q_ci', 'QNCI'), ('U_ci', 'UNCI'), ('R_ci', 'RNCI'), ('T_ci', 'TNCI')):
        container.__dict__[alias] = container.__dict__.get(key)


_ENV_STAGE_TOKENS = {
    'SolverFluid': 'fluid', 'SolverFLD': 'fluid', 'Fluid': 'fluid', 'FLD': 'fluid',
    'SolverCTMC': 'ctmc', 'CTMC': 'ctmc',
    'SolverMVA': 'mva', 'MVA': 'mva',
    'SolverNC': 'nc', 'NC': 'nc',
    'SolverMAM': 'mam', 'MAM': 'mam',
    'SolverSSA': 'ssa', 'SSA': 'ssa',
    'SolverLDES': 'ldes', 'LDES': 'ldes',
    'SolverAG': 'ag', 'AG': 'ag',
    'SolverJMT': 'jmt', 'JMT': 'jmt',
}


def _env_stage_solver(solver):
    """
    The `--stage-solver` specification of this ensemble's stage solvers, or None.

    Returns one shared token when every stage uses the same solver, or a
    comma-separated per-stage list (e.g. 'fluid,ctmc') for mixed ensembles.
    """
    tokens = []
    for s in list(getattr(solver, '_solvers', []) or []):
        if s is None:
            continue
        tok = _ENV_STAGE_TOKENS.get(type(s).__name__)
        if tok is None:
            return None
        tokens.append(tok)
    if not tokens:
        return None
    if len(set(tokens)) == 1:
        return tokens[0]
    return ','.join(tokens)


def _env_stage_cutoff(solver):
    """The stage solvers' shared `options.cutoff`, or None when they disagree."""
    cuts = set()
    for s in list(getattr(solver, '_solvers', []) or []):
        c = getattr(getattr(s, 'options', None), 'cutoff', None) if s is not None else None
        if c is None or not np.isfinite(c):
            continue
        cuts.add(float(c))
    return cuts.pop() if len(cuts) == 1 else None


def _env_stage_stiff(solver):
    """
    `--stiff false` when every stage solver states `options.stiff = False`, else None.

    The stage integrator is part of the coupled answer: on
    renv_threestages_repairmen, whose CTMC stages state stiff=False, the stiff
    path moves Queue2 Tput from 1.474747 to 1.474214. Only an explicit False
    crosses; the engines' own default is stiff, so True needs no flag.
    """
    vals = set()
    for s in list(getattr(solver, '_solvers', []) or []):
        if s is None:
            continue
        vals.add(getattr(getattr(s, 'options', None), 'stiff', True) is False)
    return ['--stiff', 'false'] if vals == {True} else []


def _env_iter_args(solver):
    """
    `--iter_tol` / `--iter_max` of the ENSEMBLE's fixed point, always stated.

    The coupled answer depends on where the outer iteration stops:
    renv_fourstages_repairmen states iter_tol=0.05, which stops the fixed point
    after 4 sweeps at Queue1 Tput 1.00048, while running to the engines' own
    1e-4 takes 7 and lands on 1.00001, a 4.7e-4 miss on a 3e-4 allowance. The
    native ENV always resolves both (defaults 1e-4 and 100), so both cross and
    the remote engine answers the question the native one would.
    """
    opts = getattr(solver, 'options', None) or {}
    get = opts.get if isinstance(opts, dict) else (lambda k, d=None: getattr(opts, k, d))
    out = []
    tol = get('iter_tol', None)
    if tol is not None:
        out += ['--iter_tol', repr(float(tol))]
    im = get('iter_max', None)
    if im is not None and int(im) > 0:
        out += ['--iter_max', str(int(im))]
    return out


def env_avg_via_cpp(solver, timeout=None, arith=None):
    """
    Delegate a random-environment solve to `line-cli -s env`, returning
    (QN, UN, TN) as (nstations x nclasses) arrays in the STAGE model's indexing.

    RN and AN are not returned: `SolverENV.getEnsembleAvg` defines them as NaN
    because the environment analyzer computes no response time, and the CLI
    emits nan in those columns for the same reason.

    The Environment is serialized whole -- `save_model` emits the envelope the
    C++ `environment_reader` consumes -- rather than one model.json per stage,
    because the stage-transition process is what makes the answer an environment
    answer and it lives outside any single stage model.
    """
    from ..io.linemodel_io import save_model

    binary = find_line_cli()
    env = getattr(solver, 'env_model', None)
    if env is None:
        raise RuntimeError("lang='cpp' needs the SolverENV's Environment; this solver carries none.")
    stage = None
    for m in list(getattr(solver, 'ensemble', []) or []):
        if m is not None:
            stage = m
            break
    if stage is None:
        raise RuntimeError("lang='cpp' needs a stage model to index the returned matrices by; "
                           "this Environment has no non-empty stage.")

    opts = getattr(solver, 'options', None) or {}
    method = opts.get('method') if isinstance(opts, dict) else getattr(opts, 'method', None)
    if arith is None:
        arith = opts.get('arith') if isinstance(opts, dict) else getattr(opts, 'arith', None)
    from .config_validate import refuse_unforwarded, validate_options
    validate_options(opts, solver='ENV', lang='cpp')
    refuse_unforwarded(opts.get('config') if isinstance(opts, dict) else getattr(opts, 'config', None), ('env_init',),
                       "line-cli environment command line (lang='cpp')", solver='ENV',
                       hint="Use lang='python' for it.")

    tmpdir = tempfile.mkdtemp(prefix='line_cpp_env_')
    model_path = os.path.join(tmpdir, 'model.json')
    try:
        save_model(env, model_path)
        cmd = [binary, '-f', model_path, '-i', 'json', '-s', 'env', '-a', 'avg', '-o', 'json']
        if method is not None and str(method) and str(method) != 'default':
            cmd += ['--method', str(method)]
        # The STAGE horizon, where the caller states a finite one. It is read off
        # the STAGE SOLVER, which is where an example states it (see
        # SolverENV.stage_timespan); left unstated the engine integrates to its
        # own default 100 and the exit averages are a different quadrature.
        ts = solver.stage_timespan()
        occupation = str(method).lower() == 'occupation'
        if occupation:
            # 'occupation' solves each stage in steady state; --tspan is the ENVIRONMENT's horizon
            ts, env_init = _env_occupation_args(solver)
            if env_init is not None:
                cmd += ['--env-init', ','.join(repr(float(p)) for p in env_init)]
        if ts is not None:
            cmd += ['--tspan', '%r:%r' % (float(ts[0]), float(ts[1]))]
        # WHICH SOLVER RUNS EACH STAGE, which model.json does not carry: the
        # envelope holds the stage NETWORKS and the transition process, and the
        # ensemble's solver choice lives on the SolverENV rather than in the
        # model. The engine defaults to the fluid transient, so an ensemble built
        # on SolverCTMC stages had to be refused outright; naming it here makes
        # the C++ solve the ensemble the caller actually built. A cutoff travels
        # with it, since an open stage's chain needs one.
        st = _env_stage_solver(solver)
        if st is not None:
            cmd += ['--stage-solver', st]
            cut = _env_stage_cutoff(solver)
            if cut is not None:
                cmd += ['--cutoff', repr(cut)]
        cmd += _env_stage_stiff(solver)
        cmd += _env_iter_args(solver)
        if arith:
            cmd += ['--arith', str(arith)]
        with _timeutil.arm(_timeutil.budget_of(opts)):
            results = _run_line_cli(binary, cmd, timeout=timeout)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    sn = stage.getStruct() if hasattr(stage, 'getStruct') else stage.get_struct()
    mats = avg_matrices_from_results(results, sn, source='line-cli')
    if occupation:
        solver._delegated_occupation = _env_occupation_result(results, 'line-cli')
    return mats['QN'], mats['UN'], mats['TN']


def _env_occupation_args(solver):
    """(horizon, env_init) of SolverENV method 'occupation', as the engines' CLIs take them.

    The horizon is the ENV solver's OWN options.timespan (None when unbounded), not the stage horizon:
    occupation solves every stage in steady state. env_init is options.config.env_init, or None.
    """
    T = solver._env_horizon()
    ts = None
    if np.isfinite(T):
        t0 = float(np.asarray(solver.options.get('timespan'), dtype=float).ravel()[0])
        ts = (t0, t0 + T)
    cfg = solver.options.get('config')
    v = cfg.get('env_init') if isinstance(cfg, dict) else getattr(cfg, 'env_init', None)
    env_init = None if v is None or np.size(v) == 0 else np.asarray(v, dtype=float).ravel()
    return ts, env_init


def _env_occupation_result(results, source):
    """(occupation, weight) an engine returns for method 'occupation', the getStageOccupation pair."""
    def vec(key):
        v = None
        if isinstance(results, dict):
            v = results.get(key)
            if v is None and isinstance(results.get('avg'), dict):
                v = results['avg'].get(key)
        if v is None:
            raise RuntimeError("%s returned no '%s' for SolverENV method 'occupation'." % (source, key))
        return np.array([np.inf if x == 'Infinity' else (np.nan if x is None else float(x)) for x in v])
    return vec('Occupation'), vec('OccupationWeight')


_CACHE_PROB_KEYS = (('actualhitprob', 'HitProb'),
                    ('actualmissprob', 'MissProb'),
                    ('actualdelayedhitprob', 'DelayedHitProb'))


def _inject_cache_hitprob_via_cpp(solver, sn, cacheblock):
    """Seed each Cache node's actualhitprob/actualmissprob from the avg payload.

    The hit/miss class-switch throughput exists only on the Cache node's output
    edge, so the station x class AvgTable cannot carry it; the native
    getAvgNode()/`sn_get_node_tput_from_tput` derives it as arvTput * prob once
    the probabilities sit on the node. Twin of `_inject_cache_hitprob_via_jar`.

    Read from `avg`'s own `Cache` array rather than a second `-a cache` run: the
    engine already computed it during THIS solve, that array is keyed by node
    NAME and carries one vector per class, and the cache TABLE would have to be
    filtered by its List column first -- a multi-list cache emits per-list rows
    after the total one, whose miss column is nan by construction.

    ABSENT CLEARS. A solver whose solution type carries no cache block (ssa,
    fluid) emits no vector, and leaving the node's copy alone would report the
    PREVIOUS engine's split under this one's banner -- the defect this exists to
    end. A key present for one class and nan for another means that class does
    not read the cache, which is what the getters already test for.
    """
    import numpy as np
    from ..api.sn import NodeType, sn_refresh_cacheqn_visits

    nodeparam = getattr(sn, 'nodeparam', None)
    if nodeparam is None:
        return
    nodetype = list(getattr(sn, 'nodetype', []) or [])
    cache_inds = [ind for ind in range(int(sn.nnodes))
                  if ind < len(nodetype) and nodetype[ind] == NodeType.CACHE]
    if not cache_inds:
        return

    nodenames = [str(x) for x in list(sn.nodenames)]
    name_to_node = {nm: i for i, nm in enumerate(nodenames)}
    R = int(sn.nclasses)
    # `Cache.get_hit_ratio()` reads the NODE, not the struct, so a solve that
    # seeds only `nodeparam` leaves every ratio the model reports None.
    model = getattr(solver, 'model', None) or getattr(solver, 'network', None)
    model_nodes = list(model.get_nodes()) if model is not None and hasattr(
        model, 'get_nodes') else []

    seeded = {}
    for entry in (cacheblock or []):
        if not isinstance(entry, dict):
            continue
        ind = name_to_node.get(str(entry.get('name')))
        if ind is None or ind not in cache_inds:
            continue
        seeded[ind] = entry

    for ind in cache_inds:
        cp = (nodeparam.get(ind) if isinstance(nodeparam, dict)
              else (nodeparam[ind] if ind < len(nodeparam) else None))
        if cp is None:
            continue
        entry = seeded.get(ind)
        written = {}
        for attr, key in _CACHE_PROB_KEYS:
            vec = entry.get(key) if entry is not None else None
            if vec is None:
                setattr(cp, attr, None)
                written[attr] = None
                continue
            arr = np.full(R, np.nan)
            vals = np.asarray(vec, dtype=float).flatten()
            arr[:min(R, vals.size)] = vals[:min(R, vals.size)]
            setattr(cp, attr, arr)
            written[attr] = arr
        node = model_nodes[ind] if ind < len(model_nodes) else None
        if node is not None and hasattr(node, 'set_result_hit_prob'):
            node.set_result_hit_prob(written['actualhitprob'])
            node.set_result_miss_prob(written['actualmissprob'])
            if hasattr(node, 'set_result_delayed_hit_prob'):
                node.set_result_delayed_hit_prob(written['actualdelayedhitprob'])

    # The visits are DERIVED from the split, so seeding it is only half the job.
    sn_refresh_cacheqn_visits(sn)


def populate_cpp_result(solver, timeout=None):
    """
    Populate a native solver's result container from `line-cli`, so every
    downstream getter returns C++-derived values. Called from a solver's
    runAnalyzer when options.lang == 'cpp'.

    Mirrors `populate_java_result`, including the cache hit-probability
    injection, which the avg payload's own `Cache` array carries. Without it
    `sn_get_node_tput_from_tput` finds no actualhitprob on the node and falls
    back to the station throughput, and a node left holding a PREVIOUS native
    solve's split reports that engine's hit rate under this one's `lang`.

    The two cache TABLES do not go through the node at all: they delegate to
    `-a cache` / `-a item` via `cache_table_via_cpp` and `item_table_via_cpp`.
    """
    import time

    import numpy as np

    from .base import print_delegated_banner

    _t0 = time.time()
    sn = _resolve_struct(solver)
    for attr in ('_sn', 'sn'):
        setattr(solver, attr, sn)

    classnames = [str(x) for x in list(sn.classnames)]
    node_to_station = np.asarray(sn.nodeToStation).flatten()
    nodenames = [str(x) for x in list(sn.nodenames)]
    station_names = [''] * int(sn.nstations)
    for node_idx, nm in enumerate(nodenames):
        st = int(node_to_station[node_idx]) if node_idx < len(node_to_station) else -1
        if 0 <= st < len(station_names):
            station_names[st] = nm
    solver.class_names = classnames
    solver.station_names = station_names

    mats = station_matrices_via_cpp(solver, sn, timeout=timeout)
    container = _JavaAvgResult(mats['QN'], mats['UN'], mats['RN'], mats['TN'],
                               mats['AN'], mats['WN'], mats['XN'], mats['CN'])
    if '_truncation' in mats:
        container['truncation'] = mats['_truncation']
    container.__dict__['method'] = mats.get('_method')
    container.__dict__['arith'] = mats.get('_arith')
    # Same contract as the JAR delegation: the count and the convergence flag ride
    # the shared avg payload, and stay None when the CLI does not emit them.
    _it = mats.get('_iter')
    container.__dict__['iter'] = int(_it) if _it is not None else None
    _cv = mats.get('_converged')
    container.__dict__['converged'] = bool(_cv) if _cv is not None else None
    container.__dict__['_solver'] = solver
    _attach_cpp_ci(container, mats.get('_ci'), sn)
    for attr in ('_result', 'result'):
        setattr(solver, attr, container)
    # Cache nodes: the hit/miss class-switch throughput lives only on the Cache
    # node's output edge, so the station-level results cannot carry it.
    _inject_cache_hitprob_via_cpp(solver, sn, mats.get('_cache'))
    print_delegated_banner(solver, 'cpp', mats.get('_method'), time.time() - _t0)
    return container


# --- the analyses that are not the average table ---------------------------
#
# Each function below mirrors ONE @Solver getter, and returns what that getter's
# native implementation returns -- shape for shape, index base for index base --
# so a solver's `lang='cpp'` branch is a delegation and not a translation its
# caller has to know about. The reshaping that does happen here is transport
# undoing: `line-cli` sends a generator as triplets because a dense generator is
# quadratic on the wire, and sends 0-based indices because the consumer is code.
#
# WHAT IS *NOT* HERE IS AS DELIBERATE AS WHAT IS. A getter the port has no
# function for gets no adapter: the only way to return a number would be to
# compute it natively and label it C++, so it refuses, by name, through
# `cpp_unsupported`. The `getProb` family (`prob_aggr_via_cpp`,
# `prob_sys_via_cpp`, `prob_marg_via_cpp`, `tran_prob_via_cpp`) and
# `getTranAvg` (`tran_avg_via_cpp`) were once in that position and now have
# adapters below.


def _dense_from_triplets(payload, n, key_from='From', key_to='To', key_rate='Rate'):
    """Rebuild a dense (n x n) matrix from the wire's sparse triplets."""
    M = np.zeros((int(n), int(n)))
    rows = payload.get(key_from) or []
    cols = payload.get(key_to) or []
    vals = payload.get(key_rate) or []
    if not (len(rows) == len(cols) == len(vals)):
        raise LineExternalError(
            "line-cli sent %d row indices, %d column indices and %d rates for one sparse "
            "matrix; the triplets must be of one length." % (len(rows), len(cols), len(vals)), error_id='LINE:external:Cpp')
    for k in range(len(vals)):
        M[int(rows[k]), int(cols[k])] = float(vals[k])
    return M


def generator_via_cpp(solver, timeout=None):
    """
    The CTMC generator, state spaces and stationary law, as `generator_via_jar`
    returns them: `infgen`, `space`, `space_aggr`/`spaceAggr`, `nodeSpace`,
    `eventFilt`, `pi`.

    TWO INVOCATIONS, ONE PER GETTER. `-a gen` is getInfGen and `-a states` is
    getStateSpace; the CLI keeps them apart because they are different getters,
    so the bridge asks for both and CHECKS THAT THEY AGREE on the state count
    before pairing Q with pi. An unchecked pairing is the one way this can go
    wrong silently: Q from one enumeration indexed by another's states is not a
    chain, and every consumer that reads a row of the space would be reading the
    wrong state rather than getting an error.
    """
    gen = analysis_via_cpp(solver, 'gen', timeout=timeout)
    st = analysis_via_cpp(solver, 'states', timeout=timeout)
    n = int(gen.get('size', 0))
    space = np.atleast_2d(np.asarray(st.get('space') or [], dtype=float))
    if space.size == 0:
        space = np.zeros((0, 0))
    if space.shape[0] != n:
        raise LineExternalError(
            "line-cli returned a %d-state generator and a %d-row state space for the same "
            "model; they cannot be paired." % (n, space.shape[0]), error_id='LINE:external:Cpp')
    space_aggr = np.atleast_2d(np.asarray(st.get('spaceAggr') or [], dtype=float))
    pi = np.asarray(st.get('pi') or [], dtype=float).reshape(-1)
    filt = []
    for e in gen.get('sync') or []:
        filt.append(_dense_from_triplets(e, n))
    return {
        'infgen': _dense_from_triplets(gen, n),
        'space': space,
        'space_aggr': space_aggr,
        'spaceAggr': space_aggr,
        # The C++ keeps a state as its per-node blocks and reports their widths;
        # it does not send the split matrices, and slicing `space` by the widths
        # here would be this module deciding what a node's block is. The native
        # getter slices it from `station_col_ranges` instead, so None is the
        # honest answer and is what the JAR route also returns.
        'nodeSpace': None,
        'eventFilt': filt,
        'pi': pi,
        # `NodeWidths` is where one stateful node's block of a state row ends and
        # the next begins; the native getters cut the row with it.
        'station_col_ranges': station_col_ranges_from_widths(solver, st.get('NodeWidths')),
        'node_space_width': node_space_width_from_widths(solver, st.get('NodeWidths')),
    }


def prob_aggr_via_cpp(solver, timeout=None, node=None, state=None, state_aggr=None):
    """
    `getProbAggr` per station and `getProbSysAggr`, from `-a prob`.

    Available under mva, nc and ctmc, and the three DISAGREE BY CONSTRUCTION:
    SolverMVA fits a binomial to its own means (Schmidt 1997), SolverNC takes a
    ratio of normalizing constants (the product-form model's own probability),
    and SolverCTMC reports the stationary law of the chain itself, exact for any
    model the chain represents. The bridge does not pick between them -- it asks
    the solver the caller named.

    THE DECLARED STATE TRAVELS WITH THE MODEL. `save_model` emits the one-row
    (stateSpace, statePrior) pair that `setState` and `initFromMarginal` leave on
    a node, so all three arms answer about the state the caller set rather than
    rebuilding the default marking. It used not to: measured on the 3-state
    Delay->PS chain, lang='python' answered 0.4 / 0.2 / 0.4 for Q1 at [1,1] /
    [2,0] / [0,2] while lang='cpp' answered 0.4 for all three, because the state
    stopped at the writer. A prior over SEVERAL rows is not refused here: the
    C++ reader takes its first row of maximal prior as the state, as the
    reference's steady-state analyzers do; a getter that must not read a mixture
    as one state calls `_assert_default_state` itself.

    `node`/`state` are `getProb(node, state)`'s per-call target: the 1-based node
    index and that node's WHOLE encoded state row, which is what line-cli's
    `--state` means. `state_aggr` is SolverSSA `getProbAggr(node, state)`'s
    per-class job count of that node, which travels as `--state-aggr` (taken by
    `-s ssa -a prob` only): sent as `--state` it would be read as an encoded row
    of the wrong width or, worse, as a different state of the right width. With
    neither given, `ProbAggr` is the occupancy of the declared state.
    """
    # A prior over several rows is read as SolverCTMC.runAnalyzer reads it at steady state
    # (the first row of maximal prior; default_init_state), so there is nothing to refuse.
    # `getProb(node, state)`: `node` is the 1-based node index and `state` that node's whole
    # encoded row (`--node`/`--state`, taken by -s ctmc, nc and ssa).
    flags = None
    if state is not None and state_aggr is not None:
        raise LineUnsupportedError(
            "a per-call query names either an encoded state row or a per-class count, not both",
            error_id='LINE:unsupported:Option')
    if state_aggr is not None:
        if node is None:
            raise LineUnsupportedError(
                "a per-class count needs the node it belongs to", error_id='LINE:unsupported:Lang')
        flags = ['--node', str(int(node)),
                 '--state-aggr', ','.join(str(int(v)) for v in np.ravel(np.asarray(state_aggr)))]
    if state is not None:
        if node is None:
            raise LineUnsupportedError(
                "a per-call state needs the node it belongs to", error_id='LINE:unsupported:Lang')
        flags = ['--node', str(int(node)),
                 '--state', ','.join(str(int(v)) for v in np.ravel(np.asarray(state)))]
    p = analysis_via_cpp(solver, 'prob', timeout=timeout, flags=flags)
    return {
        'stations': [str(x) for x in (p.get('Station') or [])],
        'prob': np.asarray(p.get('Prob') or [], dtype=float),
        'probAggr': np.asarray(p.get('ProbAggr') or [], dtype=float),
        'probSys': float(p['ProbSys']) if p.get('ProbSys') is not None else float('nan'),
        # `-s mva` reports no joint: the binomial fit is a per-station law and
        # the arm sends JSON null rather than a number. nan says "not reported"
        # where float(None) would raise from inside the bridge and read as a
        # transport failure.
        'probSysAggr': (float(p['ProbSysAggr'])
                        if p.get('ProbSysAggr') is not None else float('nan')),
    }


def jmt_prob_aggr_via_cpp(solver, timeout=None):
    """
    `getProbAggr` / `getProbSysAggr` under `-s jmt -a prob`.

    A SIMULATED probability, not an analytic one: the C++ JSIM wrapper runs one
    logged simulation and dwell-weights the fraction of time the target state
    holds, which is what the native path here does with its own sample. The
    `seen` flags come back beside the values because a state the run never
    entered reports 0, and 0 from "never observed" is a different statement from
    0 from "impossible" -- the reference warns rather than letting the two look
    alike.
    """
    # several-row prior: the maximal-prior row is the state, as in the reference.
    p = analysis_via_cpp(solver, 'prob', timeout=timeout, flags=None)
    return {
        'stations': [str(x) for x in (p.get('Station') or [])],
        'probAggr': np.asarray(p.get('ProbAggr') or [], dtype=float),
        'probSysAggr': (float(p['ProbSysAggr'])
                        if p.get('ProbSysAggr') is not None else float('nan')),
        'stateSeen': [bool(x) for x in (p.get('StateSeen') or [])],
        'sysStateSeen': bool(p.get('SysStateSeen', True)),
    }


def prob_sys_via_cpp(solver, timeout=None):
    """`getProbSys`: the joint probability of the declared state, phases and all."""
    return prob_aggr_via_cpp(solver, timeout=timeout)['probSys']


def prob_sys_marg_via_cpp(solver, nvec, engine='exact', timeout=None):
    """
    `getProbSysMarg` from `-a sysmarg`: the joint law of the per-station TOTAL
    queue lengths, as ``(Pn, lPn)`` for the one state ``nvec``.

    The CLI sweeps the whole lattice of total states (it pays for the
    normalizing constant once) and the entry whose ``n`` row equals ``nvec`` is
    picked here. ``engine`` travels as ``--perm-engine``. The wire carries ``P``
    only, so ``lPn`` is its logarithm: unlike the native path it does not
    survive a population at which ``P`` itself underflows (it reads -inf there).
    """
    want = [int(v) for v in np.ravel(np.asarray(nvec, dtype=float))]
    flags = ['--perm-engine', str(engine).lower() if engine else 'exact']
    p = analysis_via_cpp(solver, 'sysmarg', timeout=timeout, flags=flags)
    for e in (p.get('states') or []):
        if [int(v) for v in e['n']] == want:
            P = float(e['P'])
            return P, (float(np.log(P)) if P > 0.0 else float('-inf'))
    raise LineExternalError(
        "line-cli's -a sysmarg answer carries no state %s (it sweeps the lattice of total "
        "states summing to the closed population)" % want, error_id='LINE:external:Cpp')


def prob_marg_via_cpp(solver, ist, jobclass=None, states=None, timeout=None):
    """
    `getProbMarg`'s curve for station `ist` (1-based), from `-a marg`.

    THE TWO SOLVERS ASK DIFFERENT QUESTIONS UNDER ONE NAME. SolverMVA's
    getProbMarg is P(n jobs OF CLASS r) and takes the class and the job counts
    to report; SolverNC's is P(n jobs IN TOTAL at the station), keyed by station
    alone. The payload key differs with them (`marginal` against `curves`), and
    both are read here so neither is quoted under the other's name.
    """
    sn = solver.sn if getattr(solver, 'sn', None) is not None else solver.model.getStruct()
    flags = ['--node', str(int(np.ravel(sn.stationToNode)[int(ist) - 1]) + 1)]
    if jobclass is not None:
        flags += ['--class', str(int(jobclass))]
    if states is not None and len(states):
        flags += ['--marg-states', ','.join(str(int(v)) for v in states)]
    p = analysis_via_cpp(solver, 'marg', timeout=timeout, flags=flags)
    for e in (p.get('marginal') or p.get('curves') or []):
        if int(e['station']) + 1 != int(ist):
            continue
        return (np.asarray(e['P'], dtype=float), np.asarray(e['logP'], dtype=float))
    raise LineExternalError("line-cli's -a marg answer carries no curve for station %d" % int(ist), error_id='LINE:external:Cpp')


def mam_cdf_respt_via_cpp(solver, timeout=None):
    """
    `getCdfRespT` under `-s mam -a cdf`, as the native List[Dict].

    THE WIRE ENTRIES CARRY A CLASS AND NO STATION, and that is not an omission:
    solver_mam_passage_time covers exactly two stations, a Source and one queue,
    so the station is fixed by the model rather than by the class. It is resolved
    the same way `CPPLINE.mamCdfRespT` resolves it -- the station scheduling
    FCFS, HOL, FCFSPRPRIO or PS -- and a model that is not of that shape is an
    error rather than a guessed row.
    """
    sn = solver.sn if getattr(solver, 'sn', None) is not None else solver.model.getStruct()
    wanted = ('FCFS', 'HOL', 'FCFSPRPRIO', 'PS')
    rows = [i for i in range(int(sn.nstations))
            if str(getattr(sn.sched[i], 'name', sn.sched[i])).upper() in wanted]
    if len(rows) != 1:
        raise LineUnsupportedError(
            "the C++ MAM response-time law is defined for a Source and ONE queue, and this "
            "model has %d stations scheduling FCFS, HOL, FCFSPRPRIO or PS, so the curve "
            "line-cli sent could not be placed" % len(rows), error_id='LINE:unsupported:Lang')
    p = analysis_via_cpp(solver, 'cdf', timeout=timeout)
    out = []
    for e in (p.get('respt') or []):
        out.append({'station': rows[0] + 1,
                    'class': int(e['jobclass']) + 1,
                    't': np.asarray(e['t'], dtype=float),
                    'p': np.asarray(e['F'], dtype=float)})
    return out


def mam_prob_via_cpp(solver, node, timeout=None):
    """
    `getProb` and `getProbMarg` under `-s mam -a prob`, for the 1-based `node`.

    BOTH VIEWS OF ONE QBD LAW come back together: the (level x phase) joint table
    and the per-class marginal. The multi-queue refusal is the REFERENCE'S own --
    QBD is a single-queue method -- and is raised by the CLI rather than
    reproduced here, so the two backends decline the same models with the same
    stated reason.
    """
    flags = ['--node', str(int(node))]
    cutoff = getattr(solver.options, 'cutoff', None)
    if cutoff is not None and np.isfinite(np.max(cutoff)) and np.max(cutoff) > 0:
        flags += ['--cutoff', repr(float(np.max(cutoff)))]
    p = analysis_via_cpp(solver, 'prob', timeout=timeout, flags=flags)
    joint = np.atleast_2d(np.asarray(p.get('joint') or [], dtype=float))
    marginal = {}
    for e in (p.get('marginal') or []):
        marginal[int(e['jobclass'])] = np.asarray(e['P'], dtype=float)
    return {'joint': joint, 'marginal': marginal}


def norm_const_aggr_via_cpp(solver, timeout=None):
    """`getProbNormConstAggr`: log G, from `-a normconst`."""
    p = analysis_via_cpp(solver, 'normconst', timeout=timeout)
    return float(p['logNormConstAggr'])


def statevec_via_cpp(solver, timeout=None):
    """
    The fluid solver's solved ODE state vector (`result.xvec`), from
    `-a statevec`, as the native-named attribute the lazy container caches.

    THE COORDINATE ORDER IS THE CONTRACT, and it is the one every consumer
    assumes: station-major, then class, then phase, which is what the C++ emits
    and what it labels the coordinates with when the layout accounts for the
    whole vector. `labelled: false` says the solver's state is WIDER than that
    layout (an augmented arm), and the passage-time getters index by it, so a
    silently unlabelled vector is refused rather than read positionally.
    """
    p = analysis_via_cpp(solver, 'statevec', timeout=timeout)
    if p.get('labelled') is False:
        raise LineExternalError(
            "line-cli returned an ODE state vector whose coordinates it could not label as "
            "(station, class, phase); the passage-time getters index by that layout, so the "
            "vector cannot be read positionally. Use lang='python' or lang='java' for it.", error_id='LINE:external:Cpp')
    xv = np.asarray(p.get('xvec') or [], dtype=float)
    if xv.ndim == 2 and 1 in xv.shape:
        xv = xv.reshape(-1)
    return {'xvec': xv}


def cdf_respt_via_cpp(solver, timeout=None):
    """
    `getCdfRespT`, from `-a cdf`, in the native List[Dict] contract:
    1-based 'station'/'class' and numpy 't'/'p', as `cdf_respt_via_jar` returns.

    THIS IS THE EXACT LAW, not an exponential of the mean. `-a cdf` builds the
    tagged chain per (station, class) and integrates it, which is what MATLAB's
    `@SolverCTMC/getCdfRespT` does; the native Python getter fits an exponential
    to the mean response time instead, so the two differ in KIND and not only in
    the last digits -- an exponential law and the true one agree on the mean by
    construction and nowhere else. That gap is the native implementation's, and
    delegating leaves it visible rather than reproducing it.

    A pair the chain never visits carries NO curve on the wire (there is no
    arrival event to condition on) and is simply absent from the list, which is
    also how the native and JAR contracts report it.
    """
    p = analysis_via_cpp(solver, 'cdf', timeout=timeout)
    out = []
    for e in p.get('respt') or []:
        out.append({'station': int(e['station']) + 1,
                    'class': int(e['jobclass']) + 1,
                    't': np.asarray(e['t'], dtype=float),
                    'p': np.asarray(e['F'], dtype=float)})
    return out


def cdf_sys_respt_via_cpp(solver, timeout=None):
    """
    `getCdfSysRespT`, from the `sysrespt` block of `-a cdf`, as List[Dict] with
    1-based 'chain' and numpy 't'/'p'.

    ONE LAW PER CHAIN, which is what the native getter and MATLAB's
    `@SolverCTMC/getCdfSysRespT` also return (RD = cell(1, sn.nchains)). The two
    implementations tag the same chain and integrate the same absorption law, so
    this is a delegation and not a substitution.

    A chain with no law on the wire (no tagged arrival to condition on) is
    ABSENT from the list rather than carried as a flat zero curve, matching the
    `respt` block above and the native contract.
    """
    p = analysis_via_cpp(solver, 'cdf', timeout=timeout)
    out = []
    for e in p.get('sysrespt') or []:
        out.append({'chain': int(e['chain']) + 1,
                    't': np.asarray(e['t'], dtype=float),
                    'p': np.asarray(e['F'], dtype=float)})
    return out


class _UnbridgeableReward(Exception):
    """Raised when a declared reward has no serializable form; the caller
    evaluates it locally against the C++ stationary law (see
    `avg_reward_via_cpp`). Carries the reward names, for the message a caller
    that cannot do that must print."""

    def __init__(self, names):
        self.names = list(names)
        Exception.__init__(
            self,
            "the reward(s) %s are defined by a bare callable (or Reward.custom), which has no "
            "serializable form" % ', '.join("'%s'" % n for n in self.names))


class _CppLaw(object):
    """The stationary law `_compute_avg_reward` reads, filled from line-cli.

    It carries exactly the three attributes that getter touches, so a solver
    whose `_result` is swapped for one of these evaluates the caller's reward
    functions against the C++ chain and nothing else changes."""

    def __init__(self, pi, space, space_aggr):
        self.pi = pi
        self.space = space
        self.space_aggr = space_aggr


def _avg_reward_locally(solver, timeout=None):
    """Evaluate the model's reward functions against the C++ stationary law.

    Used when a reward has no serializable form. `generator_via_cpp` supplies
    `pi` and the aggregated state space out of line-cli, and the solver's own
    `_compute_avg_reward` applies the caller's Python functions to them, so the
    numbers are the C++ chain's and only the reward map is local.
    """
    law = generator_via_cpp(solver, timeout=timeout)
    pi = np.asarray(law.get('pi'), dtype=float).reshape(-1)
    space_aggr = law.get('space_aggr')
    if pi.size == 0 or space_aggr is None or space_aggr.size == 0:
        raise LineExternalError(
            "line-cli returned no stationary law for this model, so the reward(s) defined by a "
            "bare callable cannot be evaluated against it.", error_id='LINE:external:Cpp')
    if space_aggr.shape[0] != pi.size:
        raise LineExternalError(
            "line-cli returned a %d-entry stationary law over a %d-row aggregated state space; "
            "a reward cannot be paired with it." % (pi.size, space_aggr.shape[0]), error_id='LINE:external:Cpp')
    saved = getattr(solver, '_result', None)
    try:
        solver._result = _CppLaw(pi, law.get('space'), space_aggr)
        return solver._compute_avg_reward()
    finally:
        solver._result = saved


def avg_reward_via_cpp(solver, timeout=None):
    """
    `getAvgReward`: the steady-state expectation of every DECLARED reward, and
    their names, from `-a reward`.

    Only a reward built from a `Reward.*` template survives the wire: a bare
    lambda has no serializable form, and `linemodel_save` refuses to emit one
    rather than write a reward that would be wrong on reload. So a model whose
    rewards are all custom functions is refused by the writer, before the C++ is
    reached, with that reward named.
    """
    # A REWARD THE WRITER DROPS MUST STOP THE SOLVE, NOT SHORTEN THE ANSWER.
    # `_rewards_to_json` omits a reward built from a bare callable, because a
    # Python closure has no serializable form, and warns. If the solve continues
    # anyway the C++ answers for the SURVIVING rewards only, and the caller pairs
    # that shorter vector with its own full declaration list: on
    # rewardModel_multiclass that raised IndexError out of the example, and on
    # rewardModel_aggregation -- where every reward is a closure -- line-cli was
    # handed a model with no reward at all and exited 2. Refuse by name instead,
    # which is what every other unbridgeable construct does.
    if _unbridgeable_rewards(solver):
        # A CLOSURE CANNOT CROSS THE WIRE, and there is nothing to serialize it
        # into -- but the reward is a function OF THE STATIONARY LAW, and that
        # law is the C++ one: `pi` and `space_aggr` reach the result container
        # through `generator_via_cpp`. Evaluating the caller's own Python
        # function against the C++ chain therefore answers under the caller's
        # `lang` -- the engine that computed the answer is still line-cli, and
        # this module only applies a function the caller supplied and no wire
        # format can express. Refusing instead left rewardModel_multiclass and
        # rewardModel_aggregation, whose every reward is a closure, unsolvable.
        #
        # EVERY reward is evaluated locally here, not just the unbridgeable
        # ones: `-a reward` answers for the serializable subset only, and
        # splicing two vectors computed over the same law adds nothing but a
        # pairing that can rotate. The law is the C++ one either way.
        return _avg_reward_locally(solver, timeout=timeout)

    p = analysis_via_cpp(solver, 'reward', timeout=timeout)
    vals = np.asarray(p.get('E') or [], dtype=float)
    names = [str(x) for x in (p.get('Reward') or [])]

    # THE WIRE SORTS THE REWARDS; THE MODEL DOES NOT. `_rewards_to_json` emits
    # them in NAME order so the three writers byte-match, so the C++ answers in
    # that order while the native path answers in DECLARATION order. A caller
    # that pairs the values with its own declaration list -- which is what the
    # rewardModel examples do -- then reads every reward under the wrong name:
    # on rewardModel_templates that printed QueueLength 0.014699 (the blocking
    # probability) and BlockingProb 0.738976 (the utilization), a rotation, not a
    # numeric error. Restore the model's order here so lang='cpp' is
    # indistinguishable from the native getter.
    declared = getattr(solver.model, '_rewards', None)
    if declared and names and len(names) == vals.size:
        pos = dict((nm, i) for i, nm in enumerate(names))
        order = [pos[nm] for nm in declared.keys() if nm in pos]
        if len(order) == len(names):
            vals = vals[order]
            names = [names[i] for i in order]
    return vals, names


def _unbridgeable_rewards(solver):
    """The declared rewards no wire format can carry, by name.

    A reward survives `_rewards_to_json` only as a `Reward.*` template: a bare
    callable, or a descriptor of kind Custom, has no serializable form and the
    writer omits it with a warning. The list is what decides between the two
    reward paths below, and is shared by the steady-state and transient arms so
    they cannot disagree about which model is bridgeable.
    """
    declared = getattr(solver.model, '_rewards', None) or {}
    try:
        from ..lang.reward import RewardDescriptor
    except ImportError:
        return []
    return [nm for nm, fn in declared.items()
            if not isinstance(fn, RewardDescriptor) or fn.kind == 'Custom' or fn.node is None]


def tran_reward_at_via_cpp(solver, t, reward_vector, timeout=None):
    """
    `getTranReward(t, reward_vector)`: the scalar E[r(X(t))] of a reward given as
    a vector over the DETAILED state space.

    A vector indexed by state cannot cross the wire under a state ordering the
    caller has not seen, so the enumeration is fetched first (`-a states`, via
    `generator_via_cpp`) and the default reward -- the total jobs in each state
    -- is built from it. The occupancy itself is line-cli's pi(t); this function
    only pairs the two, which is the same division of labour as
    `_avg_reward_locally`.
    """
    law = generator_via_cpp(solver, timeout=timeout)
    space = law.get('space')
    saved = getattr(solver, '_result', None)
    try:
        solver._result = _CppLaw(law.get('pi'), space, law.get('space_aggr'))
        return solver._compute_tran_reward(t, reward_vector)
    finally:
        solver._result = saved


def tran_reward_via_cpp(solver, rewards_dict, name=None, timeout=None):
    """
    `getTranReward`/`get_tran_reward`: E[r(X(t))] over `options.timespan`.

    TWO ROUTES, ONE LAW, chosen exactly as `avg_reward_via_cpp` chooses. Where
    every reward is a `Reward.*` template the C++ carries the reward map itself
    and `-a tranreward` returns the trajectories; where any reward is a bare
    callable nothing can serialize it, so `-a tranprob` supplies the transient
    law and its AGGREGATED labels and the caller's own functions are applied to
    them here. Either way the chain, the integration and the initial
    distribution are line-cli's -- only the reward map is local, and only when
    no wire format can express it.

    THE HORIZON IS THE CALLER'S, as it is for `-a tran`: line-cli refuses an
    unstated one rather than inventing a bound, so it is checked here where
    `options.timespan` can be named.

    Returns the native getter's triple `(Rt, t, names)`, or `(Rt[i], t,
    names[i])` when `name` selects one reward.
    """
    ts = getattr(getattr(solver, 'options', None), 'timespan', None)
    ts = np.asarray(ts, dtype=float).ravel() if ts is not None else np.asarray([])
    if ts.size != 2 or not np.all(np.isfinite(ts)) or not (ts[0] < ts[1]):
        raise LineUnsupportedError(
            "getTranReward under lang='cpp' needs a finite horizon: set options.timespan = "
            "[t0, t1] with t0 < t1 (for example CTMC(model, timespan=[0, 5])).", error_id='LINE:unsupported:Lang')
    span = ['--tspan', '%r:%r' % (float(ts[0]), float(ts[1]))]

    names = list(rewards_dict.keys())
    if _unbridgeable_rewards(solver):
        p = analysis_via_cpp(solver, 'tranprob', timeout=timeout, flags=span)
        t = np.asarray(p.get('t') or [], dtype=float).ravel()
        pit = np.atleast_2d(np.asarray(p.get('pitAggr') or [], dtype=float))
        space = np.atleast_2d(np.asarray(p.get('labelsAggr') or [], dtype=float))
        if t.size == 0 or pit.size == 0 or space.size == 0:
            raise LineExternalError(
                "line-cli returned no transient law for this model, so the reward(s) defined by "
                "a bare callable cannot be evaluated against it.", error_id='LINE:external:Cpp')
        if pit.shape[1] != space.shape[0]:
            raise LineExternalError(
                "line-cli returned a %d-column transient law over a %d-row aggregated state "
                "space; a reward cannot be paired with it." % (pit.shape[1], space.shape[0]), error_id='LINE:external:Cpp')
        names, Rmat = solver.reward_matrix_over(space, rewards_dict, space.shape[0])
        metrics = pit @ Rmat.T                      # (ntimes x nrewards)
        Rt = [{'t': t, 'metric': np.asarray(metrics[:, ri]).ravel(), 'name': names[ri]}
              for ri in range(len(names))]
    else:
        p = analysis_via_cpp(solver, 'tranreward', timeout=timeout, flags=span)
        t = np.asarray(p.get('t') or [], dtype=float).ravel()
        E = [np.asarray(row, dtype=float).ravel() for row in (p.get('E') or [])]
        wire = [str(x) for x in (p.get('Reward') or [])]
        if len(wire) != len(E):
            raise LineExternalError(
                "line-cli answered -a tranreward with %d names and %d trajectories."
                % (len(wire), len(E)), error_id='LINE:external:Cpp')
        # THE WIRE SORTS THE REWARDS; THE MODEL DOES NOT -- the same rotation
        # `avg_reward_via_cpp` undoes, and for the same reason: the examples pair
        # the answer with their own declaration list.
        pos = dict((nm, i) for i, nm in enumerate(wire))
        order = [pos[nm] for nm in names if nm in pos]
        if len(order) != len(wire):
            names, order = wire, list(range(len(wire)))
        Rt = [{'t': t, 'metric': E[order[ri]], 'name': names[ri]} for ri in range(len(names))]

    if name is not None:
        if name not in names:
            raise ValueError('Reward "%s" not found. Available rewards: %s'
                             % (name, ', '.join(names)))
        idx = names.index(name)
        return Rt[idx], t, names[idx]
    return Rt, t, names


def tran_prob_via_cpp(solver, t, node=None, timeout=None):
    """
    `getTranProb`/`getTranProbAggr`/`getTranProbSys`/`getTranProbSysAggr`, from
    `-a tranprob` integrated over [0, t].

    ONE INTEGRATION SERVES ALL FOUR: the CLI takes both label sets off the same
    forward solve, so the detailed and the aggregate view of one horizon cost one
    process and cannot come from two different integrations.

    The native getters return pi AT t, while the CLI returns the whole trajectory
    over the horizon; the LAST row is the answer, and the time it was taken at is
    returned with it so a caller can see what it actually got rather than trust
    that the integrator landed on t.
    """
    t = float(t)
    if not (t > 0.0):
        raise LineUnsupportedError(
            "getTranProb* under lang='cpp' needs a positive horizon (got %r): pi(t) on an "
            "unstated or empty span is not a quantity, and line-cli refuses --tspan 0:0." % t, error_id='LINE:unsupported:Lang')
    flags = ['--tspan', '0:%s' % repr(t)]
    if node is not None:
        flags += ['--node', str(int(node) + 1)]
    p = analysis_via_cpp(solver, 'tranprob', timeout=timeout, flags=flags)
    times = np.asarray(p.get('t') or [], dtype=float)
    return {
        't': times,
        'tlast': float(times[-1]) if times.size else float('nan'),
        'pit': np.atleast_2d(np.asarray(p.get('pit') or [], dtype=float)),
        'pitAggr': np.atleast_2d(np.asarray(p.get('pitAggr') or [], dtype=float)),
        'labels': np.atleast_2d(np.asarray(p.get('labels') or [], dtype=float)),
        'labelsAggr': np.atleast_2d(np.asarray(p.get('labelsAggr') or [], dtype=float)),
    }


def tran_avg_via_cpp(solver, timeout=None):
    """
    `getTranAvg`, from `-a tran` over `options.timespan`.

    Returns (QNt, UNt, TNt), each an (nstations x nclasses) nested list of
    TranResult(t, metric) -- the same objects the native getter returns, so a
    caller reads `QNt[i][r].metric[-1]` without knowing which engine answered.

    THE HORIZON IS THE CALLER'S. line-cli refuses `-a tran` without `--tspan`
    rather than inventing one, so an unbounded or unstated `options.timespan` is
    refused HERE, where the option can be named, instead of arriving as an argv
    error. This is the twin of MATLAB's CPPLINE.tranAvg, down to the payload
    reading, and both leave the metricVal wrapping to their own callers.

    A (station, class) pair the engine sends no curve for stays None, exactly as
    the native getter leaves a disabled handle: an absent curve is not a zero
    one, and filling it here would invent the only series in the table.
    """
    from ..constants import TranResult

    ts = getattr(getattr(solver, 'options', None), 'timespan', None)
    ts = np.asarray(ts, dtype=float).ravel() if ts is not None else np.asarray([])
    if ts.size != 2 or not np.all(np.isfinite(ts)) or not (ts[0] < ts[1]):
        raise LineUnsupportedError(
            "getTranAvg under lang='cpp' needs a finite horizon: set options.timespan = "
            "[t0, t1] with t0 < t1 (for example Fluid(model, timespan=[0, 50])).", error_id='LINE:unsupported:Lang')
    flags = ['--tspan', '%r:%r' % (float(ts[0]), float(ts[1]))]
    if _cpp_token(solver) == 'ssa':
        step = getattr(solver.options, 'timestep', None)
        if step is not None and np.isfinite(step) and step > 0:
            flags.extend(['--timestep', repr(float(step))])
    p = analysis_via_cpp(solver, 'tran', timeout=timeout, flags=flags)

    sn = _resolve_struct(solver)
    M, K = int(sn.nstations), int(sn.nclasses)
    QNt = [[None] * K for _ in range(M)]
    UNt = [[None] * K for _ in range(M)]
    TNt = [[None] * K for _ in range(M)]
    for e in (p.get('curves') or []):
        # indexBase is 0 on the wire, as everywhere else in this protocol.
        i, r = int(e['station']), int(e['jobclass'])
        t = np.asarray(e.get('t') or [], dtype=float).ravel()
        QNt[i][r] = TranResult(t, np.asarray(e.get('QLen') or [], dtype=float).ravel())
        UNt[i][r] = TranResult(t, np.asarray(e.get('Util') or [], dtype=float).ravel())
        TNt[i][r] = TranResult(t, np.asarray(e.get('Tput') or [], dtype=float).ravel())
    return QNt, UNt, TNt


def sample_path_via_cpp(solver, numEvents, node=None, seed=None, timeout=None):
    """
    `sampleSys`/`sampleSysAggr`, and with `node` also `sample`/`sampleAggr`, from
    `-a sample`.

    THE SEED IS PART OF THE ANSWER. A trajectory is a measurement only with the
    stream that produced it, so the seed actually used comes back in the result
    rather than being left implicit in the CLI's default.
    """
    _assert_default_state(solver, 'sample/sampleSys')
    flags = ['--samples', str(int(numEvents))]
    if seed is not None:
        flags += ['--seed', str(int(seed))]
    if node is not None:
        flags += ['--node', str(int(node) + 1)]
    p = analysis_via_cpp(solver, 'sample', timeout=timeout, flags=flags)
    ev = [None if x is None else int(x) for x in (p.get('event') or [])]
    idx = np.asarray(p.get('state') or [], dtype=int)
    space = np.atleast_2d(np.asarray(p.get('space') or [], dtype=float))
    out = {
        't': np.asarray(p.get('t') or [], dtype=float),
        'state': idx,
        # The states THEMSELVES, from the space the payload carries: a trajectory
        # of indices into a chain the caller cannot see is not a trajectory.
        'stateRows': space[idx, :] if space.size and idx.size else np.zeros((0, 0)),
        'space': space,
        'event': ev,
        'sysAggr': np.atleast_2d(np.asarray(p.get('sysAggr') or [], dtype=float)),
        'seed': int(p.get('seed', 0)),
        'events': int(p.get('events', 0)),
    }
    if node is not None:
        out['nodeState'] = np.atleast_2d(np.asarray(p.get('nodeState') or [], dtype=float))
        out['nodeAggr'] = np.atleast_2d(np.asarray(p.get('nodeAggr') or [], dtype=float))
    return out


_CACHE_COLS = ['Node', 'JobClass', 'Item', 'List', 'ListCap', 'Items', 'HitProb',
               'DelayedHitProb', 'MissProb', 'HitRate', 'DelayedHitRate',
               'MissRate', 'ArvR', 'ResidT', 'ListCost']
_ITEM_COLS = ['Node', 'Item', 'List', 'ListCap', 'Size', 'Prob', 'Cost',
              'DelayedHitQLen', 'DelayedHitQLenFull']
# Columns of the two tables that carry names rather than metrics.
_TABLE_STRING_COLS = ('Node', 'JobClass')


def _table_via_cpp(solver, analysis, cols, timeout=None):
    """Rebuild one of the cache tables as the native getters' IndexedTable."""
    import pandas as pd

    from ..indexed_table import IndexedTable

    p = analysis_via_cpp(solver, analysis, timeout=timeout)
    if cols[0] not in p:
        raise LineExternalError(
            "line-cli did not return a structured '%s' table (keys: %s)."
            % (analysis, sorted(p.keys())), error_id='LINE:external:Cpp')
    n = len(p.get(cols[0]) or [])
    df = pd.DataFrame([{c: (p.get(c) or [None] * n)[i] for c in cols} for i in range(n)],
                      columns=cols)
    # A JSON null must become NaN, as in the native tables: left alone it arrives
    # as None, pandas types the whole column as object, and arithmetic on the
    # result silently breaks.
    for c in cols:
        if c not in _TABLE_STRING_COLS:
            df[c] = pd.to_numeric(df[c], errors='coerce')
    table = IndexedTable(df)
    if not getattr(solver, '_table_silent', False):
        print(table)
    return table


def cache_table_via_cpp(solver, timeout=None):
    """
    `getAvgCacheTable`, from `-a cache`.

    DELEGATED RATHER THAN REBUILT, because the native builder reads the hit,
    delayed-hit and miss probabilities off the Cache NODE OBJECTS, which only a
    native solve writes. Under `lang='cpp'` nothing writes them, so building the
    table here reported a plain cache -- hit and miss summing to one and the
    delayed-hit column flat zero -- for a model that has a retrieval system.
    That is the failure mode this bridge exists to prevent: numbers from one
    engine under another engine's `lang`.
    """
    return _table_via_cpp(solver, 'cache', _CACHE_COLS, timeout=timeout)


def item_table_via_cpp(solver, timeout=None):
    """`getAvgItemTable`, from `-a item`. Same reasoning as the cache table."""
    return _table_via_cpp(solver, 'item', _ITEM_COLS, timeout=timeout)


def export_odes_via_cpp(solver, notation='scalar', timeout=None):
    """
    `exportODEs`: the LaTeX document of the fluid drift, from `-a odes`.

    `--notation` REACHES THE EXPORTER, so 'matrix' returns the matrix document
    and not the scalar one under another name. A method whose drift has no single
    exported form -- `rmf`, where a Cache model's routing is rewritten between
    sweeps -- is refused by the C++ by name, as is a method whose symbolic export
    is unported (`minnormal`, which is what `default` resolves to on many models,
    so an explicit `method=` is often needed to reach this at all).
    """
    p = analysis_via_cpp(solver, 'odes', timeout=timeout,
                         flags=['--notation', str(notation)])
    tex = p.get('latex')
    if not isinstance(tex, str) or not tex.strip():
        raise LineExternalError("line-cli's -a odes payload carries no LaTeX document.", error_id='LINE:external:Cpp')
    return tex


# --- layered networks (SolverLN) -------------------------------------------
#
# THE LAYERED PATH HAS TWO WIRE FORMATS AND PICKS BY WHAT THE MODEL CARRIES.
# `.lqnx` is the default: it is the LQNS file format, so the same bytes are what
# an external tool would read, and line-cli's `lqn_reader` covers all of it. It
# is however LOSSIER than the JSON interchange -- the schema accepts think-time
# on a REFERENCE task only, and `writeXML` warns and drops a non-reference
# task's -- so a model carrying one is serialized with `save_model` instead and
# read back by line-cli's `lqn_json_reader`, which takes think time on any task.
# The CLI decides by content (`is_layered_json`), so no `-i` is passed with it.
#
# The choice is per-model rather than always-JSON because the two readers do not
# cover the same models: `lqn_json_reader` refuses `fanIn`/`fanOut` replication,
# which the .lqnx reader carries. Defaulting to .lqnx keeps those solvable and
# moves only the models the XML cannot express.
#
# The C++ LnOptions defaults (iter_max=200, iter_tol=5e-3, interlocking, relax
# 'fixed'/0.5, srvn layering) are the same as the native SolverLN defaults, so an
# untouched option is not forwarded and the two engines start from one setting.

_LN_DEFAULT_ITER_MAX = 200
_LN_DEFAULT_ITER_TOL = 5e-3
# The LN method names line-cli's layered path takes (its layered knob check).
_LN_CLI_METHODS = ('moment3', 'mw.upper', 'mw.lower', 'srvn', 'srvn.ph', 'srvn.cs', 'flat',
                   'flat.cs', 'flat.ph', 'srvncs', 'ph', 'cs', 'flatcs', 'flatph', 'squashed',
                   'squashed.ph')


def _ln_layer_solver(solver):
    """
    Resolve the C++ `--layer-solver` value from the layer solvers the native
    SolverLN actually built, refusing anything the port has no layer engine for.

    The C++ layered path runs its layers under SolverMVA, SolverNC, SolverFluid,
    SolverSSA, SolverMAM, SolverCTMC, SolverLDES or SolverJMT (`solve_layer_*` in
    cpp/include/line/solvers/ln/solver_ln.h). Anything else is REFUSED BY NAME
    rather than served with MVA layers: the layer solver is what the fixed point
    is a fixed point of, so substituting it answers a different question. NC was refused here long after the C++ engine gained
    `--layer-solver nc`, and the stale refusal, not a missing engine, is why
    lqn_twotasks and lqn_ofbiz reported no table at all on the P2C row.
    """
    names = []
    cls = getattr(solver, '_layer_solver_cls', None)
    if cls is not None:
        # THE FACTORY IS THE DECLARATION; the built list is the declaration AFTER
        # per-layer substitution. When the caller named a class, that class alone
        # decides the ensemble knob.
        return _ln_resolve_one(getattr(cls, '__name__', str(cls)))
    for probe in (getattr(solver, 'solvers', None) or []):
        if probe is None:
            continue
        nm = None
        getname = getattr(probe, 'getName', None)
        if getname is not None:
            nm = getname()
        names.append(nm if nm else type(probe).__name__)
    # No layers built yet -- the normal case here, since a delegated solve never
    # enters iterate(). Ask the solver to name what its FACTORY produces before
    # falling back to the native default: a lambda factory records no
    # `_layer_solver_cls`, so defaulting to MVA ran `--layer-solver mva` for
    # every `LN(model, lambda m: NC(m, opts))`.
    if not names:
        probe = getattr(solver, 'probe_layer_solver_name', None)
        probed = probe() if probe is not None else None
        # What the FACTORY produces is a declaration, so a MAM or CTMC factory is
        # an ensemble-wide choice here, not the per-layer substitution below.
        return _ln_resolve_one(probed if probed else 'MVA')

    resolved = set()
    for nm in names:
        n = str(nm).replace('Solver', '').upper()
        if n in ('MAM', 'CTMC'):
            # NOT A CHOICE, A SUBSTITUTION, and one the C++ makes for itself:
            # `solve_layer` sends a layer carrying a finite capacity region to
            # CTMC and a layer carrying a SetupTask's setup / delay-off times to
            # MAM, exactly as the native SolverLN does before it reaches the
            # user's factory. Reading it back off the BUILT layer list as if the
            # caller had asked for it refused lqn_setup, whose factory returns
            # MVA and whose host layer the substitution moved to MAM.
            continue
        if n == 'MVA':
            resolved.add('mva')
        elif n in ('FLD', 'FLUID'):
            resolved.add('fluid')
        elif n in ('NC', 'COMOM'):
            resolved.add('nc')
        elif n == 'SSA':
            resolved.add('ssa')
        elif n == 'LDES':
            resolved.add('ldes')
        elif n == 'JMT':
            resolved.add('jmt')
        else:
            raise LineUnsupportedError(
                "lang='cpp' runs the LQN layers under SolverMVA, SolverNC, SolverFluid, "
                "SolverSSA, SolverMAM, SolverCTMC, SolverLDES or SolverJMT; this SolverLN builds a '%s' "
                "layer solver, which the C++ "
                "port has no layered engine for. Solve it with lang='python' (or "
                "lang='java'), or build the SolverLN with one of those layer "
                "factories." % nm, error_id='LINE:unsupported:Lang')
    if len(resolved) > 1:
        raise LineUnsupportedError(
            "lang='cpp' takes ONE layer solver for the whole ensemble (the C++ "
            "--layer-solver knob is per-ensemble, like the reference's factory argument), "
            "but this SolverLN mixes %s across layers." % sorted(resolved), error_id='LINE:unsupported:Lang')
    if resolved:
        return resolved.pop()
    # Every built layer is CTMC or MAM. Ask the FACTORY: a SolverCTMC/SolverMAM
    # factory is the caller's ensemble-wide choice, while one that substitutes
    # them per layer names its own engine on the other layers. Neither answer
    # leaves the C++ re-deriving a different per-layer choice.
    probe = getattr(solver, 'probe_layer_solver_name', None)
    probed = probe() if probe is not None else None
    return _ln_resolve_one(probed) if probed else 'mva'


def _ln_resolve_one(nm):
    """The `--layer-solver` value for ONE named layer-solver class."""
    n = str(nm).replace('Solver', '').upper()
    if n == 'MVA':
        return 'mva'
    if n in ('FLD', 'FLUID'):
        return 'fluid'
    if n in ('NC', 'COMOM'):
        return 'nc'
    if n == 'SSA':
        return 'ssa'
    if n == 'MAM':
        return 'mam'
    if n == 'CTMC':
        return 'ctmc'
    if n == 'LDES':
        return 'ldes'
    if n == 'JMT':
        return 'jmt'
    raise LineUnsupportedError(
        "lang='cpp' runs the LQN layers under SolverMVA, SolverNC, SolverFluid, SolverSSA, "
        "SolverMAM, SolverCTMC, SolverLDES or SolverJMT; this SolverLN builds a '%s' layer solver, which the C++ port has no "
        "layered engine for. Solve it with lang='python' (or lang='java'), or build the "
        "SolverLN with one of those layer factories." % nm, error_id='LINE:unsupported:Lang')


def _ln_sim_flags(solver):
    """
    `--samples` / `--seed` for a SIMULATED layer engine: the run length is the
    FACTORY's (the layer solver's own options.samples), the stream SolverLN's own
    seed, which line-cli schedules per layer and iteration as the native solver's
    rm/crn seed control does.
    """
    flags = []
    samples = None
    factory = getattr(solver, 'solver_factory', None)
    for layer in (getattr(solver, 'ensemble', None) or []):
        if layer is None or factory is None:
            continue
        try:
            probe = factory(layer)
        except (ValueError, NotImplementedError, RuntimeError):
            continue
        samples = getattr(getattr(probe, 'options', None), 'samples', None)
        break
    if samples is not None:
        try:
            samples = int(round(float(samples)))
        except (TypeError, ValueError):
            samples = None
    if samples is not None and samples > 0:
        flags += ['--samples', str(samples)]
    seed = getattr(getattr(solver, 'options', None), 'seed', None)
    if seed is not None and int(seed) > 0:
        flags += ['--seed', str(int(seed))]
    return flags


def _lqnx_lossy_tasks(solver):
    """
    Name the tasks whose think time an `.lqnx` serialization of this model would
    drop, i.e. the non-reference ones that carry one.

    The lqnx schema accepts think-time on a REFERENCE task only, and `writeXML`
    reports the loss and writes the file anyway (lqns would reject it
    otherwise). LINE does give a non-reference task's think time to its callers,
    so a model carrying one solves to DIFFERENT numbers through that transport:
    on gallery_lqn_basic, T3's think time caps its throughput at
    multiplicity/think = 25/4 and drops it from 66.4 to 6.22. A non-empty
    return therefore does not refuse the solve -- it routes it through
    `save_model` instead, whose reader takes think time on any task.
    """
    lqn = getattr(solver, 'lqn', None)
    if lqn is None:
        return []
    think = getattr(lqn, 'think', None)
    if think is None:
        return []
    items = think.items() if isinstance(think, dict) else enumerate(think)
    offenders = []
    for idx, mean_or_dist in items:
        if mean_or_dist is None:
            continue
        idx = int(idx)
        # A non-dict `think` is 0-indexed with position 0 unused, matching how
        # _construct() reads it.
        if not isinstance(think, dict):
            idx += 1
        if idx <= int(getattr(lqn, 'tshift', 0)):
            continue
        if isinstance(mean_or_dist, (int, float)):
            mean = float(mean_or_dist)
        else:
            getter = getattr(mean_or_dist, 'getMean', getattr(mean_or_dist, 'get_mean', None))
            try:
                mean = float(getter()) if getter is not None else 0.0
            except (TypeError, ValueError):  # mean not a scalar number
                mean = 0.0
        if mean > 0 and not solver._is_ref_task(idx):
            offenders.append(solver._get_hashname(idx))
    return offenders


def _ln_knobs(solver):
    """
    Translate the native SolverLN options into layered-path CLI flags, refusing
    every setting the flag set cannot carry.

    A knob with no CLI counterpart is an error and not a silent drop, since it
    would answer a different question under the caller's `lang`. The relaxation
    knobs travel as `--relax*`. `layering` has no flag, but folds into `--method`
    exactly.
    """
    args = []
    opts = getattr(solver, 'options', None)
    if opts is None:
        return args

    method = getattr(opts, 'method', None)
    method = str(method).lower() if method is not None else 'default'
    if method == '':
        method = 'default'
    cfg0 = getattr(solver, '_caller_config', None) or getattr(opts, 'config', None)
    try:
        layering = cfg0.get('layering', 'srvn') if cfg0 is not None else 'srvn'
    except AttributeError:
        layering = getattr(cfg0, 'layering', 'srvn')
    layering = str(layering or 'srvn').lower()
    # --method on the layered path names the LN METHOD: line-cli takes every name
    # SolverLN.listValidMethods lists plus the aliases ln_requested_method folds,
    # and C++ SolverLN::build_layers resolves them as the native build does.
    # line-cli has no config['layering'], so a flat layering is folded into the
    # method here exactly as the native build folds it: every srvn request becomes
    # flat.cs, srvn.ph is refused, and the flat.* names stand as given.
    if layering not in ('srvn', 'flat', 'squashed'):
        raise LineInputError(
            "Unknown layering strategy '%s', use 'srvn' or 'flat'." % layering,
            error_id='LINE:input:Option')
    if layering != 'srvn' and method not in ('mw.upper', 'mw.lower'):
        from .solver_ln.solver_ln import ln_requested_method
        req = ln_requested_method(method)
        if req in ('srvn', 'srvn.cs'):
            method = 'flat.cs'
        elif req == 'srvn.ph':
            raise LineUnsupportedError(
                "method='srvn.ph' requires the srvn layering, because it replaces each server by "
                "a submodel of its own; got '%s'. Use method='srvn.cs' for that layering." % layering,
                error_id='LINE:unsupported:Method')
        elif req not in ('flat.cs', 'flat.ph'):
            raise LineUnsupportedError(
                "lang='cpp' squashes the servers only under the flat.cs and flat.ph methods, and has "
                "no flat variant of options.method='%s'. Use lang='python' for it." % method,
                error_id='LINE:unsupported:Lang')
    if method != 'default':
        if method not in _LN_CLI_METHODS:
            raise LineUnsupportedError(
                "lang='cpp' forwards the LN methods (srvn*, flat*, moment3, mw.upper, mw.lower) "
                "to line-cli; options.method='%s' is none of them. Use lang='python' for it."
                % method, error_id='LINE:unsupported:Lang')
        args += ['--method', method]

    iter_tol = _forward_if_overridden(getattr(opts, 'iter_tol', None), _LN_DEFAULT_ITER_TOL)
    if iter_tol is not None:
        args += ['--iter_tol', repr(float(iter_tol))]
    im = _forward_if_overridden(getattr(opts, 'iter_max', None), _LN_DEFAULT_ITER_MAX)
    if im is not None:
        try:
            im = int(im)
        except (TypeError, ValueError):
            im = None
        if im is not None and im > 0:
            args += ['--iter_max', str(im)]

    cfg = getattr(opts, 'config', None)
    # SolverLN's srvn.ph build turns interlocking off on a copy; line-cli takes that decision itself.
    cfg = getattr(solver, '_caller_config', None) or cfg
    if cfg is not None:
        def _cfg(key, default):
            try:
                v = cfg.get(key, default)
            except AttributeError:
                v = getattr(cfg, key, default)
            return default if v is None else v

        if not bool(_cfg('interlocking', True)):
            args.append('--no-interlocking')
        relax = str(_cfg('relax', 'fixed')).lower()
        if relax not in ('none', 'fixed', 'adaptive', 'auto'):
            raise LineUnsupportedError(
                "config['relax']='%s' is not one of none, fixed, adaptive, auto" % relax,
                error_id='LINE:unsupported:Lang')
        for key, flag, default in (('relax', '--relax', 'fixed'),
                                   ('relax_factor', '--relax-factor', 0.5),
                                   ('relax_min', '--relax-min', 0.1),
                                   ('relax_history', '--relax-history', 5)):
            v = _cfg(key, default)
            if key == 'relax':
                v = relax
            if str(v).lower() != str(default).lower():
                args += [flag, str(v)]
        # the interlock knobs line-cli carries, sent only when they differ from its own defaults
        for key, flag, default in (('interlock_method', '--interlock-method', 'ilrate'),
                                   ('interlock_maxpaths', '--interlock-maxpaths', 32),
                                   ('interlock_refpath_scope', '--interlock-refpath-scope', 'merging')):
            v = _cfg(key, default)
            if str(v).lower() != str(default).lower():
                args += [flag, str(v)]
    # After the refusals above, which say more about their own keys than the generic one does.
    from .config_validate import refuse_unforwarded, validate_options
    from .solver_ln.solver_ln import SolverLNOptions
    ln_defaults = SolverLNOptions().config
    validate_options(opts, solver='LN', defaults=ln_defaults, lang='cpp')
    # ln_transient* select the transient coupling, which this avg-only path never runs (nor would the
    # native solver for an average); the rest are carried by the flags above.
    refuse_unforwarded(cfg, ('interlocking', 'layering', 'relax', 'relax_factor', 'relax_min', 'relax_history',
                             'interlock_method', 'interlock_maxpaths', 'interlock_refpath_scope', 'ln_transient',
                             'ln_transient_channels'),
                       "line-cli layered command line (lang='cpp')", solver='LN', defaults=ln_defaults,
                       hint="Use lang='python' for it.")
    return args


def solve_lqn_via_cpp(solver, timeout=None, arith=None, analysis='avg', extra_flags=None):
    """
    Serialize the solver's LayeredNetwork, run `line-cli` on it and return the
    parsed JSON object ({model, arith, layers, iterations, converged, seconds,
    rows}).

    The wire format is `.lqnx` unless that would drop a non-reference task's
    think time, in which case the model.json interchange carries it instead --
    see `_lqnx_lossy_tasks`. Caches, item entries and setup / delay-off times
    ride the `.lqnx` dialect itself (see LayeredNetwork.writeXML).

    ONE subprocess solves the whole ensemble, as in `ln_ensemble_avg_via_jar`:
    letting the native fixed point run and dispatching each layer separately
    would spawn one process per layer per iteration.
    """
    binary = find_line_cli()
    model = _get_model(solver)
    lossy = _lqnx_lossy_tasks(solver)
    layer_solver = _ln_layer_solver(solver)

    opts = getattr(solver, 'options', None)
    if arith is None and opts is not None:
        arith = getattr(opts, 'arith', None)
    if arith and layer_solver == 'fluid' and str(arith) != 'double':
        # line-cli refuses this itself; naming it here says which of the two
        # settings has to change instead of surfacing a bare CLI refusal.
        raise LineUnsupportedError(
            "the C++ fluid layer solver is double-precision only; arith='%s' cannot be "
            "combined with Fluid layers." % arith, error_id='LINE:unsupported:Lang')

    tmpdir = tempfile.mkdtemp(prefix='line_cpp_lqn_')
    try:
        if lossy:
            # No `-i`: line-cli takes the layered path off the document's own
            # `type`, and naming `-i json` would send it to the Network reader.
            from ..io.linemodel_io import save_model
            model_path = os.path.join(tmpdir, 'model.json')
            save_model(model, model_path)
            fmt_args = []
        else:
            model_path = os.path.join(tmpdir, 'model.lqnx')
            model.writeXML(model_path)
            fmt_args = ['-i', 'lqnx']
        # -s ln and -s ln.mva are the same engine in line-cli (the layer solver
        # comes from --layer-solver, not from the token), so the token is left at
        # 'ln' and the layer engine is stated once, explicitly.
        cmd = [binary, '-f', model_path] + fmt_args + ['-s', 'ln', '-a', str(analysis), '-o', 'json',
               '--layer-solver', layer_solver]
        if extra_flags:
            cmd += [str(f) for f in extra_flags]
        if arith:
            cmd += ['--arith', str(arith)]
        cmd += _ln_knobs(solver)
        if layer_solver in ('ssa', 'ldes', 'jmt'):
            cmd += _ln_sim_flags(solver)
        with _timeutil.arm(_timeutil.budget_of(opts)):
            return _run_line_cli(binary, cmd, timeout=timeout)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def ln_sens_table_via_cpp(solver, method='auto', step=None, scheme='forward', timeout=None):
    """
    `SolverLN.getSensitivityTable` from `line-cli -s ln -a sens`: one row per
    (Layer, Station, JobClass), the within-layer derivative of the layer solver
    with the layer parameters of the fixed point held fixed, as the native table
    reports it. Returns ``(rows, summary_method)`` where each row is a dict with the
    seven table columns. The per-layer second outputs of the native table have no
    wire form, so the caller leaves them None.
    """
    flags = []
    if method and str(method).lower() != 'auto':
        flags += ['--sens-method', str(method)]
    if scheme and str(scheme).lower() != 'forward':
        flags += ['--sens-scheme', str(scheme)]
    if step is not None:
        flags += ['--sens-step', repr(float(step))]
    results = solve_lqn_via_cpp(solver, timeout=timeout, analysis='sens', extra_flags=flags)
    rows = results.get('rows') if isinstance(results, dict) else None
    if not isinstance(rows, list):
        raise LineExternalError(
            "line-cli did not return a layered sensitivity table (keys: %s)."
            % (list(results.keys()) if isinstance(results, dict) else type(results)),
            error_id='LINE:external:Cpp')
    # line-cli names layers, stations and classes by the LQN element HASHNAME
    # ('P:P1', 'T:T2', 'R:T1'), the type prefix MATLAB's getStruct and the C++
    # reader build. The native python lsn.hashnames carry no prefix, so the
    # native table reads 'P1'/'T2'/'T1'; drop the prefix so both tables agree.
    import re
    untag = re.compile(r'^[PHRTCEIA]:')

    def name(v):
        return untag.sub('', str(v))

    out = []
    for r in rows:
        out.append({'Layer': name(r['Layer']), 'Station': name(r['Station']), 'JobClass': name(r['JobClass']),
                    'dTput_dRate': float(r['dTput_dRate']), 'dRespT_dRate': float(r['dRespT_dRate']),
                    'dQLen_dRate': float(r['dQLen_dRate']), 'dUtil_dRate': float(r['dUtil_dRate'])})
    return out, str(results.get('method') or '')


def ln_avg_table_via_cpp(solver, timeout=None):
    """
    Delegate a layered getAvgTable() to `line-cli`, returning a DataFrame with
    the native layered columns (Node, NodeType, QLen, Util, RespT, ResidT, ArvR,
    Tput), one row per LQN element in LQN index order.

    ROWS ARE REORDERED INTO NATIVE LQN INDEX ORDER, keyed by element name. The
    two orders are NOT the same: line-cli indexes the elements as the `.lqnx`
    file declares them, which groups tasks under their processor, while the
    native struct numbers tasks in model-declaration order. On a model whose
    tasks are declared in one order and hosted in another (T1 on P1, T2 on P3,
    T3 on P2) the two tables carry the same numbers against different rows, and a
    positional comparison reads that as a 6x utilization error.

    ArvR is all-NaN because the C++ layered result has no arrival-rate vector --
    and so does the native table, whose AN is never filled ("not available yet"),
    so the two agree by construction rather than by omission.
    """
    import numpy as np
    import pandas as pd

    results = solve_lqn_via_cpp(solver, timeout=timeout)
    rows = results.get('rows') if isinstance(results, dict) else None
    if not isinstance(rows, list):
        raise LineExternalError(
            "line-cli did not return a layered AvgTable (keys: %s)."
            % (list(results.keys()) if isinstance(results, dict) else type(results)), error_id='LINE:external:Cpp')
    # The layered fixed point may stop on iter_max; mirror the flag onto the
    # native solver so a delegated solve cannot report convergence it never
    # reached, and record the iteration count the same way iterate() does.
    if 'converged' in results:
        solver.hasconverged = bool(results['converged'])
    if 'iterations' in results:
        try:
            solver.it = int(results['iterations'])
        except (TypeError, ValueError):
            pass

    by_name = {}
    for r in rows:
        by_name[str(r.get('node'))] = r
    lqn = solver.lqn
    out = []
    missing = []
    # LQN element indices run 0..nidx-1, the same space the native table walks
    for idx in range(int(lqn.nidx)):
        name = solver._get_hashname(idx)
        r = by_name.get(name)
        if r is None:
            missing.append(name)
            continue
        kind = str(r.get('type'))
        native_kind = solver._get_type_name(idx)
        if kind != native_kind:
            # The two ports disagree on what this element IS, which is a
            # structural difference in how the model was read, not a numeric one.
            raise LineExternalError(
                "line-cli reports element '%s' as a %s where the native struct has a %s; "
                "the two ports read the .lqnx differently." % (name, kind, native_kind), error_id='LINE:external:Cpp')
        out.append({'Node': name, 'NodeType': native_kind,
                    'QLen': r.get('QLen'), 'Util': r.get('Util'), 'RespT': r.get('RespT'),
                    'ResidT': r.get('ResidT'), 'ArvR': np.nan, 'Tput': r.get('Tput')})
    if missing:
        raise LineExternalError(
            "line-cli returned no row for LQN element(s) %s; the .lqnx interchange did not "
            "carry the whole model." % ', '.join(missing), error_id='LINE:external:Cpp')
    df = pd.DataFrame(out, columns=_LN_COLS)
    # A JSON null is an undefined metric and must read as NaN, as in the native
    # table; left alone it arrives as None and types the column as object.
    for c in ('QLen', 'Util', 'RespT', 'ResidT', 'ArvR', 'Tput'):
        df[c] = pd.to_numeric(df[c], errors='coerce')
    return df


def ln_ensemble_avg_via_cpp(solver, timeout=None):
    """
    Delegate a layered getEnsembleAvg() to `line-cli`, returning
    (QN, UN, RN, TN, AN, WN) as (nidx,) arrays indexed by LQN absolute index,
    matching the native SolverLN.get_ensemble_avg contract.
    """
    import numpy as np

    df = ln_avg_table_via_cpp(solver, timeout=timeout)
    lqn = solver.lqn
    nidx = int(lqn.nidx)
    QN, UN, RN, TN, AN, WN = (np.full(nidx, np.nan) for _ in range(6))
    # Index by element name, not by row order: line-cli emits the elements in
    # LQN index order, and asserting that here rather than assuming it turns a
    # future reordering into missing rows instead of silently shifted metrics.
    name2idx = {solver._get_hashname(idx): idx for idx in range(nidx)}
    for row in df.itertuples(index=False):
        idx = name2idx.get(row.Node)
        if idx is None:
            continue
        QN[idx] = row.QLen
        UN[idx] = row.Util
        RN[idx] = row.RespT
        TN[idx] = row.Tput
        AN[idx] = row.ArvR
        WN[idx] = row.ResidT
    return QN, UN, RN, TN, AN, WN
