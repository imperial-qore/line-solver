/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_CAPI_LINE_CAPI_H
#define LINE_CAPI_LINE_CAPI_H

/*
 * The C ABI over the LINE engine.
 *
 * This header is C99 and contains no C++ whatever: no default arguments, no
 * `bool`, no namespace, no overload. That is not a style preference. R compiles
 * `src/` as C, and so does every other host that reaches a shared library
 * through a foreign-function interface, so a header that only happens to parse
 * as C++ is a header those hosts cannot use. `r/tests/capi_smoke.c` compiles it
 * with `-std=c99 -Wall -Wextra -Werror` for exactly this reason: the C++ test
 * suite cannot catch a C++-ism here, because to it there is nothing to catch.
 *
 * WHAT IT IS. `line_capi_run` takes the argument vector of `line-cli` and runs
 * it in-process. The whole vocabulary is therefore reachable -- every solver,
 * every `-a` analysis, every input format, `--api`, `--find-solver`,
 * `--help-all` -- because the vocabulary IS the argument vector and this
 * carries it verbatim. There is no knob struct to widen when a flag is added.
 *
 * WHY NOT JUST SPAWN THE BINARY. A host that shells out pays a process and a
 * 116 MB image per solve, which a parameter sweep notices; it has to scan the
 * output for the first `{` because the solver banner precedes the object; it
 * cannot tell a refusal apart by kind, only by exit status and prose; and
 * anything the engine prints lands in the host's console, which on Windows and
 * inside RStudio means it lands nowhere. This returns the documents already
 * separated, the diagnostics as data, and the failure with a stable identifier.
 *
 * THE RESULT IS ALWAYS ONE JSON DOCUMENT, of one shape, whatever was asked:
 *
 *   { "abi": 1,
 *     "status": 0,
 *     "documents": [ { "avg": { ... } } ],
 *     "text": "SolverMVA arith=double method=egflin ...\n{...}\n",
 *     "diagnostics": "",
 *     "error": null }
 *
 * and on failure `"error": {"id": "line:unsupported", "message": "..."}`.
 * `documents` is always an array, even for a single analysis, and it is
 * PARTIAL ON FAILURE by design: `-a avg,sens` whose `sens` arm throws has
 * already produced the `avg` envelope and the command line would have printed
 * it. `status` is the authority on whether the run as a whole succeeded.
 *
 * OWNERSHIP IS ONE RULE. Every `char *` this library returns was allocated by
 * this library and is released by `line_capi_free`, never by the host's
 * `free()`. The two can differ: a host may load a library linked against a
 * different C runtime, and on Windows they routinely do.
 *
 * THREADING. `line_capi_run`, `line_capi_api_invoke`, `line_capi_model_index`
 * and `line_capi_validate` serialize on one process-wide mutex. Three things
 * force it: the file-scope state in `line_cli.cpp`, the `LineConsole` session
 * singleton, and the fact that capturing output means redirecting process-
 * global file descriptors. `line_capi_abi_version`, `line_capi_free` and
 * `line_capi_version_json` take no lock. R calls into `.Call` from one thread,
 * so the lock costs an R host nothing.
 */

#ifdef __cplusplus
extern "C" {
#endif

/*
 * The compatibility gate.
 *
 * A host records this at COMPILE time and compares it against
 * `line_capi_abi_version()` at load time. With a static link the two can never
 * differ, which is the point: the check costs one integer comparison and it is
 * the only thing standing between a mismatched shared object and a segfault
 * with no explanation. Bump it when a signature or a document key changes
 * meaning; adding a new function or a new key does not require a bump.
 */
#define LINE_CAPI_ABI_VERSION 1

/* Flags for line_capi_run. */
#define LINE_CAPI_CAPTURE_TEXT 0x1u /* fd 1 -> the "text" key        */
#define LINE_CAPI_CAPTURE_DIAG 0x2u /* fd 2 -> the "diagnostics" key */
#define LINE_CAPI_COLLECT_JSON 0x4u /* fill "documents"              */
/*
 * Permit `-p`, which opens a listening socket and serves until its request
 * budget runs out. OFF unless asked for: a host that forwards a user's
 * argument string would otherwise be handing that user a way to block the
 * calling thread indefinitely. This is a capability, not a safety check.
 */
#define LINE_CAPI_ALLOW_SERVER 0x8u

/* What a host almost always wants. */
#define LINE_CAPI_DEFAULT \
    (LINE_CAPI_CAPTURE_TEXT | LINE_CAPI_CAPTURE_DIAG | LINE_CAPI_COLLECT_JSON)

/*
 * Status codes. 0, 2 and 3 are the CLI's own exit codes and mean here exactly
 * what they mean there; 4 is minted for this boundary and cannot come from a
 * command line, because a command line cannot get the arguments this wrong.
 */
#define LINE_CAPI_OK 0        /* the run succeeded                        */
#define LINE_CAPI_ERROR 2     /* a line::Error: see the error id          */
#define LINE_CAPI_INTERNAL 3  /* some other std::exception                */
#define LINE_CAPI_MISUSE 4    /* a null out pointer, a negative argc, ... */

/** LINE_CAPI_ABI_VERSION as the loaded library was compiled with it. */
int line_capi_abi_version(void);

/** Release any string this library returned. A null pointer is a no-op. */
void line_capi_free(char *p);

/**
 * Run one `line-cli` invocation in-process.
 *
 * @param argc       number of elements of @p argv.
 * @param argv       the argument vector WITHOUT argv[0], e.g.
 *                   {"-f", "m.json", "-s", "mva", "-a", "avg", "-o", "json"}.
 *                   A leading program name would be parsed as a stray
 *                   positional argument, so do not pass one.
 * @param stdin_text the model document, as if piped to the binary. NULL means
 *                   no stdin at all, which is not the same as "" -- an empty
 *                   document must reach the reader and produce the reader's
 *                   own refusal.
 * @param flags      LINE_CAPI_DEFAULT, or a combination of the flags above.
 * @param out_json   receives the result document. Always written on a non-
 *                   LINE_CAPI_MISUSE return, including every failure, so a
 *                   caller reads the error from the document rather than from
 *                   the return value. Release it with line_capi_free.
 *
 * @return one of the LINE_CAPI_* status codes, the same value the document's
 *         "status" key carries.
 */
int line_capi_run(int argc, const char *const *argv, const char *stdin_text,
                  unsigned flags, char **out_json);

/**
 * Call one registry function directly, skipping the command line.
 *
 * `--api` reaches the same functions through `line_capi_run`, and going
 * that way is correct. This exists because `line/reg/api_dispatch.h` names
 * `api_invoke` as the boundary a host binding should call, and the direct
 * route skips `parse_args` and the args-from-file-or-stdin staging entirely --
 * which matters to a host calling it in a loop.
 *
 * NOTE FOR ANY HOST WITH COLUMN-MAJOR MATRICES: the arguments here are
 * ROW-MAJOR, as JSON nested arrays are everywhere in this project. R's
 * `matrix()` is column-major and MATLAB's is too, so such a host must
 * transpose on the way in AND on the way out. Getting this wrong is silent for
 * every symmetric argument and wrong for every other one.
 *
 * @param arith one of "double", "long double", "float128", "rational",
 *              or NULL for the default.
 */
int line_capi_api_invoke(const char *name, const char *arith,
                         const char *args_json, char **out_json);

/** The registry's catalogue, as the JSON `--list-api` would print. */
char *line_capi_api_list(void);

/**
 * Version and build features, as JSON.
 *
 * Reports `lapack`, `highs` and `symengine` as booleans, so a host can
 * tell a user what this build will refuse BEFORE they run something it
 * refuses. Also reports the CLI's own version string separately from the
 * project version, because the two have drifted and conflating them would hide
 * that rather than fix it.
 */
char *line_capi_version_json(void);

/**
 * The index a host needs to lay out a result matrix, without owning the rule.
 *
 * Returns `nodes`, `nodeTypes`, `classes`, `classTypes`, `stations`,
 * `nodeToStation`, `stationToNode` and `refstat` for a model document. A host
 * building an (M x K) matrix from the `avg` table needs to know which nodes are
 * stations and in what order; deriving that host-side means reimplementing a
 * LINE semantic in a language that has no business owning it, and a fifth
 * implementation of a rule is a fifth thing to drift.
 *
 * INDICES ARE 0-BASED here, as they are in the `line-model` document itself.
 * The `-n`/`-c` flags of the C++ CLI are 1-based; these are not those.
 */
int line_capi_model_index(const char *model_json, char **out_json);

/**
 * Read a model document and report whether the reader accepts it.
 *
 * The reader refuses by name -- an unknown scheduling strategy, a distribution
 * whose parameters do not fit, a routing matrix that does not sum -- and this
 * is that refusal without a solve behind it. Cheap enough for a `validate()`
 * method and for a documentation example that wants to assert acceptance
 * without spending a solve to do it.
 */
int line_capi_validate(const char *model_json, char **out_json);

/**
 * Install a callback polled during a run; a non-zero return aborts it.
 *
 * WHAT THIS IS FOR. R's `R_CheckUserInterrupt()` longjmps, so it cannot be
 * called from a frame with C++ destructors above it without skipping them.
 * The host therefore polls its own interrupt flag inside this callback and
 * returns non-zero, and the run unwinds normally through
 * `line::Error`, arriving as a `line:interrupt` failure.
 *
 * WHERE IT IS ACTUALLY POLLED, stated precisely because a half-working
 * interrupt is worse than none: between the analyses of a comma-separated
 * `-a` list, and at each JSON document emission. That covers a multi-analysis
 * run and a host-driven sweep, which is where a long wait usually accumulates.
 *
 * IT DOES NOT INTERRUPT A SINGLE LONG SOLVE. `-s ssa --samples 1e9` and a
 * stiff fluid integration are inside engine loops that take no callback, and
 * threading one through them is an engine-wide change this boundary cannot
 * make on its own. Until that exists, a host should bound such a run with the
 * knobs the engine already has (`--samples`, `--iter_max`, `--timespan`)
 * rather than rely on being able to stop it.
 *
 * Pass a NULL callback to remove one. The callback is process-global and is
 * read under the same lock as the run.
 */
void line_capi_set_interrupt(int (*cb)(void *user), void *user);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* LINE_CAPI_LINE_CAPI_H */
