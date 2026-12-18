"""Filesystem helpers shared by the subprocess-backed solvers.

Port from:
    - matlab/lineTempName.m
    - jar/src/main/java/jline/io/SysUtils.java (lineTempName)
"""

import getpass
import os
import re
import tempfile


def user_temp_root() -> str:
    """The per-user staging root under the system temp dir, ``<tmp>/line_<user>``.

    The system temp dir is shared by every user of a machine, and the first one
    to stage a model used to create ``<tmp>/line_workspace`` mode 755, locking
    everyone else out of it (picard02, 2026-11-30: every JMT case of a jar phase
    failed with AccessDeniedException). A user-named parent cannot be claimed by
    anyone else. Mirrors ``SysUtils.userTempRoot`` and MATLAB ``lineTempName``.
    """
    try:
        user = getpass.getuser()
    except (KeyError, OSError):
        user = ''
    safe = re.sub(r'[^A-Za-z0-9._-]', '_', user or '')
    return os.path.join(tempfile.gettempdir(), 'line_' + (safe or 'user'))


def line_temp_name(solvername: str = '', dockermountable: bool = False) -> str:
    """Create and return a private staging directory for one solver run.

    Mirrors MATLAB ``lineTempName`` and the JAR's ``SysUtils.lineTempName``:
    the directory is ``<root>/line_workspace/<solvername>/tmp_<random>``, and
    the root is, in order of precedence,

      1. ``$LINE_WORKSPACE_ROOT`` when set. run-tests.sh sets it when a solver is
         wrapped in a container, so the staging path is one the daemon can
         bind-mount; no solver needs to know a container is involved.
      2. ``$HOME/.line`` when ``dockermountable``, because snap-confined Docker
         cannot bind-mount the system temp dir.
      3. the per-user ``<tmp>/line_<user>`` (:func:`user_temp_root`).

    Honouring ``$LINE_WORKSPACE_ROOT`` is not cosmetic: a solver that stages
    under /tmp regardless hands the container a path it cannot see, and the run
    fails with the model file "missing" rather than with anything naming the
    cause.
    """
    baseroot = user_temp_root()
    if dockermountable:
        home = os.path.expanduser('~')
        if home:
            baseroot = os.path.join(home, '.line')

    envroot = os.environ.get('LINE_WORKSPACE_ROOT', '').strip()
    if envroot:
        baseroot = envroot

    basedir = os.path.join(baseroot, 'line_workspace', solvername or '')
    os.makedirs(basedir, exist_ok=True)
    return tempfile.mkdtemp(prefix='tmp_', dir=basedir)
