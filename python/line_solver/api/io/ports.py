"""Host ports of the LINE service containers.

Every ``imperialqore/*-rest`` image listens on 8080 *inside* its container; that
is the image contract and does not change. What is allocated here is the
**host** port each service is published on by default, so that two LINE
services can run side by side and neither collides with something else on the
machine. Mirrors ``matlab/src/io/line_ports.m``, ``jline.io.LinePorts`` and
``cpp/include/line/io/line_ports.h``; the four tables must agree.

Why the block 29200-29229:

- It is in the IANA User range, so binding needs no root (unlike 0-1023).
- It is **unassigned** in the IANA Service Name and Transport Protocol Port
  Number Registry: 29170-29998 is the largest contiguous unassigned run below
  32768, and nothing in 29200-29229 appears in a stock ``/etc/services``.
- It is **below 32768**, the floor of the Linux ephemeral range
  (``net.ipv4.ip_local_port_range`` defaults to 32768-60999). RFC 6335 points
  unregistered services at 49152-65535, but that is exactly where Linux, macOS
  and Windows draw outbound source ports from, so a fixed listener there can
  lose its bind to an outgoing connection, intermittently and only under load.

Offsets are permanent. Reusing one for another tool would silently point an
old configuration at a different service, so an offset is retired, never
recycled. Offset 0 is kept free for an aggregating gateway; offsets 5-15 are
reserved for the wrapper packages that ship outside this tree.

LEGACY_PORT is the single host port every service was published on before this
table existed. Only the LQNS client's default URL and the symbolic probe list
still consult it, and they verify identity through ``/api/v1/info`` before
using what answers there, since several services may sit on 8080.
"""

import json
import urllib.error
import urllib.request

#: First and last host port reserved for LINE services.
PORT_BLOCK = (29200, 29229)

#: Port every service image listens on inside its container.
CONTAINER_PORT = 8080

#: Host port every service used before the allocation (the old documented
#: ``docker run -p 8080:8080``); consulted only as a verified fallback.
LEGACY_PORT = 8080


def allocate(offset: int) -> int:
    """Host port for a given offset within the LINE block.

    Args:
        offset: position in the block, 0-29.

    Returns:
        The absolute host port.

    Raises:
        ValueError: the offset falls outside the reserved block.
    """
    port = PORT_BLOCK[0] + int(offset)
    if not (PORT_BLOCK[0] <= port <= PORT_BLOCK[1]):
        raise ValueError(
            "offset %r maps to port %d, outside the LINE block %d-%d"
            % (offset, port, PORT_BLOCK[0], PORT_BLOCK[1]))
    return port


#: ``imperialqore/jmt-rest``.
JMT_PORT = allocate(1)
#: ``imperialqore/line-lqns-rest`` (lqns, lqsim and qnsolver share the image).
LQNS_PORT = allocate(2)
#: ``imperialqore/ldes-rest``.
LDES_PORT = allocate(3)
#: ``imperialqore/line-sage-rest``.
SAGE_PORT = allocate(4)


def default_url(port: int, host: str = 'localhost') -> str:
    """Base URL a service published on ``port`` is reachable at."""
    return 'http://%s:%d' % (host, int(port))


#: Default ``options.remote_url`` of SolverLQNS.
LQNS_DEFAULT_URL = default_url(LQNS_PORT)

_PROBE_TIMEOUT_S = 2


def _get_json(url: str):
    with urllib.request.urlopen(url, timeout=_PROBE_TIMEOUT_S) as resp:
        return json.loads(resp.read().decode('utf-8'))


def is_healthy(base_url: str) -> bool:
    """True when ``<base_url>/api/v1/health`` answers 2xx."""
    try:
        with urllib.request.urlopen(base_url.rstrip('/') + '/api/v1/health',
                                    timeout=_PROBE_TIMEOUT_S) as resp:
            return 200 <= resp.status < 300
    except (urllib.error.URLError, OSError, ValueError):
        return False


def is_lqns_service(base_url: str) -> bool:
    """True when ``/api/v1/info`` lists a tool named ``lqns``.

    Identity is read, not assumed from the port: a line-sage-rest started by
    hand on 8080 answers ``/health`` just as an lqns-rest does.
    """
    try:
        info = _get_json(base_url.rstrip('/') + '/api/v1/info')
    except (urllib.error.URLError, OSError, ValueError):
        return False
    tools = info.get('tools') if isinstance(info, dict) else None
    return isinstance(tools, list) and any(
        isinstance(t, dict) and t.get('name') == 'lqns' for t in tools)


def resolve_lqns_url(configured: str) -> str:
    """URL the LQNS client should POST to, given ``options.remote_url``.

    A URL other than the default is used exactly as given. The default is used
    when it answers; otherwise an lqns-rest still published on the legacy port
    8080, verified through ``/api/v1/info``, is used with a warning telling the
    user to republish it. When neither answers the default is returned, so the
    request fails naming the URL the user is expected to run the service at.
    """
    url = (configured or '').rstrip('/')
    if url != LQNS_DEFAULT_URL:
        return configured
    if is_healthy(url):
        return url
    legacy = default_url(LEGACY_PORT)
    if is_lqns_service(legacy):
        from .logging import line_warning
        line_warning('SolverLQNS',
                     'Found lqns-rest on the legacy port %d and using it. The '
                     'default is now %s; republish the service with '
                     '"docker run -d -p %d:%d <image>" or set '
                     'options.remote_url. The %d fallback will be removed.\n',
                     LEGACY_PORT, LQNS_DEFAULT_URL, LQNS_PORT, CONTAINER_PORT,
                     LEGACY_PORT)
        return legacy
    return url
