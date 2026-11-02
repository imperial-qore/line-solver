"""
Read a vocabulary id back from a foreign LINE process.

``line-cli`` and the JAR ``LineCLI`` print a failure as ``<prefix>: [<id>] <message>`` and a
JSON error response carries ``errorId`` (see ``_kb/17-error-vocabulary.md``, "Crossing a
codebase boundary"). A subprocess client rethrows the failure under that id, so a refusal of
the C++ or Java engine reaches SolverAUTO as the refusal it is; a failure that names no id is
the external tool's own, ``LINE:external:<tool>``.
"""

import re
from typing import Any, Optional

from line_solver.api.io.errors import LineError, error_id, make_line_error, normalize_error_id

#: the regex the spec gives every client
FOREIGN_ID = re.compile(r'\[(LINE:[a-z]+:[A-Za-z][A-Za-z0-9_]*|LINE:Error)\]')


def foreign_error_id(text: Any, tool: str, payload: Optional[dict] = None) -> str:
    """The id a foreign LINE process reported, else ``LINE:external:<tool>``.

    ``payload`` is a parsed JSON response; its ``errorId`` wins over the text. An unclassified
    ``LINE:Error`` or a malformed id is the tool's failure as far as this side can tell.
    """
    ident = None
    if isinstance(payload, dict) and isinstance(payload.get('errorId'), str):
        ident = payload['errorId']
    if ident is None and text:
        m = FOREIGN_ID.search(text if isinstance(text, str) else str(text))
        if m is not None:
            ident = m.group(1)
    if ident is not None:
        ident = normalize_error_id(ident)
        if ident not in ('LINE:Error', 'LINE:internal:BadErrorId'):
            return ident
    return error_id('external', tool)


def foreign_line_error(message: str, text: Any, tool: str, payload: Optional[dict] = None) -> LineError:
    """The ``LineError`` subclass for a foreign failure, carrying :func:`foreign_error_id`."""
    return make_line_error(message, foreign_error_id(text, tool, payload))
