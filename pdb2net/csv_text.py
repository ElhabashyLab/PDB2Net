"""Reversible text encoding shared by network and contact CSV exports."""

import re

# Unicode White_Space plus the byte order mark before a formula prefix.
_ESCAPE = re.compile(r"['\t\r\n]|[\t-\r \x85\xa0\u1680\u2000-\u200a\u2028\u2029\u202f\u205f\u3000\ufeff]*[=+\-@＝＋－＠]")


def csv_cell(value):
    """Reserve one leading apostrophe as an escape. Preserve numeric values."""
    if isinstance(value, str) and value and not value[0].isalnum() and _ESCAPE.match(value):
        return "'" + value
    return value
