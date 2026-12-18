"""
envlines.py -- shared low-level handling of Acoustics Toolbox .env files: splitting a line into
value tokens and a '!' comment, line endings, and byte-exact file reading and writing.

Used by envformat.py, envroles.py and envcheck.py. Needs Python 3.6 or later; no other packages.
"""

import os
import re

BLANKS = ' \t'
NUMBER = re.compile(r'^[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?$')   # Fortran-style real or integer


class Line:
    """One line of an .env file.

    tokens   values before the comment, split at blanks (quoted strings kept whole)
    comment  text after the first unquoted '!', or None if there is no '!'
    ok       False for lines that must be left exactly as they are (unterminated quote,
             control characters); tokens and comment are then empty/None
    """

    def __init__(self, text):
        self.raw = text
        self.tokens, self.comment, self.ok = split_line(text)


def split_line(text):
    """Split one line (without its line ending) into (tokens, comment, ok)."""
    if any(ord(c) < 32 and c != '\t' for c in text):
        return [], None, False
    tokens, cur, i, n = [], [], 0, len(text)
    while i < n:
        c = text[i]
        if c in BLANKS:
            if cur:
                tokens.append(''.join(cur))
                cur = []
            i += 1
        elif c in '\'"':
            j = i + 1
            while True:
                if j >= n:
                    return [], None, False               # unterminated quote
                if text[j] == c:
                    if j + 1 < n and text[j + 1] == c:   # doubled quote inside a string
                        j += 2
                        continue
                    break
                j += 1
            cur.append(text[i:j + 1])
            i = j + 1
        elif c == '!':
            if cur:
                tokens.append(''.join(cur))
            return tokens, text[i + 1:], True
        else:
            cur.append(c)
            i += 1
    if cur:
        tokens.append(''.join(cur))
    return tokens, None, True


# ---------------------------------------------------------------- line endings

class Layout:
    """How a file's lines are terminated, so a rewritten file keeps the same convention."""

    def __init__(self, eol, final_newline):
        self.eol = eol                       # '\n' or '\r\n'
        self.final_newline = final_newline


def split_lines(text):
    """Return (list of lines without endings, Layout). Files whose every line ends in CRLF
    (Windows) are handled like LF files; a file with mixed endings keeps its stray '\\r'
    characters, which makes those lines 'not ok', so they are left untouched."""
    crlf = '\r\n' in text and text.count('\r\n') == text.count('\n')
    eol = '\r\n' if crlf else '\n'
    final = text.endswith(eol)
    lines = text.split(eol)
    if final:
        lines = lines[:-1]
    return lines, Layout(eol, final)


def join_lines(lines, layout):
    return layout.eol.join(lines) + (layout.eol if layout.final_newline else '')


# ---------------------------------------------------------------- files

def read(path):
    """Read a file as text, byte for byte (latin-1 maps every byte to one character)."""
    with open(path, 'rb') as f:
        return f.read().decode('latin-1')


def write(path, text):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, 'wb') as f:
        f.write(text.encode('latin-1'))


def find_envs(paths):
    """Yield .env files: each PATH that is a file, and *.env under each PATH that is a folder."""
    for p in paths:
        if os.path.isdir(p):
            for d, _, files in sorted(os.walk(p)):
                for f in sorted(files):
                    if f.endswith('.env'):
                        yield os.path.join(d, f)
        else:
            yield p
