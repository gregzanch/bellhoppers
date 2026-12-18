#!/usr/bin/env python3
"""
envformat.py -- tidy the layout of Acoustics Toolbox .env files without changing any value.

Layout (always):
  * runs of blanks/tabs between values become one space
  * consecutive numeric lines of the same shape (e.g. an SSP block) are aligned in columns
  * '!' comments start in a common column, with one space after the '!'
  * trailing blanks are removed and blank lines emptied

Comments (only with --relabel):
  * each line gets the comment Matlab's cleanenv.m would write ('Title', 'NSz',
    'Sz(1)  ... (m)', 'Run Type', ...; only the first SSP row is labelled), see envroles.py
  * comments on lines without such a label are kept, with SD/RD renamed to Sz/Rz

Never changed: value tokens (numbers keep their exact spelling: '100.', '1.0D3', '3*0.0', ...),
anything inside quotes, the number and order of lines, line endings (LF or CRLF), and any line
with an unterminated quote or control characters. Without --relabel, comment text is not
changed either. Every file is re-checked token by token before it is written; a file that
fails the check is reported as UNSAFE and left alone.

Why layout changes are safe: Fortran list-directed input and the Matlab readers (fscanf/sscanf,
fgetl plus a search for quotes or '/') treat any run of blanks outside quotes the same way and
do not depend on column positions. With --relabel, the first line of every Sz/Rz/... vector
keeps or lacks a '/' exactly as before, because Matlab's readvector.m looks for '/' anywhere
on that line, comment included.

Requires Python 3.6 or later; no other packages.
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # find the sibling modules
import envroles                                                   # noqa: E402
from envlines import Line, NUMBER, find_envs, join_lines, read, split_lines, write  # noqa: E402

MAX_ALIGN_VALUES = 12     # don't column-align lines with more values than this
MAX_ALIGN_WIDTH = 120     # ... or that would be wider than this
COMMENT_COLUMN_MAX = 40   # comments start at this column at most (later if a line is longer)


def is_numeric_line(line):
    return (line.ok and 2 <= len(line.tokens) <= MAX_ALIGN_VALUES
            and all(NUMBER.match(t) or t == '/' for t in line.tokens))


def shape(line):
    """Where a numeric line's '/' terminators are. Only lines of the same shape are aligned."""
    return tuple('/' if t == '/' else 'n' for t in line.tokens)


def apply_labels(lines, roles, vector_lines):
    """Set each line's comment from envroles roles; rename SD/RD in all other comments."""
    for k, line in enumerate(lines):
        if not line.ok:
            continue
        if k not in roles:
            if line.comment is not None:
                line.comment = envroles.rename(line.comment)
            continue
        new = None if roles[k] == envroles.BARE else ' ' + roles[k]
        if k in vector_lines:
            had_slash = '/' in line.raw
            has_slash = any('/' in t for t in line.tokens) or '/' in (new or '')
            if had_slash != has_slash:               # would change what readvector.m sees
                new = None if line.comment is None else envroles.rename(line.comment)
        line.comment = new


def format_text(text, relabel=None):
    """Return the formatted text. relabel: (roles, vector_lines) from envroles.roles_for()."""
    raw_lines, layout = split_lines(text)
    lines = [Line(t) for t in raw_lines]
    if relabel is not None:
        apply_labels(lines, *relabel)

    data = [' '.join(line.tokens) if line.ok else None for line in lines]

    # align columns in runs of numeric lines of the same shape
    i = 0
    while i < len(lines):
        if not is_numeric_line(lines[i]):
            i += 1
            continue
        j = i
        while j + 1 < len(lines) and is_numeric_line(lines[j + 1]) and shape(lines[j + 1]) == shape(lines[i]):
            j += 1
        if j > i:
            ncols = len(lines[i].tokens)
            widths = [max(len(lines[k].tokens[c]) for k in range(i, j + 1)) for c in range(ncols)]
            if sum(widths) + 2 * ncols <= MAX_ALIGN_WIDTH:
                for k in range(i, j + 1):
                    data[k] = '  '.join(t.rjust(w) for t, w in zip(lines[k].tokens, widths))
        i = j + 1

    # comments start just past the longest line that carries one, capped
    widths = [len(d) for d, line in zip(data, lines) if line.ok and line.comment is not None and d]
    column = min(max(widths), COMMENT_COLUMN_MAX) + 2 if widths else 0

    out = []
    for d, line in zip(data, lines):
        if not line.ok:
            out.append(line.raw)
        elif line.comment is None:
            out.append(d)
        else:
            text_ = line.comment.strip()
            bang = '! ' + text_ if text_ else '!'
            if not d:
                out.append(bang)                                  # comment-only line
            elif len(d) < column - 1:
                out.append(d.ljust(column - 1) + ' ' + bang)
            else:
                out.append(d + '  ' + bang)
    return join_lines(out, layout)


def same_content(a, b, compare_comments=True):
    """None if a and b hold the same lines and values (and comments, if compare_comments),
    else a description of the first difference."""
    la, lb = split_lines(a)[0], split_lines(b)[0]
    if len(la) != len(lb):
        return f'line count {len(la)} -> {len(lb)}'
    for k, (x, y) in enumerate(zip(la, lb), 1):
        px, py = Line(x), Line(y)
        if not px.ok:
            if x != y:
                return f'line {k}: a line that must not be touched was modified'
            continue
        if not py.ok or px.tokens != py.tokens:
            return f'line {k}: values differ'
        if compare_comments:
            cx = None if px.comment is None else px.comment.strip()
            cy = None if py.comment is None else py.comment.strip()
            if cx != cy:
                return f'line {k}: comment differs'
    return None


def tidy(text):
    """Layout only. Returns (new text, problem or None)."""
    new = format_text(text)
    problem = same_content(text, new)
    if not problem and format_text(new) != new:
        problem = 'formatting is not stable (a second pass changes it)'
    return new, problem


def relabel(path, text, scripted):
    """Layout plus cleanenv comments. Returns (new text, problem or None, note or None)."""
    program, source = envroles.program_for(path, text, scripted)
    roles, vector_lines, note = envroles.roles_for(text, program)
    new = format_text(text, (roles, vector_lines))
    problem = same_content(text, new, compare_comments=False)
    old_lines, new_lines = split_lines(text)[0], split_lines(new)[0]
    for k in sorted(vector_lines):
        if not problem and ('/' in old_lines[k]) != ('/' in new_lines[k]):
            problem = f'line {k + 1}: a vector line gained or lost a "/"'
    if not problem and format_text(new, envroles.roles_for(new, program)[:2]) != new:
        problem = 'relabelling is not stable (a second pass changes it)'
    return new, problem, (f'[{program}, chosen by {source}] {note}' if note else None)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('paths', nargs='+', metavar='PATH', help='.env files, or folders searched recursively for *.env')
    out = ap.add_mutually_exclusive_group()
    out.add_argument('--write', action='store_true', help='rewrite the files in place')
    out.add_argument('--outdir', metavar='DIR', help='write formatted copies under DIR instead, mirroring paths relative to --root')
    ap.add_argument('--root', default='.', metavar='DIR', help='with --outdir: the folder the copied paths are relative to (default: .)')
    ap.add_argument('--relabel', action='store_true', help="also give lines cleanenv.m's comments and rename SD/RD to Sz/Rz")
    ap.add_argument('--quiet', action='store_true', help='print only problems and the summary')
    a = ap.parse_args()

    scripted = {}
    if a.relabel:   # the test scripts say which program reads which file
        for p in a.paths:
            scripted.update(envroles.scripted_programs(p if os.path.isdir(p) else os.path.dirname(p) or '.'))

    nfiles = nchanged = nunsafe = 0
    for path in find_envs(a.paths):
        nfiles += 1
        old = read(path)
        if a.relabel:
            new, problem, note = relabel(path, old, scripted)
            if note and not a.quiet:
                print(f'note    {path}: {note}')
        else:
            new, problem = tidy(old)
        if problem:
            nunsafe += 1
            print(f'UNSAFE  {path}: {problem} -- not written')
            continue
        if new != old:
            nchanged += 1
            if not (a.write or a.outdir or a.quiet):
                print(f'would change  {path}')
            if a.write:
                write(path, new)
        if a.outdir:
            write(os.path.join(a.outdir, os.path.relpath(path, a.root)), new)
    print(f"{nfiles} files; {nchanged} {'changed' if a.write else 'would change'}; "
          f"{nunsafe} unsafe (left alone)" + (f'; copies in {a.outdir}' if a.outdir else ''), file=sys.stderr)
    sys.exit(1 if nunsafe else 0)


if __name__ == '__main__':
    main()
