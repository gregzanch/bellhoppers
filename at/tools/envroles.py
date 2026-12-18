"""
envroles.py -- work out what each line of an Acoustics Toolbox .env file is, by reading it the
way the Fortran programs do, and give it the comment that Matlab's cleanenv.m (write_env.m,
write_bell.m) would write. Also decides which program reads a given file.

Used by envformat.py --relabel and envcheck.py --relabel.

The reader emulates Fortran list-directed input: each READ starts on a new line, takes values
separated by blanks or commas (r*c repeat counts, quoted strings, null values), carries on to
following lines until it has all its values, stops early at '/', and ignores the rest of its
last line. Lines are labelled in the order the program reads them:

  all programs  Title, Frequency, NMedia, Top Option, [upper halfspace]; per medium
                'N sigma bottom-depth (m)' and SSP rows (first row 'z c cs rho', the rest bare);
                'Bottom Option, sigma', [lower halfspace]
  kraken, krakenc, scooter, sparc, bounce
                cLow cHigh, RMax; then (not bounce) NSz, Sz, NRz, Rz. kraken and krakenc
                repeat the whole block for every further profile in the file.
  bellhop, bellhop3d
                [NSx Sx NSy Sy], NSz Sz NRz Rz NRr Rr [NRtheta Rtheta], Run Type, Nbeams,
                declination angles, [Nbeta, azimuthal angles], beam box, [Cerveny beam lines]

Lines with no cleanenv label (Francois-Garrison and bio-layer lines, broadband frequency
vectors, SPARC pulse/time lines, lines a program never reads) keep their comment, with SD/RD
renamed to Sz/Rz. If the file does not look the way the program expects (an option line
without quotes, a non-integer count, ...), no line in it is labelled.
"""

import os
import re

from envlines import Line, NUMBER, split_lines

# ---------------------------------------------------------------- cleanenv labels

LABELS = dict(
    title='Title', freq='Frequency (Hz)', nmedia='NMedia', topopt='Top Option',
    top_halfspace='upper halfspace', medium='N sigma bottom-depth (m)', ssp='z c cs rho',
    botopt='Bottom Option, sigma', bottom_halfspace='lower halfspace',
    clim='cLow cHigh (m/s)', rmax='RMax (km)',
    runtype='Run Type', nbeams='Nbeams', nbeams_single='Nbeams Ibeam',
    alpha='declination angles (degrees)', nbeta='Nbeta', beta='azimuthal angles (degrees)',
    box2d='deltas (m) Box.z (m) Box.r (km)', box3d='deltas (m) Box.x (km) Box.y (km) Box.z (m)',
    cerveny="'Min/Fill/Cer, Sin/Doub/Zero' Epsmult RLoop (km)", nimage='Nimage Ibwin',
)
VECTORS = dict(Sx=('NSx', 'km'), Sy=('NSy', 'km'), Sz=('NSz', 'm'), Rz=('NRz', 'm'),
               Rr=('NRr', 'km'), Rtheta=('NRtheta', 'degrees'))   # name: (count label, unit)
BARE = ''                      # label meaning "this line gets no comment"

# Fortran ends an SSP block at the row whose depth is within 100*EPSILON(1.0) of the bottom
SSP_DEPTH_TOLERANCE = 100 * 1.1920929e-07

PROGRAMS = ('bellhop', 'bellhop3d', 'kraken', 'krakenc', 'scooter', 'sparc', 'bounce')

RENAMES = [(re.compile(r'\bNSD\b', re.I), 'NSz'), (re.compile(r'\bNRD\b', re.I), 'NRz'),
           (re.compile(r'\bSD\b', re.I), 'Sz'), (re.compile(r'\bRD\b', re.I), 'Rz')]


def rename(comment):
    """Old source/receiver depth names in a comment -> the current ones (SD -> Sz, RD -> Rz)."""
    for pattern, new in RENAMES:
        comment = pattern.sub(new, comment)
    return comment


# ---------------------------------------------------------------- list-directed reader

class Stop(Exception):
    """The file does not read the way the program expects."""


def values_on(line):
    """Values on one line as Fortran list-directed input sees them: a list of strings
    ('' is a null value), ending with '/' if the line has one."""
    if not line.ok:
        raise Stop('unparseable line')
    if not line.tokens and line.comment is not None:
        raise Stop('comment-only line inside the data')
    s = ' '.join(line.tokens)
    out, i, n, after_value = [], 0, len(s), False
    while i < n:
        c = s[i]
        if c == ' ':
            i += 1
        elif c == ',':
            if not after_value:
                out.append('')                       # two separators in a row: null value
            after_value = False
            i += 1
        elif c == '/':
            out.append('/')
            return out
        else:
            if c in '\'"':                           # quoted string ('' inside is a quote)
                j = i + 1
                while j < n and not (s[j] == c and (j + 1 >= n or s[j + 1] != c)):
                    j += 2 if s[j] == c else 1
                value, i = s[i:j + 1], j + 1
            else:
                j = i
                while j < n and s[j] not in ' ,/':
                    j += 1
                value, i = s[i:j], j
            repeat = re.match(r'^(\d+)\*(.*)$', value)  # r*c: r copies of c
            out.extend([repeat.group(2)] * int(repeat.group(1)) if repeat else [value])
            after_value = True
    return out


class Reader:
    """Steps through the lines the way successive Fortran READ statements do."""

    def __init__(self, lines):
        self.lines = lines
        self.next_line = 0

    def more_data(self):
        return any(ln.ok and ln.tokens for ln in self.lines[self.next_line:])

    def read(self, count):
        """One READ of `count` values (None: until '/'). Returns (first line read, values)."""
        if count == 0:                               # an empty READ still moves on one line
            self.next_line += 1
            return self.next_line - 1, []
        values, first = [], None
        while count is None or len(values) < count:
            if self.next_line >= len(self.lines):
                if values:                           # gfortran keeps what it has at end of file
                    return first, values
                raise Stop('end of file')
            k = self.next_line
            self.next_line += 1
            on_line = values_on(self.lines[k])
            if not on_line:
                continue                             # blank line: keep reading
            if first is None:
                first = k
            for v in on_line:
                if v == '/':
                    return first, values
                if count is not None and len(values) >= count:
                    break                            # rest of the line is ignored
                values.append(v)
        return first, values


def unquote(v):
    if len(v) < 2 or v[0] not in '\'"' or v[-1] != v[0]:
        raise Stop(f'expected a quoted option, found {v!r}')
    return v[1:-1]


def as_int(values):
    v = values[0] if values else None
    if not re.match(r'^[+-]?\d+$', v or ''):
        raise Stop(f'expected an integer, found {v!r}')
    return int(v)


def as_float(v):
    try:
        return float(v.replace('d', 'e').replace('D', 'E'))
    except ValueError:
        raise Stop(f'expected a number, found {v!r}')


# ---------------------------------------------------------------- labelling

def roles_for(text, program):
    """Label the lines of an .env file as `program` would read it.

    Returns (roles, vector_lines, note):
      roles         {line index: label, or BARE for no comment}
      vector_lines  first line of each Sx/Sy/Sz/Rz/Rr/Rtheta vector (Matlab's readvector.m
                    checks these lines for '/', so envformat keeps that unchanged)
      note          None if the whole file was labelled, else why labelling stopped
    """
    lines = [Line(t) for t in split_lines(text)[0]]
    reader = Reader(lines)
    roles, vector_lines = {}, set()

    def read(count, label=None):
        first, values = reader.read(count)
        if label is not None and first not in roles:
            roles[first] = label
        return values

    def vector(name):
        count_label, unit = VECTORS[name]
        n = as_int(read(1, count_label))
        first, _ = reader.read(n)
        roles.setdefault(first, f'{name}(1)  ... ({unit})')
        vector_lines.add(first)

    def frequencies(topopt):                         # broadband runs only; no cleanenv label
        if topopt[5] == 'B':
            read(as_int(read(1)))

    def environment(bellhop):
        """Title through the bottom halfspace (misc/ReadEnvironmentMod.f90 and
        Bellhop/ReadEnvironmentBell.f90). Returns the top option string."""
        read(1, LABELS['title'])
        read(1, LABELS['freq'])
        nmedia = as_int(read(1, LABELS['nmedia']))
        topopt = unquote(read(1, LABELS['topopt'])[0]).ljust(7)
        if topopt[3] == 'F':
            read(4)                                  # T, S, pH, z_bar
        elif topopt[3] == 'B':
            for _ in range(as_int(read(1))):         # bio layers
                read(5)
        if topopt[1] == 'A':
            read(6, LABELS['top_halfspace'])
        elif topopt[1] == 'G' and bellhop:
            read(2)                                  # grain size
        for _ in range(nmedia):
            medium = read(5 if topopt[2] == 'm' else 3, LABELS['medium'])
            if len(medium) < 3:
                raise Stop('medium line has fewer than 3 values')
            bottom = as_float(medium[2])
            if topopt[0] == 'A':
                continue                             # analytic SSP: no rows to read
            label = LABELS['ssp']
            for _ in range(100000):
                row = read(6, label)
                label = BARE
                if abs(as_float(row[0]) - bottom) < SSP_DEPTH_TOLERANCE:
                    break
        botopt = unquote(read(4 if topopt[2] == 'm' else 2, LABELS['botopt'])[0]).ljust(2)
        if botopt[0] == 'A':
            read(6, LABELS['bottom_halfspace'])
        elif botopt[0] == 'G' and bellhop:
            read(2)
        return topopt

    def bellhop_file(three_d):
        topopt = environment(bellhop=True)
        for name in (['Sx', 'Sy'] if three_d else []) + ['Sz', 'Rz', 'Rr'] + (['Rtheta'] if three_d else []):
            vector(name)
        frequencies(topopt)
        runtype = unquote(read(1, LABELS['runtype'])[0]).ljust(7)
        single = topopt[5] == 'I'                    # trace a single beam: count line has 2 values
        nalpha = as_int(read(2 if single else 1, LABELS['nbeams_single' if single else 'nbeams']))
        read(max(3, nalpha) if nalpha else None, LABELS['alpha'])   # Fortran reads MAX(3, N)
        if three_d:
            nbeta = as_int(read(2 if single else 1, LABELS['nbeta']))
            read(max(3, nbeta) if nbeta else None, LABELS['beta'])
        read(4 if three_d else 3, LABELS['box3d' if three_d else 'box2d'])
        if runtype[1] in 'RC':                       # Cerveny beams have two more lines
            if runtype[0] != 'R':
                read(3, LABELS['cerveny'])
                read(3, LABELS['nimage'])
            else:                                    # ray trace: the lines are present but not read
                rest = [k for k in range(reader.next_line, len(lines)) if lines[k].ok and lines[k].tokens]
                if len(rest) >= 2 and lines[rest[0]].tokens[0][:1] in '\'"':
                    roles.setdefault(rest[0], LABELS['cerveny'])
                    roles.setdefault(rest[1], LABELS['nimage'])

    if program in ('bellhop', 'bellhop3d'):
        try:
            bellhop_file(three_d=(program == 'bellhop3d'))
        except Stop as e:
            return {}, set(), f'not labelled (line {reader.next_line}: {e})'
        return roles, vector_lines, None

    if program in ('kraken', 'krakenc', 'scooter', 'sparc', 'bounce'):
        complete = None                              # labels of the profiles read completely
        try:
            while True:
                topopt = environment(bellhop=False)
                read(2, LABELS['clim'])
                read(1, LABELS['rmax'])
                if program == 'bounce':
                    break
                vector('Sz')
                vector('Rz')
                if program == 'sparc':
                    return roles, vector_lines, 'SPARC time-domain lines after Rz are not labelled'
                frequencies(topopt)
                complete = (dict(roles), set(vector_lines))
                if program not in ('kraken', 'krakenc') or not reader.more_data():
                    break                            # kraken(c): one block per profile
        except Stop as e:
            if complete is None:
                return {}, set(), f'not labelled (line {reader.next_line}: {e})'
            return complete[0], complete[1], f'lines after the last complete profile not labelled ({e})'
        return roles, vector_lines, None

    return {}, set(), f'no labelling rules for {program}'


# ---------------------------------------------------------------- which program reads a file

SCRIPT_CALL = re.compile(r"^[ \t]*(bellhop3d|bellhop|krakenc|kraken|scooter|sparc|bounce|krakel)"
                         r"(?:[ \t]*\([ \t]*'([^']+)'|[ \t]+([A-Za-z0-9_./-]+))", re.M)


def scripted_programs(folder):
    """{absolute .env path: program} from calls such as `bellhop3d foo` or `kraken( 'foo' )`
    in the Matlab scripts (*.m) under `folder`. The first call found for a file wins."""
    found = {}
    for d, _, files in os.walk(folder):
        for f in files:
            if not f.endswith('.m'):
                continue
            try:
                with open(os.path.join(d, f), encoding='latin-1') as fh:
                    text = fh.read()
            except OSError:
                continue
            for program, quoted, bare in SCRIPT_CALL.findall(text):
                name = quoted or bare
                if name.endswith('.env'):
                    name = name[:-4]
                found.setdefault(os.path.normpath(os.path.abspath(os.path.join(d, name + '.env'))), program)
    return found


def guess_program(path, text):
    """Rough guess from the layout: Bellhop if a run-type line is followed by a beam fan
    (Bellhop3D if a bearing fan follows that); else Scooter for names ending in 'S', else Kraken."""
    lines = [Line(t) for t in split_lines(text)[0]] + [Line('')] * 8

    def counts(ln):
        return (ln.ok and ln.tokens and all(re.match(r'^\d+$', t) for t in ln.tokens[:2])
                and len([t for t in ln.tokens if t != '/']) <= 2)

    def numbers(ln):
        return ln.ok and ln.tokens and NUMBER.match(ln.tokens[0])

    for i in range(1, len(lines) - 8):
        ln = lines[i]
        if not (ln.ok and ln.tokens and re.match(r"^'[RCISAaE][^']{0,6}'$", ln.tokens[0])):
            continue
        if '/' not in lines[i - 1].tokens or not counts(lines[i + 1]) or not numbers(lines[i + 2]):
            continue
        return 'bellhop3d' if counts(lines[i + 3]) and '/' in lines[i + 4].tokens else 'bellhop'
    return 'scooter' if os.path.basename(path)[:-4].endswith('S') else 'kraken'


def program_for(path, text, scripted):
    """(program, how it was chosen): 'script' if a test script runs the file; else 'parse' for
    the reader (bellhop, bellhop3d, kraken) that gets through the whole file; else 'guess'."""
    program = scripted.get(os.path.normpath(os.path.abspath(path)))
    if program:
        return program, 'script'
    guess = guess_program(path, text)
    for candidate in [guess] + [c for c in ('bellhop3d', 'bellhop', 'kraken') if c != guess]:
        if roles_for(text, candidate)[2] is None:
            if candidate == 'kraken' and guess == 'scooter':
                candidate = 'scooter'                # same layout; keep the name-based choice
            return candidate, 'parse'
    return guess, 'guess'
