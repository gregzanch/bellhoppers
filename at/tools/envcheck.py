#!/usr/bin/env python3
"""
envcheck.py -- check that envformat.py leaves Acoustics Toolbox .env files meaning the same thing.

For every .env file under TESTS (nothing under TESTS is modified):

 1. static   The formatted text has the same lines and the same values on each line as the
             original (and the same comments, unless --relabel).
 2. dynamic  The program that reads the file is run on the original and on the formatted
             copy, in two scratch folders under WORK holding identical copies of the companion
             files (.bty, .ssp, .brc, ...). Print files (ignoring CPU-time lines), console
             output, exit status and every binary output (.shd, .ray, .arr, .mod, .grn, ...)
             must be identical.
             Runs are stopped after --timeout seconds; then only the print-file lines both runs
             wrote are compared. Output is made unbuffered (gfortran and Intel Fortran) so those
             lines are everything echoed up to the cut-off. When a comparison differs, the
             original is run once more, and differences it shows between two runs of itself
             (timing, say) are not counted.

The program for each file comes from the bellhop/kraken/... calls in the Matlab scripts under
TESTS; for files no script runs, from whichever reader gets through the whole file (see
envroles.program_for). Executables are looked for in --bin, then AT/bin, then the source
folders AT/Bellhop, AT/Kraken, AT/Scooter (AT = the folder above this script), then PATH.

Results: a table in WORK/report.txt and a summary on screen. Exit status 1 if any file differs.

Requires Python 3.6 or later; no other packages.
"""

import argparse
import concurrent.futures as cf
import filecmp
import os
import re
import shutil
import subprocess
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # find the sibling modules
import envformat                                                  # noqa: E402
import envroles                                                   # noqa: E402
from envlines import find_envs, read, write                       # noqa: E402

AT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOURCE_DIR = dict(bellhop='Bellhop', bellhop3d='Bellhop', kraken='Kraken', krakenc='Kraken',
                  bounce='Kraken', scooter='Scooter', sparc='Scooter')

# files in a test folder that are outputs of earlier runs: not copied into the scratch folders
OUTPUT_EXT = {'.prt', '.shd', '.mat', '.ray', '.arr', '.mod', '.moA', '.grn', '.rts',
              '.png', '.jpg', '.jpeg', '.eps', '.pdf', '.fig', '.gif', '.mp4', '.avi', '.env'}
COMPANION_MAX_BYTES = 50 * 2**20

# print-file / console lines that differ from run to run of the same input
RUN_TO_RUN_NOISE = re.compile(
    r'CPU|[Tt]ime\s*[=:]|seconds|elapsed'          # timings
    r'|^#\d+\s+0x[0-9a-f]+'                        # backtrace addresses after a crash
    r'|^\s*\d+\s+[-+0-9.E]+\s*s\s*$', re.I)        # KRAKEN's per-mesh CPU-time rows

UNBUFFERED = dict(GFORTRAN_UNBUFFERED_ALL='y', FORT_BUFFERED='false', OMP_NUM_THREADS='1')


def find_executables(bin_dir):
    """{program: path} for every program found (see the module docstring for the search order)."""
    found = {}
    for program, src in SOURCE_DIR.items():
        candidates = [os.path.join(d, program + ext)
                      for d in ([bin_dir] if bin_dir else []) + [os.path.join(AT, 'bin'), os.path.join(AT, src)]
                      for ext in ('.exe', '')]
        candidates += [shutil.which(program + '.exe'), shutil.which(program)]
        for c in candidates:
            if c and os.path.isfile(c) and os.access(c, os.X_OK):
                found[program] = c
                break
    return found


# ---------------------------------------------------------------- running

STAGE_LOCK = threading.Lock()   # jobs in the same folder must not copy companion files at once


def stage(src_dir, dst_dir, env_name, env_text):
    """Copy src_dir's companion files into dst_dir (once), then write the .env file there."""
    with STAGE_LOCK:
        os.makedirs(dst_dir, exist_ok=True)
        for f in os.listdir(src_dir):
            s, d = os.path.join(src_dir, f), os.path.join(dst_dir, f)
            if (os.path.isfile(s) and not os.path.exists(d) and os.path.splitext(f)[1] not in OUTPUT_EXT
                    and os.path.getsize(s) <= COMPANION_MAX_BYTES):
                shutil.copy2(s, d)
    write(os.path.join(dst_dir, env_name), env_text)


def run(exe, cwd, root, timeout):
    """Run one program on root.env in cwd. Returns a dict describing what happened."""
    before = set(os.listdir(cwd))
    t0 = time.time()
    p = subprocess.Popen([exe, root], cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env=dict(os.environ, **UNBUFFERED))
    try:
        out, _ = p.communicate(timeout=timeout)
        timed_out = False
    except subprocess.TimeoutExpired:
        p.kill()
        out, _ = p.communicate()
        timed_out = True
    prt_path = os.path.join(cwd, root + '.prt')
    prt = read(prt_path).splitlines() if os.path.exists(prt_path) else []
    outputs = sorted(f for f in os.listdir(cwd)
                     if f.startswith(root + '.') and f not in (root + '.env', root + '.prt')
                     and (f not in before or os.path.getmtime(os.path.join(cwd, f)) >= t0 - 1))
    console = out.decode('latin-1')
    error = None
    m = re.search(r'Fortran runtime error: .*|STOP .*', console)
    if m:
        error = m.group(0).strip()
    for k, line in enumerate(prt):
        if 'FATAL ERROR' in line:
            error = ' / '.join(x.strip() for x in prt[k + 1:k + 3] if x.strip())
            break
    return dict(rc=p.returncode, timed_out=timed_out, console=console.splitlines(), prt=prt,
                outputs=outputs, error=error, secs=time.time() - t0)


def differing_lines(a, b, partial):
    """(set of line numbers that differ, number of lines compared), ignoring run-to-run noise.
    partial: only compare the lines both have, minus a possibly half-written last line."""
    a = [x.rstrip() for x in a if not RUN_TO_RUN_NOISE.search(x)]
    b = [x.rstrip() for x in b if not RUN_TO_RUN_NOISE.search(x)]
    if partial:
        n = max(min(len(a), len(b)) - 1, 0)
        a, b = a[:n], b[:n]
    bad = {k for k, (x, y) in enumerate(zip(a, b)) if x != y}
    bad |= set(range(min(len(a), len(b)), max(len(a), len(b))))
    return bad, min(len(a), len(b))


def compare(r1, r2, cwd1, cwd2):
    """Compare two runs. Returns (list of problems, differing print-file lines, lines compared)."""
    partial = r1['timed_out'] or r2['timed_out']
    bad_prt, compared = differing_lines(r1['prt'], r2['prt'], partial)
    bad_console, _ = differing_lines(r1['console'], r2['console'], partial)
    problems = []
    if bad_prt:
        problems.append(f'print file differs ({len(bad_prt)} lines)')
    if bad_console:
        problems.append('console output differs')
    if not partial:
        if r1['rc'] != r2['rc']:
            problems.append(f"exit status {r1['rc']} vs {r2['rc']}")
        if r1['outputs'] != r2['outputs']:
            problems.append(f"output files {r1['outputs']} vs {r2['outputs']}")
        else:
            problems += [f'{f} differs' for f in r1['outputs']
                         if not filecmp.cmp(os.path.join(cwd1, f), os.path.join(cwd2, f), shallow=False)]
    return problems, bad_prt, compared


def remove_outputs(cwd, r):
    for f in r['outputs']:
        try:
            os.remove(os.path.join(cwd, f))
        except OSError:
            pass


def check_one(job):
    """Static and dynamic check of one file. Returns a result dict for the report."""
    tests, work, rel, program, exe, timeout, scripted = (job[k] for k in
        ('tests', 'work', 'rel', 'program', 'exe', 'timeout', 'scripted'))
    src = os.path.join(tests, rel)
    folder, name = os.path.split(rel)
    root = name[:-4]
    old = read(src)
    if scripted is not None:
        new, problem, _ = envformat.relabel(src, old, scripted)
    else:
        new, problem = envformat.tidy(old)
    res = dict(static=problem or 'ok')
    if problem:
        res['verdict'] = 'STATIC-DIFF'
        return res
    if not exe:
        res['verdict'] = f'NOT RUN (no {program} executable found)'
        return res

    src_dir = os.path.join(tests, folder)
    cwd_orig, cwd_new = os.path.join(work, 'orig', folder), os.path.join(work, 'new', folder)
    stage(src_dir, cwd_orig, name, old)
    stage(src_dir, cwd_new, name, new)
    r_orig = run(exe, cwd_orig, root, timeout)
    r_new = run(exe, cwd_new, root, timeout)
    problems, bad, compared = compare(r_orig, r_new, cwd_orig, cwd_new)
    if problems:   # run the original again: what differs between two runs of it is noise
        cwd_again = os.path.join(work, 'orig-again', folder)
        stage(src_dir, cwd_again, name, old)
        r_again = run(exe, cwd_again, root, timeout)
        _, noise, _ = compare(r_orig, r_again, cwd_orig, cwd_again)
        if bad and bad <= noise and all(p.startswith('print file') for p in problems):
            problems = []
            res['note'] = f'{len(bad)} print-file lines also vary between runs of the original'
        remove_outputs(cwd_again, r_again)
    remove_outputs(cwd_orig, r_orig)
    remove_outputs(cwd_new, r_new)

    res.update(lines=compared, secs=max(r_orig['secs'], r_new['secs']), error=r_orig['error'])
    if problems:
        res['verdict'] = 'DIFF: ' + '; '.join(problems)
    elif r_orig['timed_out'] or r_new['timed_out']:
        res['verdict'] = 'SAME (stopped at the timeout; print files match up to there)'
    elif r_orig['error']:
        res['verdict'] = 'SAME (both stop with the same error)'
    else:
        res['verdict'] = 'SAME (ran to completion; all outputs identical)'
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('tests', metavar='TESTS', help='folder of .env files (searched recursively)')
    ap.add_argument('work', metavar='WORK', help='scratch folder for the runs and the report (not inside TESTS)')
    ap.add_argument('--relabel', action='store_true', help='check envformat.py --relabel output (comments may differ)')
    ap.add_argument('--bin', metavar='DIR', help='folder holding bellhop.exe, kraken.exe, ... (searched first)')
    ap.add_argument('--jobs', type=int, default=max(1, (os.cpu_count() or 2) - 2), help='parallel runs (default: CPUs - 2)')
    ap.add_argument('--timeout', type=float, default=20, help='seconds before a run is stopped (default: 20)')
    ap.add_argument('--only', default='', metavar='TEXT', help='check only files whose path contains TEXT')
    a = ap.parse_args()
    tests, work = os.path.abspath(a.tests), os.path.abspath(a.work)
    if os.path.commonpath([tests, work]) == tests:
        sys.exit('WORK must not be inside TESTS')
    os.makedirs(work, exist_ok=True)

    exes = find_executables(a.bin)
    missing = sorted(set(SOURCE_DIR) - set(exes))
    print('programs: ' + ', '.join(f'{p}={exes[p]}' for p in sorted(exes)))
    if missing:
        print('NOT FOUND (files they read are only checked statically): ' + ', '.join(missing))

    scripted = envroles.scripted_programs(tests)
    jobs = []
    for path in find_envs([tests]):
        rel = os.path.relpath(path, tests)
        if a.only and a.only not in rel:
            continue
        program, source = envroles.program_for(path, read(path), scripted)
        jobs.append(dict(tests=tests, work=work, rel=rel, program=program, source=source,
                         exe=exes.get(program), timeout=a.timeout,
                         scripted=scripted if a.relabel else None))

    results = []
    with cf.ThreadPoolExecutor(a.jobs) as pool:
        futures = {pool.submit(check_one, j): j for j in jobs}
        for k, f in enumerate(cf.as_completed(futures), 1):
            j = futures[f]
            try:
                r = f.result()
            except Exception as e:                   # report it; never stop the whole run
                r = dict(verdict=f'CHECKER ERROR: {e!r}', static='?')
            r.update(rel=j['rel'], program=j['program'], source=j['source'])
            results.append(r)
            print(f"[{k}/{len(jobs)}] {r['verdict'][:62]:62} {r['program']:9} {r['rel']}", flush=True)

    results.sort(key=lambda r: r['rel'])
    report = os.path.join(work, 'report.txt')
    columns = ['verdict', 'program', 'source', 'static', 'lines', 'secs', 'error', 'rel', 'note']
    with open(report, 'w', encoding='utf-8') as f:
        f.write('verdict\tprogram\tprogram_chosen_by\tstatic_check\tprint_lines_compared\tseconds'
                '\tfirst_error\tfile\tnote\n')
        for r in results:
            r['secs'] = f"{r.get('secs', 0):.1f}"
            f.write('\t'.join(str(r.get(c) or '') for c in columns) + '\n')

    summary = {}
    for r in results:
        key = r['verdict'].split(':')[0] if r['verdict'].startswith(('DIFF', 'CHECKER')) else r['verdict']
        summary[key] = summary.get(key, 0) + 1
    print('\nSummary:')
    for k, v in sorted(summary.items(), key=lambda kv: -kv[1]):
        print(f'{v:5}  {k}')
    print(f'\nreport: {report}')
    sys.exit(1 if any(r['verdict'].startswith(('DIFF', 'STATIC', 'CHECKER')) for r in results) else 0)


if __name__ == '__main__':
    main()
