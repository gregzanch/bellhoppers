# .env file tools

Tools for tidying Acoustics Toolbox environment (`.env`) files without changing what the
programs read from them. They need Python 3.6 or later and nothing else, and run on macOS,
Linux and Windows (LF or CRLF files).

| File | What it is |
|---|---|
| `envformat.py` | Command: tidies the layout, and with `--relabel` gives lines the comments Matlab's `cleanenv.m` writes |
| `envcheck.py` | Command: proves a formatting run is safe by running the Fortran programs on the original and the formatted copy |
| `envroles.py` | Module: reads a file the way BELLHOP, BELLHOP3D, KRAKEN(C), SCOOTER, SPARC and BOUNCE do, to know what each line is |
| `envlines.py` | Module: splitting lines into values and comments, line endings, byte-exact file I/O |

## envformat.py

```bash
python3 tools/envformat.py tests                       # list the files that would change
python3 tools/envformat.py --write tests               # tidy them in place
python3 tools/envformat.py --relabel --write tests     # ... and set cleanenv-style comments
python3 tools/envformat.py --relabel --outdir /tmp/out --root . tests   # write copies instead
```

What changes: blanks between values, column alignment of numeric blocks, the comment column,
trailing blanks. With `--relabel`: comments (labels as written by `write_env.m` and
`write_bell.m`, SSP label on the first row only; other comments keep their text with SD/RD
renamed to Sz/Rz).

What never changes: any value (numbers keep their spelling), anything in quotes, the number
and order of lines, line endings, lines with an unterminated quote or control characters.
Each file is re-checked before it is written; one that fails is reported `UNSAFE` and left
alone. There is no backup or undo: archive the files first, for example

```bash
find tests -name "*.env" -print0 | tar --null -czf env_backup.tar.gz -T -
```

## envcheck.py

```bash
python3 tools/envcheck.py tests /tmp/envcheck              # check envformat.py
python3 tools/envcheck.py tests /tmp/envcheck --relabel    # check envformat.py --relabel
```

It formats each file in memory, runs the program that reads it on the original and on the
formatted copy in scratch folders under the work folder, and compares print files, console
output, exit status and all binary outputs. `tests` is never modified. The table of results
is in `WORK/report.txt`; the exit status is 1 if any file differs.

- Programs must be built (`make`). They are looked for in `--bin DIR`, then `bin/`, then the
  `Bellhop`, `Kraken` and `Scooter` source folders, then `PATH`.
- Which program reads a file comes from the `bellhop ...`, `kraken( '...' )` calls in the
  Matlab scripts under `tests`; otherwise from whichever reader gets through the whole file.
- Runs stop after `--timeout` seconds (default 20); then the print files are compared as far as
  both got. Lines that vary between two runs of the same file (CPU times) are ignored.
- A file whose run stops with an error (a missing `.bty` that `runtests.m` would create, say)
  is compared up to that error; its remaining lines are covered by the static check only.
