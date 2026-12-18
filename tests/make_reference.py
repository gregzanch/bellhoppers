#!/usr/bin/env python3
"""Regenerates tests/reference/*.ref from outputs of the Fortran BELLHOP / BELLHOP3D.

The Fortran programs (the `at/` directory of this repository) must be built WITHOUT
floating-point contraction, e.g. by adding `-ffp-contract=off` to FFLAGS and dropping
`-march=native` in at/Makefile: with fused multiply-adds the Fortran code takes different
branches at boundaries and its own results change by up to a few dB on some cases.

usage:
    tests/make_reference.py <dir with 2D outputs> <dir with 3D outputs>

where the first directory mirrors at/tests and the second at/tests/Bellhop3DTests, with
the .shd / .ray / .arr files that bellhop.exe / bellhop3d.exe wrote next to the .env files.
Only a sample of every output goes into the reference files, to keep them small.
"""
import os, struct, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NSAMPLE = 300


def read_shd(path):
    data = open(path, 'rb').read()
    lrecl = struct.unpack_from('<i', data, 0)[0]
    rb = 4 * lrecl
    nfreq, ntheta, nsx, nsy, nsz, nrz, nrr = struct.unpack_from('<7i', data, 2 * rb)
    nrows = nsx * nsy * nsz * ntheta * nrz
    p = np.zeros((nrows, nrr), dtype=np.complex64)
    for i in range(nrows):
        p[i, :] = np.frombuffer(data, '<c8', nrr, (10 + i) * rb)
    # records are ordered source x, source y, bearing, source depth, receiver depth;
    # the crate orders source x, source y, source depth, bearing, receiver depth
    p = p.reshape(nsx * nsy, ntheta, nsz, nrz, nrr).transpose(0, 2, 1, 3, 4)
    return p.reshape(-1)


def read_ray(path):
    lines = [l for l in open(path).read().split('\n') if l.strip() != '']
    i = 7
    rays = []
    while i < len(lines):
        n, nt, nb = [int(x) for x in lines[i + 1].split()[:3]]
        last = [float(x) for x in lines[i + 1 + n].split()]
        rays.append((n, nt, nb, last))
        i += 2 + n
    return rays


def read_arr(path):
    toks = open(path).read().replace("'", " ").split()
    i = 0
    dim = toks[i]; i += 2
    def vec():
        nonlocal i
        n = int(toks[i]); i += 1
        v = [float(x) for x in toks[i:i + n]]; i += n
        return v
    nsrc = 1
    if dim == '3D':
        nsrc = len(vec()) * len(vec())
    nsrc *= len(vec())
    assert nsrc == 1, 'reference arrivals are generated for single-source cases only'
    rz = vec(); rr = vec()
    theta = vec() if dim == '3D' else [0.0]
    ncol = 10 if dim == '3D' else 8
    i += 1
    out = []
    for _ in range(len(theta) * len(rz) * len(rr)):
        n = int(toks[i]); i += 1
        out.append(np.array([float(x) for x in toks[i:i + ncol * n]]).reshape(n, ncol)); i += ncol * n
    return out


def sample(n):
    stride = max(1, n // NSAMPLE)
    return range(stride // 2, n, stride)


def main():
    roots = {'2d': sys.argv[1], '3d': sys.argv[2]}
    for line in open(os.path.join(HERE, 'reference', 'cases.txt')):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        kind, case = line.split()
        base = os.path.join(roots[kind], case)
        out = open(os.path.join(HERE, 'reference', kind + '_' + case.replace('/', '_') + '.ref'), 'w')
        if os.path.exists(base + '.shd'):
            p = read_shd(base + '.shd')
            out.write('field %d %.9g\n' % (p.size, float(np.abs(p[np.isfinite(p)]).max())))
            for i in sample(p.size):
                if np.isfinite(p[i]):
                    out.write('%d %.9g %.9g\n' % (i, p[i].real, p[i].imag))
        elif os.path.exists(base + '.ray'):
            rays = read_ray(base + '.ray')
            out.write('rays %d\n' % len(rays))
            for i in sample(len(rays)):
                n, nt, nb, last = rays[i]
                out.write('%d %d %d %d %s\n' % (i, n, nt, nb, ' '.join('%.17g' % x for x in last)))
        elif os.path.exists(base + '.arr'):
            arr = read_arr(base + '.arr')
            out.write('arrivals %d\n' % len(arr))
            for i in sample(len(arr)):
                a = arr[i]
                if len(a):
                    k = int(np.argmax(a[:, 0]))
                    out.write('%d %d %.9g %.9g\n' % (i, len(a), a[k, 0], a[k, 2]))
                else:
                    out.write('%d 0 0 0\n' % i)
        else:
            raise SystemExit('no Fortran output for ' + base)
        out.close()


if __name__ == '__main__':
    main()
