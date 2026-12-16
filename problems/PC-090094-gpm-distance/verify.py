#!/usr/bin/env python3
"""Exact input, matrix and witness checks and two optional lower-bound replays."""
import argparse
import hashlib
import os
import pathlib
import subprocess
import tempfile

BASE = pathlib.Path(__file__).resolve().parent
FILE_HASH = 'cc857f511e99fe89fbb0206f697ca04bdabdf85d2873284692ec276eaeac50fc'
MATRIX_HASH = '1cf6fdfb9d8900e525709dab19ee8abf5a853a5d883e63b4375868410c5442eb'
# Row labels in each check group at physical column 49*j, reduced modulo 49.
SHIFT = {
    'Hx': [[17,45,19,4,22,36,25,15,27,2,5,18,21,0,39,27],
           [10,24,10,27,48,46,39,19,11,15,40,16,16,15,19,33],
           [27,30,30,40,0,47,5,23,33,4,2,16,37,25,2,32],
           [37,10,28,6,19,19,48,32,4,44,40,46,30,13,38,31]],
    'Hz': [[16,25,6,25,15,14,6,26,0,38,47,17,32,21,17,1],
           [3,22,40,33,20,43,19,4,9,45,12,9,1,21,16,13],
           [25,17,33,48,22,14,37,6,41,2,38,39,40,8,34,5],
           [2,14,22,31,22,11,23,4,25,26,32,0,13,0,42,45]]
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def group(a, b):
    return ((a // 7 + b // 7) % 7) * 7 + (a % 7 + b % 7) % 7


def matrix(key, tmp):
    rows = [0]*196
    incidence = []
    for c in range(784):
        j, g = divmod(c, 49)
        ids = [49*i + group(arr[j], g) for i, arr in enumerate(SHIFT[key])]
        incidence.append(' '.join(map(str, ids)))
        for i in ids:
            rows[i] |= 1 << c
    (tmp / key).write_text('\n'.join(incidence)+'\n')
    require(all(x.bit_count() == 16 for x in rows), 'row degrees')
    for i in range(0, 196, 49):
        require(sum(rows[i:i+49]) == (1 << 784)-1, 'one incidence per group')
    return rows


def dense(rows):
    return bytes((x >> i) & 1 for x in rows for i in range(784))


def rank(rows):
    piv = {}
    for x in rows:
        while x:
            k = x.bit_length()-1
            if k not in piv:
                piv[k] = x
                break
            x ^= piv[k]
    return len(piv)


def logical(idx, h, s):
    require(len(idx) == len(set(idx)) == 16, 'size or duplicate')
    require(all(0 <= c < 784 for c in idx), 'index')
    x = sum(1 << c for c in idx)
    require(not any((r & x).bit_count() % 2 for r in h), 'nonzero syndrome')
    require(rank(s+[x]) == 194, 'trivial coset')


def check(tmp, source):
    x, z = [matrix(k, tmp) for k in ('Hx', 'Hz')]
    raw = dense(x) + dense(z)
    require(hashlib.sha256(raw).hexdigest() == MATRIX_HASH, 'dense matrix digest')
    if source:
        require(hashlib.sha256(source.read_bytes()).hexdigest() == FILE_HASH, 'archive digest')
        import numpy as np
        with np.load(source, allow_pickle=False) as data:
            for key, rows in [('Hx', x), ('Hz', z)]:
                a = data[key]
                require(a.shape == (196, 784) and a.dtype == np.uint8, 'archive layout')
                require(a.tobytes(order='C') == dense(rows), 'full archive comparison')
        print('Archive SHA-256 and both full uint8 arrays match.')
    print('Dense Hx || Hz SHA-256', MATRIX_HASH)
    require(rank(x) == rank(z) == 193, 'ranks')
    require(all((a & b).bit_count() % 2 == 0 for a in x for b in z), 'CSS')
    print('CSS cross-products 38416 OK, ranks 193 193, k = 398')
    for sec, h, s in [('X', z, x), ('Z', x, z)]:
        v = list(map(int, (BASE/('witness_'+sec+'.txt')).read_text().split()))
        logical(v, h, s)
        stab = [c for c in range(784) if s[0] >> c & 1]
        other = next(j for j in range(784) if j not in v)
        for bad in (v[:-1], v[:-1]+v[:1], v[:-1]+[784], v[:-1]+[other], stab):
            try:
                logical(bad, h, s)
            except ValueError:
                continue
            raise ValueError('negative control accepted')
        print(sec, 'weight 16, syndrome 0, rank 193 -> 194, five negative controls rejected')


def run(tmp, program, scalar):
    exe = tmp/program
    flags = ['-std=c++20', '-O3', '-march=native']
    if program == 'bound':
        flags += ['-fopenmp']
        if scalar:
            flags += ['-DBOUND_SCALAR']
    subprocess.run([os.getenv('CXX','g++'), *flags, BASE/(program+'.cpp'), '-o', exe], check=True)
    for key, sec in [('Hx','Z'), ('Hz','X')]:
        if program == 'bound':
            control = subprocess.check_output([exe, '--control', tmp/key, BASE/('witness_'+sec+'.txt')])
            print(key, control.decode().strip())
        output = subprocess.check_output([exe, tmp/key], env={**os.environ, 'OMP_NUM_THREADS':os.getenv('OMP_NUM_THREADS','2')})
        require(output == (BASE/(program+'_'+key+'.txt')).read_bytes(), 'transcript mismatch')
        print(program, key, output.decode().splitlines()[-1])


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--source', type=pathlib.Path, help='optional original candidate.npz, requires NumPy')
    ap.add_argument('--scalar', action='store_true', help='force scalar parity lookup')
    ap.add_argument('--mode', choices=['quick', 'bound', 'cycles', 'both'], default='bound')
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        check(tmp, args.source)
        if args.mode == 'quick':
            print('PASS input and upper bounds only')
        else:
            for prog in (['bound','cycles'] if args.mode == 'both' else [args.mode]):
                run(tmp, prog, args.scalar)
            print('PASS d_X = d_Z = d = 16')
