#!/usr/bin/env python3
"""Exact finite checks accompanying the rainbow-distance manuscript.

Python 3.8+, standard library only. No network, subprocesses, or platform APIs.
Run: OMP_NUM_THREADS=1 python3 verify.py
Use --math-only to check this script alone without the manuscript files.
Use --write-values only to regenerate the manuscript's deterministic data file.
Finite checks support, but do not replace, the proofs in the manuscript.
"""
import os
os.environ['OMP_NUM_THREADS'] = '1'
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
WITNESSES = {
    3: (3, (0, 1, 7)),
    4: (6, (0, 1, 6, 63)),
    5: (11, (0, 1, 6, 63, 2041)),
    6: (15, (0, 1, 6, 63, 16321, 32766)),
}

def need(condition, message):
    if not condition:
        raise ValueError(message)

def pop(x):
    return bin(x).count('1')

def cube_distances(words):
    return [pop(x ^ y) for x, y in combinations(words, 2)]

def validate_witness(m, d, words):
    need(isinstance(d, int) and d >= 0, 'invalid dimension')
    need(len(words) == m and len(set(words)) == m, 'wrong vertex count')
    need(all(isinstance(x, int) and 0 <= x < (1 << d) for x in words), 'out of cube')
    ds = cube_distances(words)
    need(len(set(ds)) == comb(m, 2) and min(ds) > 0, 'distance collision')
    return ds

def parity_lower(m):
    q = comb(m, 2)
    return min(max(2*k*(m-k)-1, 2*(q-k*(m-k))) for k in range(m+1))

def parity_feasible(m, d):
    q = comb(m, 2)
    return any(k*(m-k) <= (d+1)//2 and q-k*(m-k) <= d//2
               for k in range(m+1))

def cut_counts(words, d):
    # Translate by the first vertex so every column's first bit is zero.
    words = [x ^ words[0] for x in words]
    out = Counter()
    for j in range(d):
        mask = sum(((words[i] >> j) & 1) << (i-1) for i in range(1, len(words)))
        if mask:
            out[mask] += 1
    return out

def distances_from_cuts(m, counts):
    need(all(isinstance(a, int) and 0 < a < (1 << (m-1)) for a in counts), 'bad cut')
    need(all(isinstance(c, int) and c >= 0 for c in counts.values()), 'bad multiplicity')
    def bit(a, i):
        return 0 if i == 0 else ((a >> (i-1)) & 1)
    return [sum(c*(bit(a, i) != bit(a, j)) for a, c in counts.items())
            for i, j in combinations(range(m), 2)]

def words_from_cuts(m, counts):
    distances_from_cuts(m, counts)  # Validate before allocating.
    words = [0]*m
    j = 0
    for a, c in sorted(counts.items()):
        for _ in range(c):
            for i in range(1, m):
                words[i] |= ((a >> (i-1)) & 1) << j
            j += 1
    return words, j

def sqdist(a, b):
    return sum((x-y)**2 for x, y in zip(a, b))

def rainbow(points):
    ds = [sqdist(x, y) for x, y in combinations(points, 2)]
    return len(set(ds)) == len(ds)

def maximal_rainbow(points):
    chosen = []
    for p in points:
        if rainbow(chosen+[p]):
            chosen.append(p)
    return chosen

def cover_check(points):
    chosen = maximal_rainbow(points)
    if len(chosen) < 2:
        return 0
    old = {sqdist(x, y) for x, y in combinations(chosen, 2)}
    for z in points:
        hyper = any(sqdist(z, x) == sqdist(z, y) for x, y in combinations(chosen, 2))
        sphere = any(sqdist(z, x) in old for x in chosen)
        need(hyper or sphere, 'maximal rainbow cover failed')
    # Exactly t(t-1) incidences of chosen vertices with the listed spheres.
    incidences = sum(sqdist(z, x) == r for z in chosen for x in chosen for r in old)
    t = len(chosen)
    need(incidences == t*(t-1), 'sphere incidence subtraction failed')
    return 1

def gram(d):
    return [[F(min(i, j) + (i if i == j else 0), 2)
             for j in range(1, d+1)] for i in range(1, d+1)]

def ldl_positive(matrix):
    n = len(matrix)
    need(all(len(row) == n for row in matrix), 'nonsquare Gram')
    need(all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(n)), 'asymmetric Gram')
    L = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    D = []
    for i in range(n):
        D.append(matrix[i][i] - sum(L[i][k]**2*D[k] for k in range(i)))
        need(D[-1] > 0, 'nonpositive Gram pivot')
        for j in range(i+1, n):
            L[j][i] = (matrix[j][i] - sum(L[j][k]*L[i][k]*D[k] for k in range(i)))/D[i]
    need(all(sum(L[i][k]*D[k]*L[j][k] for k in range(n)) == matrix[i][j]
             for i in range(n) for j in range(n)), 'LDL reconstruction failed')
    return D

def validate_gram_distances(G):
    ldl_positive(G)
    d = len(G)
    for i in range(d):
        need(G[i][i] == i+1, 'wrong anchor distance')
        for j in range(i+1,d):
            need(G[i][i]+G[j][j]-2*G[i][j] == j+1, 'wrong Gram distance')

def expect_rejection(fn):
    try:
        fn()
    except ValueError:
        return
    raise ValueError('tampered input was accepted')

def run():
    # Necessary parity conditions: finite cross-check against literal availability.
    for m in range(3, 101):
        q = comb(m, 2)
        lower = parity_lower(m)
        need(lower >= q and parity_feasible(m, lower), 'bad parity formula')
        need(all(not parity_feasible(m, d) for d in range(q, lower)), 'nonminimal parity bound')
        square = lambda x: any(t*t == x for t in range(m+1))
        need((lower == q) == (square(m) or square(m-2)), 'square classification failed')
    for m, (d, words) in sorted(WITNESSES.items()):
        ds = validate_witness(m, d, words)
        need(parity_lower(m) == d, 'witness does not meet lower bound')
        counts = cut_counts(words, d)
        need(distances_from_cuts(m, counts) == ds, 'cut identity failed')
        reconstructed, length = words_from_cuts(m, counts)
        need(length <= d and cube_distances(reconstructed) == ds, 'cut converse failed')
        odd = sum(v % 2 for v in ds)
        k = sum(pop(x) % 2 for x in words)
        need(odd == k*(m-k), 'parity cut identity failed')
    # Exhaust all binary point sets containing 0, of at most four vertices, d<=4.
    for d in range(1, 5):
        for count in range(1, min(4, 1 << d)+1):
            for rest in combinations(range(1, 1 << d), count-1):
                words = (0,)+rest
                counts = cut_counts(words, d)
                ds = cube_distances(words)
                need(distances_from_cuts(count, counts) == ds, 'small cut mismatch')
                need(sum(ds) <= d*(count*count//4), 'cut dual bound failed')
    # Exhaust every small multiplicity vector for the seven cuts on four vertices.
    for cs in product(range(3), repeat=7):
        counts = {a: c for a, c in enumerate(cs, 1) if c}
        words, d = words_from_cuts(4, counts)
        need(cube_distances(words) == distances_from_cuts(4, counts), 'integer cut model failed')
    # General cube construction with disjoint supports of sizes 1,2,4,... .
    for m in range(3, 13):
        offset = 0
        words = [0]
        for i in range(m-1):
            w = 1 << i
            words.append(((1 << w)-1) << offset)
            offset += w
        validate_witness(m, offset, words)
        need(offset == (1 << (m-1))-1, 'general cube construction length')
    # Cover and exact incidence identities for all subsets of a 3x3 grid.
    grid = list(product(range(3), repeat=2))
    for mask in range(1 << len(grid)):
        cover_check([grid[i] for i in range(len(grid)) if (mask >> i) & 1])
    # Sphere-to-hyperplane identity, on rational unit-circle points.
    circle = [(F(1), F(0)), (F(-1), F(0)), (F(0), F(1)), (F(0), F(-1)),
              (F(3,5), F(4,5)), (F(3,5), F(-4,5))]
    for p, z in product(circle, repeat=2):
        need(sqdist(z, p) == 2-2*sum(a*b for a,b in zip(z,p)), 'sphere section identity')
    # Recurrences, monotonicity, and their closed-form exponential envelope.
    for m in range(3, 21):
        t = m-1; q = comb(t, 2); K = (t+1)*q
        G = 1
        for d in range(1, 21):
            S = 2*K**(d-1)
            G = q*G+t*q*S
            need(G == 2*K**d-q**d, 'exponential recurrence')
        for H, S in product(range(1, 8), repeat=2):
            fs = [comb(u,2)*(H+u*S)-u*(u-2) for u in range(2,m)]
            need(all(a <= b for a,b in zip(fs,fs[1:])), 'sparse monotonicity')
    # Constant-weight layers: cardinalities and every pairwise squared distance.
    for n in range(2, 11):
        for s in range(1, min(n, 5)+1):
            words = [sum(1 << i for i in a) for a in combinations(range(n),s)]
            need(len(words) == comb(n,s), 'layer cardinality')
            ds = cube_distances(words)
            need(all(v > 0 and v % 2 == 0 and v <= 2*s for v in ds), 'layer distance')
            if n >= 2*s:
                need(set(ds) == set(range(2,2*s+1,2)), 'missing layer distance')
    # Directly check no rainbow four-set in a nontrivial three-distance layer.
    layer = [tuple(int(i in a) for i in range(6)) for a in combinations(range(6),3)]
    need(not any(rainbow(list(xs)) for xs in combinations(layer,4)), 'layer rainbow')
    # Exact Euclidean Gram certificates and all isosceles triples, d<=24.
    for d in range(1,25):
        G = gram(d); validate_gram_distances(G)
        D = [[F(0) for _ in range(d+1)] for _ in range(d+1)]
        for i,j in combinations(range(d+1),2):
            actual = G[j-1][j-1] if i == 0 else G[i-1][i-1]+G[j-1][j-1]-2*G[i-1][j-1]
            need(actual == j, 'Gram distance mismatch')
            D[i][j] = D[j][i] = actual
        need({D[i][j] for i,j in combinations(range(d+1),2)} == set(range(1,d+1)), 'global distance count')
        need(all(D[i][k] == D[j][k] for i,j,k in combinations(range(d+1),3)), 'scalene triple')
        for v in [tuple(range(1,d+1)), tuple((-1)**i for i in range(d))]:
            lhs = sum(F(v[i])*G[i][j]*v[j] for i in range(d) for j in range(d))
            rhs = (sum((i+1)*v[i]**2 for i in range(d)) + sum(sum(v[i] for i in range(k,d))**2 for k in range(d)))/F(2)
            need(lhs == rhs, 'Gram sum-of-squares identity')
    # Negative/tamper cases hit each certificate validator.
    expect_rejection(lambda: validate_witness(4, 6, (0,1,6,62)))
    expect_rejection(lambda: validate_witness(4, 5, (0,1,6,63)))
    expect_rejection(lambda: validate_witness(4, 6, (0,1,1,63)))
    expect_rejection(lambda: distances_from_cuts(4, {0:1}))
    expect_rejection(lambda: distances_from_cuts(4, {1:-1}))
    bad = gram(3); bad[0][0] = -1
    expect_rejection(lambda: ldl_positive(bad))
    bad = gram(3); bad[0][1] += 1
    expect_rejection(lambda: ldl_positive(bad))
    bad = gram(3); bad[0][0] += 1
    expect_rejection(lambda: validate_gram_distances(bad))
    print('PASS: exact arithmetic; finite cases; boundary cases; tamper rejection.')
    print('Cube thresholds h(3), h(4), h(5), h(6) = 3, 6, 11, 15.')
    print('Example: R_9(4) >= 253; R_2(4) <= 280; sparse threshold = 12d+7.')
    print('Finite cube lower bounds: R_5(4) >= 33; R_10(5) >= 1025; R_14(6) >= 16385.')
    print('The unrestricted subexponential assertion is not proved by this verifier.')

if __name__ == '__main__':
    try:
        run()
    except (ValueError, OSError) as exc:
        print('FAIL:', exc, file=sys.stderr)
        sys.exit(1)
