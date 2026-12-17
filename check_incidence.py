#!/usr/bin/env python3
"""Check the prime-incidence table and witnesses using two representations.

Uses only Python's standard library. Does not import either search program.
One path starts with the archived 37 output parts, the other with survivors.csv.
Enumerating all retained rows is not a substitute for replaying the searches.
"""
from collections import Counter
from csv import DictReader
from itertools import combinations
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = (37, 41, 43)
LAST = (780, 1092, 1530, 2090, 2772, 3828, 6510, 11970)
ONLY37 = (258, 1380, 1820, 2310, 2652, 4830, 6000, 6138)
UPPER = (2250, 2442, 4550, 11220, 18354, 21840, 23310, 32340)
EXPECTED = {(): 0, (37,): 4, (41,): 0, (43,): 1, (37, 41): 52,
            (37, 43): 90, (41, 43): 32, (37, 41, 43): 902}


def require(test, error):
    if not test:
        raise ValueError(error)


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def sums(axes):
    return {sum(t) for r in range(len(axes) + 1) for t in combinations(axes, r)}


def residues(axes, p):
    # Position j is 1 precisely when j is a represented residue.
    state = 1
    mask = (1 << p) - 1
    for x in axes:
        r = x % p
        state = state | (((state << r) | (state >> (p - r))) & mask)
    return state


def from_parts():
    out = {}
    for j in range(37):
        for row in (HERE / 'logs' / 'v32' / f's{j:02}.axes').read_text().splitlines():
            a = tuple(map(int, row.split()))
            require(len(a) == 8 and tuple(sorted(set(a))) == a, a)
            require(a[0] > 0 and sum(a) <= 32000 and a not in out, a)
            out[a] = tuple(p for p in TESTS if residues(a, p) == (1 << p) - 1)
    return out


def from_table():
    out = {}
    primes = [p for p in range(2, 44) if prime(p)]
    with (HERE / 'data' / 'survivors.csv').open(newline='') as f:
        for row in DictReader(f):
            a = tuple(int(row[f'axis_{i}']) for i in range(1, 9))
            h = sums(a)
            require(a not in out and len(h) == 256, a)
            require(max(h) == int(row['diameter']) <= 32000, a)
            block = tuple(p for p in primes if len({v % p for v in h}) == p)
            require(block and block[0] == int(row['first_covering_prime']) >= 37, a)
            out[a] = block
    return out


def other_examples():
    offsets = sums((2, 12, 18))
    require(offsets == {0, 2, 12, 14, 18, 20, 30, 32}, 'Figure 1')
    require(all(prime(663569 + x) for x in offsets), 'three-dimensional shift')
    h = sums(LAST)
    require(sum(LAST) == 30572 and sum(ONLY37) == 25388, 'witness diameters')
    holes = [1, 1, 1, 5, 7, 1, 11, 5, 14, 8, 3, 5, 34]
    for p, gap in zip([q for q in range(2, 42) if prime(q)], holes, strict=True):
        require(gap not in {x % p for x in h}, (p, gap))
    require(set(range(41)) - {x % 41 for x in h} == {34}, 'last omission')
    require(len({x % 43 for x in h}) == 43, 'last obstruction')
    h = sums(UPPER)
    require(len(h) == 256 and max(h) == 116306, 'upper example')
    for p in range(2, 257):
        if prime(p):
            require(len({v % p for v in h}) < p, ('upper', p))


def main():
    parts = from_parts()
    require(parts == from_table() and len(parts) == 1081, 'output mismatch')
    counts = Counter(parts.values())
    for block, target in EXPECTED.items():
        require(counts[block] == target, (block, counts[block], target))
        print(' '.join(map(str,block)) or 'none', counts[block])
    require(parts[ONLY37] == (37,) and parts[LAST] == (43,), 'witnesses')
    require(all(37 in b or 43 in b for b in parts.values()), '37/43 cover')
    require(sum(37 not in b for b in parts.values()) == 33, 'after 37')
    other_examples()
    print('All 1081 rows agree. All 33 lists passing 37 fail at 43.')
    print('The shifted 3-cube, both cutoff witnesses, and the upper example pass.')


if __name__ == '__main__':
    main()
