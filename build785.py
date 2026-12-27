"""Generate a mixed-row S(2,8,785) and check all pairs. Standard library, Python 3.10+.
Run python -I -S build785.py [seed file] [--export path]. The default data are beside this script.
"""
from pathlib import Path
from itertools import combinations, permutations, product
from collections import Counter
import argparse
import hashlib


def require(ok, failure):
    if not ok:
        raise ValueError(failure)


def product8(a, b):
    result = 0
    for _ in range(3):
        if b & 1:
            result ^= a
        a = (2*a) ^ (11 if a & 4 else 0)
        b >>= 1
    return result


def affine():
    for x in range(8):
        yield list(range(8*x, 8*x+8))
    for m, b in product(range(8), repeat=2):
        yield [8*x + (product8(m, x) ^ b) for x in range(8)]


def check(v, blocks):
    require(len(blocks)*56 == v*(v-1), 'block count')
    degree = [0]*v
    used = bytearray(v*v)
    for block in blocks:
        require(len(block) == len(set(block)) == 8, 'size/repetition')
        for i in block:
            require(type(i) is int and 0 <= i < v, 'point')
            degree[i] += 1
        for i, j in combinations(sorted(block), 2):
            require(used[i*v+j] == 0, ('duplicate pair', i, j))
            used[i*v+j] = 1
    require(degree == [(v-1)//7]*v, 'degree')
    require(all(used[i*v+j] == 1 for i, j in combinations(range(v), 2)), 'missing pair')
    print(f'PASS {v} blocks={len(blocks)} degree={degree[0]} pairs={sum(used)}')


def reject(bad, v):
    try:
        check(v, bad)
    except ValueError:
        return
    raise RuntimeError("invalid design accepted")


def controls(v, blocks):
    reject(blocks[1:], v)
    reject([blocks[1]] + blocks[1:], v)
    for x in [blocks[0][1], v, True]:
        reject([[x]+blocks[0][1:]]+blocks[1:], v)
    copy = [b[:] for b in blocks]
    j = next(j for j, b in enumerate(blocks) if not set(b).intersection(blocks[0]))
    copy[0][0], copy[j][0] = copy[j][0], copy[0][0]
    reject(copy, v)
    print(f'PASS {v} six negative controls')


def seeds(path):
    header, *lines = path.read_text(encoding='ascii').splitlines()
    g = int(header)
    require(g in (46, 56) and pow(g, 3, 103) == 1, 'multiplier')
    require(len(lines) == 11, 'seed count')
    rows = []
    for i, line in enumerate(lines):
        numbers = list(map(int, line.split()))
        k = 7 if i < 9 else 8
        require(len(numbers) == 2*k, 'columns')
        row = list(zip(numbers[::2], numbers[1::2]))
        require(all(0 <= x < 7 and 0 <= y < 103 for x,y in row), 'range')
        if k == 7:
            require(sorted(x for x,y in row) == list(range(7)), 'transversal')
            require(set(row) == {(2*x % 7, g*y % 103) for x,y in row}, 'fixed')
            rows.append(row)
        else:
            for _ in range(3):
                rows.append(row)
                row = [(2*x % 7, g*y % 103) for x,y in row]
    return rows


def develop(rows, q):
    differences = Counter(((a-b)%7, (c-d)%q)
                          for r in rows for (a,c),(b,d) in permutations(r, 2))
    require(differences == Counter(product(range(7), range(1,q))), 'relative differences')
    print('PASS', len(differences), 'ordered relative differences')
    start = 7*q
    for y in range(q):
        yield [7*y+j for j in range(7)] + [start]
    t = 0
    for row in rows:
        for j, z in product(range(7), range(q)):
            block = [7*((y+z)%q)+(x+j)%7 for x,y in row]
            if len(row) == 7:
                block.append(start+1+7*t+j)
            yield block
        t += len(row) == 7
    require(t == 9, 'hole size')
    for block in affine():
        yield [start+x for x in block]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path, nargs='?', default=Path(__file__).with_name('seed785.txt'))
    parser.add_argument('--export', type=Path)
    args = parser.parse_args()
    plane = list(affine())
    check(64, plane)
    controls(64, plane)
    design = list(develop(seeds(args.path), 103))
    check(785, design)
    controls(785, design)
    data = ''.join(','.join(map(str,b))+'\n' for b in design).encode('ascii')
    print('SHA-256', hashlib.sha256(data).hexdigest())
    if args.export:
        with args.export.open('xb') as f:
            f.write(data)


if __name__ == '__main__':
    main()
