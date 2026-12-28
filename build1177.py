"""Generate and verify S(2,8,1177) via 8-GDD(7^151 119^1) + 1 over Z_7 x Z_151.
Standard library only, Python 3.10+.
Run: python -I -S build1177.py [seed file] [--export path]
The default seed file is seed1177.txt beside this script.
"""
from pathlib import Path
from itertools import combinations, permutations, product
from collections import Counter
import argparse
import hashlib


def require(ok, failure):
    if not ok:
        raise ValueError(failure)


def mul16(a, b):
    """Multiplication in F_16 = F_2[X]/(X^4 + X + 1) (polynomial 0b10011 = 19)."""
    r = 0
    for _ in range(4):
        if b & 1:
            r ^= a
        a <<= 1
        if a & 16:
            a ^= 19
        b >>= 1
    return r


def denniston120():
    """Denniston maximal-arc S(2,8,120) on 0..119 in AG(2,16).

    Points are (x, y) in F_16^2 with X^3*x^2 + x*y + y^2 in span_{F_2}{1, X, X^2}
    (values < 8 in polynomial bit representation), ordered lexicographically by (x, y).
    Blocks are nonempty intersections with affine lines y = m*x + b (m in 0..15) and x = b.
    """
    pts = [
        (x, y)
        for x, y in product(range(16), repeat=2)
        if (mul16(8, mul16(x, x)) ^ mul16(x, y) ^ mul16(y, y)) < 8
    ]
    require(len(pts) == 120, 'arc size')
    idx = {p: i for i, p in enumerate(pts)}
    for m in range(17):
        for b in range(16):
            line = [(b, x) if m == 16 else (x, mul16(m, x) ^ b) for x in range(16)]
            cut = [idx[p] for p in line if p in idx]
            if cut:
                require(len(cut) == 8, 'line intersection')
                yield cut


def check(v, blocks):
    require(len(blocks) * 56 == v * (v - 1), 'block count')
    degree = [0] * v
    used = bytearray(v * v)
    for block in blocks:
        require(len(block) == len(set(block)) == 8, 'size/repetition')
        for i in block:
            require(type(i) is int and 0 <= i < v, 'point')
            degree[i] += 1
        for i, j in combinations(sorted(block), 2):
            pos = i * v + j
            require(used[pos] == 0, ('duplicate pair', i, j))
            used[pos] = 1
    require(degree == [(v - 1) // 7] * v, 'degree')
    require(sum(used) == v * (v - 1) // 2, 'missing pair')
    print(f'PASS {v} blocks={len(blocks)} degree={degree[0]} pairs={sum(used)}')


def reject(bad, v):
    try:
        check(v, bad)
    except ValueError:
        return
    raise RuntimeError('invalid design accepted')


def controls(v, blocks):
    reject(blocks[1:], v)
    reject([blocks[1]] + blocks[1:], v)
    for x in [blocks[0][1], v, True]:
        reject([[x] + blocks[0][1:]] + blocks[1:], v)
    copy = [b[:] for b in blocks]
    j = next(j for j, b in enumerate(blocks) if not set(b).intersection(blocks[0]))
    copy[0][0], copy[j][0] = copy[j][0], copy[0][0]
    reject(copy, v)
    print(f'PASS {v} six negative controls')


def seeds(path):
    header, *lines = [ln.strip() for ln in path.read_text(encoding='ascii').splitlines() if ln.strip()]
    g = int(header)
    require(g in (32, 118) and pow(g, 3, 151) == 1, 'multiplier')
    require(len(lines) == 19, 'seed count')
    rows = []
    for i, line in enumerate(lines):
        numbers = list(map(int, line.split()))
        k = 7 if i < 17 else 8
        require(len(numbers) == 2 * k, 'columns')
        row = list(zip(numbers[::2], numbers[1::2]))
        require(len(set(row)) == k, 'duplicate seed point')
        require(all(0 <= x < 7 and 0 <= y < 151 for x, y in row), 'range')
        if k == 7:
            require(sorted(x for x, _ in row) == list(range(7)), 'transversal')
            require(set(row) == {(2 * x % 7, g * y % 151) for x, y in row}, 'fixed')
            rows.append(row)
        else:
            for _ in range(3):
                rows.append(row)
                row = [(2 * x % 7, g * y % 151) for x, y in row]
    require(len(rows) == 23, 'row count')
    return rows


def develop(rows, q=151):
    differences = Counter(
        ((a - b) % 7, (c - d) % q)
        for r in rows
        for (a, c), (b, d) in permutations(r, 2)
    )
    require(differences == Counter(product(range(7), range(1, q))), 'relative differences')
    print('PASS', len(differences), 'ordered relative differences')

    start = 7 * q
    for y in range(q):
        yield [7 * y + j for j in range(7)] + [start]
    t = 0
    for row in rows:
        for j, z in product(range(7), range(q)):
            block = [7 * ((y + z) % q) + (x + j) % 7 for x, y in row]
            if len(row) == 7:
                block.append(start + 1 + 7 * t + j)
            yield block
        t += len(row) == 7
    require(t == 17, 'hole size')
    for block in denniston120():
        yield [start + x for x in block]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path, nargs='?', default=Path(__file__).with_name('seed1177.txt'))
    parser.add_argument('--export', type=Path)
    args = parser.parse_args()

    arc = list(denniston120())
    check(120, arc)
    controls(120, arc)

    design = list(develop(seeds(args.path), 151))
    check(1177, design)
    controls(1177, design)

    data = ''.join(','.join(map(str, b)) + '\n' for b in design).encode('ascii')
    print('SHA-256', hashlib.sha256(data).hexdigest())
    if args.export:
        with args.export.open('xb') as f:
            f.write(data)


if __name__ == '__main__':
    main()
