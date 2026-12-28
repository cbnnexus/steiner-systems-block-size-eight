"""Generate and verify S(2,8,1233) via 8-GDD(49^25) + 8 over (Z_7 x Z_7) x F_25.
Standard library only, Python 3.10+.
Run: python -I -S build1233.py [seed file] [--export path]
The default seed file is seed1233.txt beside this script.
"""
from pathlib import Path
from itertools import combinations, permutations
from collections import Counter
import argparse
import hashlib


def require(ok, failure):
    if not ok:
        raise ValueError(failure)


# Arithmetic in Z_7 x Z_7 and F_25 = F_5[u]/(u^2 - 2)
def add_x(a, b): return ((a[0] + b[0]) % 7, (a[1] + b[1]) % 7)
def sub_x(a, b): return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)
def add_y(a, b): return ((a[0] + b[0]) % 5, (a[1] + b[1]) % 5)
def sub_y(a, b): return ((a[0] - b[0]) % 5, (a[1] - b[1]) % 5)
def neg_y(a): return ((-a[0]) % 5, (-a[1]) % 5)
def mul_y(a, b): return ((a[0] * b[0] + 2 * a[1] * b[1]) % 5, (a[0] * b[1] + a[1] * b[0]) % 5)

W6 = (3, 2)


def psi(pt):
    (x0, x1), y = pt
    return (((2 * x0) % 7, (2 * x1) % 7), mul_y(W6, y))


def pg27():
    """PG(2,7) on 0..56 with [49..56] as the last (shared) block."""
    blocks = []
    for m in range(7):
        for b in range(7):
            blocks.append([7 * x + (m * x + b) % 7 for x in range(7)] + [49 + m])
    for x in range(7):
        blocks.append([7 * x + y for y in range(7)] + [56])
    blocks.append(list(range(49, 57)))
    return blocks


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
    i0 = next(i for i, p in enumerate(copy[0]) if p not in copy[1])
    i1 = next(i for i, p in enumerate(copy[1]) if p not in copy[0])
    copy[0][i0], copy[1][i1] = copy[1][i1], copy[0][i0]
    reject(copy, v)
    print(f'PASS {v} six negative controls')


def parse_pt(tok):
    a, b, c, d = map(int, tok.split(','))
    require(0 <= a < 7 and 0 <= b < 7 and 0 <= c < 5 and 0 <= d < 5, 'coord range')
    return ((a, b), (c, d))


def load_seeds(path):
    require(mul_y(mul_y(W6, W6), W6) == (4, 0), 'w6^3 = -1')
    require(mul_y(W6, W6) != (1, 0) and W6 != (4, 0), 'w6 order 6')
    data = {}
    for raw in path.read_text(encoding='ascii').splitlines():
        line = raw.strip()
        if not line or line.startswith('#'):
            continue
        parts = line.split()
        data[parts[0]] = parts[1:]
    require(set(data) == {'HALF', 'FULL0', 'FULL1', 'FULL2'}, 'seed keys')

    half_pairs = [parse_pt(t) for t in data['HALF']]
    require(len(half_pairs) == 4, 'half count')
    b_half = []
    for x, y in half_pairs:
        b_half.append((x, y))
        b_half.append((x, neg_y(y)))
    require(len(set(b_half)) == 8, 'half distinct')
    require(set(psi(psi(psi(p))) for p in b_half) == set(b_half), 'half fixed by Psi^3')

    base8 = []
    cur = list(b_half)
    for _ in range(3):
        base8.append(cur)
        cur = [psi(p) for p in cur]

    for key in ('FULL0', 'FULL1', 'FULL2'):
        pts = [parse_pt(t) for t in data[key]]
        require(len(set(pts)) == 8, f'{key} distinct')
        cur = list(pts)
        for _ in range(6):
            base8.append(cur)
            cur = [psi(p) for p in cur]
    require(len(base8) == 21, 'base8 count')
    return base8


def encode_pt(x, y):
    return 49 * (5 * y[0] + y[1]) + (7 * x[0] + x[1])


def develop(base8):
    diffs = Counter()
    for blk in base8:
        for (x1, y1), (x2, y2) in permutations(blk, 2):
            dy = sub_y(y1, y2)
            require(dy != (0, 0), 'dy=0 in base8')
            diffs[(sub_x(x1, x2), dy)] += 1
    expected = Counter(
        ((x0, x1), (y0, y1))
        for x0 in range(7) for x1 in range(7)
        for y0 in range(5) for y1 in range(5)
        if (y0, y1) != (0, 0)
    )
    require(diffs == expected, 'ordered relative differences')
    print('PASS', len(diffs), 'ordered relative differences on (Z_7 x Z_7) x F_25^*')

    # Finite points 0..1224 (25 groups of 49), shared 8-block 1225..1232.
    for blk in base8:
        for sx0 in range(7):
            for sx1 in range(7):
                sx = (sx0, sx1)
                for sy0 in range(5):
                    for sy1 in range(5):
                        sy = (sy0, sy1)
                        yield [encode_pt(add_x(x, sx), add_y(y, sy)) for x, y in blk]

    pg = pg27()
    for y in range(25):
        base = 49 * y
        for line in pg[:-1]:
            yield [base + p if p < 49 else 1225 + (p - 49) for p in line]

    yield list(range(1225, 1233))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path, nargs='?', default=Path(__file__).with_name('seed1233.txt'))
    parser.add_argument('--export', type=Path)
    args = parser.parse_args()

    pg = pg27()
    check(57, pg)
    controls(57, pg)

    base8 = load_seeds(args.path)
    design = list(develop(base8))
    check(1233, design)
    controls(1233, design)

    data = ''.join(','.join(map(str, b)) + '\n' for b in design).encode('ascii')
    print('SHA-256', hashlib.sha256(data).hexdigest())
    if args.export:
        with args.export.open('xb') as f:
            f.write(data)


if __name__ == '__main__':
    main()
