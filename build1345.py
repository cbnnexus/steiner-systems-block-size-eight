"""Generate and verify S(2,8,1345) via 8-GDD(49^25 112^1) + 8 over (Z_7 x Z_7) x F_25.
Standard library only, Python 3.10+.
Run: python -I -S build1345.py [seed file] [--export path]
The default seed file is seed1345.txt beside this script.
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


def denniston120():
    """Denniston maximal-arc S(2,8,120) on 0..119 relabeled so [112..119] is the last (shared) block."""
    def mul16(a, b):
        r = 0
        for _ in range(4):
            if b & 1:
                r ^= a
            a <<= 1
            if a & 16:
                a ^= 19  # X^4 + X + 1
            b >>= 1
        return r

    pts = []
    for x in range(16):
        xx = mul16(x, x)
        for y in range(16):
            if (mul16(8, xx) ^ mul16(x, y) ^ mul16(y, y)) < 8:
                pts.append((x, y))
    require(len(pts) == 120, 'arc size')
    idx = {p: i for i, p in enumerate(pts)}
    raw = []
    for m in range(16):
        for b in range(16):
            blk = [idx[(x, mul16(m, x) ^ b)] for x in range(16) if (x, mul16(m, x) ^ b) in idx]
            if blk:
                require(len(blk) == 8, 'line size')
                raw.append(blk)
    for b in range(16):
        blk = [idx[(b, y)] for y in range(16) if (b, y) in idx]
        if blk:
            require(len(blk) == 8, 'vertical size')
            raw.append(blk)
    require(len(raw) == 255, 'arc blocks')
    b0 = set(raw[0])
    perm = {}
    ni = 0
    for p in range(120):
        if p not in b0:
            perm[p] = ni
            ni += 1
    for k, p in enumerate(raw[0]):
        perm[p] = 112 + k
    out = [sorted(perm[p] for p in blk) for blk in raw[1:]]
    out.append(list(range(112, 120)))
    return out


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
    # Swap two points not shared between block 0 and block 1 (works even in projective planes where all lines meet)
    i0 = next(i for i, p in enumerate(copy[0]) if p not in copy[1])
    i1 = next(i for i, p in enumerate(copy[1]) if p not in copy[0])
    copy[0][i0], copy[1][i1] = copy[1][i1], copy[0][i0]
    reject(copy, v)
    print(f'PASS {v} six negative controls')


def parse_pt(tok):
    a, b, c, d = map(int, tok.split(','))
    require(0 <= a < 7 and 0 <= b < 7 and 0 <= c < 5 and 0 <= d < 5, 'coord range')
    return ((a, b), (c, d))


def parse_line_gen(tok):
    a, b = map(int, tok.split(','))
    require(0 <= a < 7 and 0 <= b < 7 and (a, b) != (0, 0), 'line gen')
    return (a, b)


def coset_rep(gen):
    # Choose complementary vector e1 so {e1, gen} spans Z_7 x Z_7.
    return (1, 0) if gen == (0, 1) else (0, 1)


def is_transversal(gen, row):
    e1 = coset_rep(gen)
    # Determinant of [e1, gen] mod 7 must be nonzero; coset index is linear functional vanishing on gen.
    det = (e1[0] * gen[1] - e1[1] * gen[0]) % 7
    require(det != 0, 'basis')
    # Coset of (x0, x1) along e1 mod <gen>: (x0*gen[1] - x1*gen[0]) * det^{-1} mod 7
    seen = {((x0 * gen[1] - x1 * gen[0]) % 7) for (x0, x1), _ in row}
    return len(seen) == 7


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
    require(set(data) == {'HALF', 'FULL', 'R7_0', 'R7_1', 'FIX0', 'FIX1'}, 'seed keys')

    half_pairs = [parse_pt(t) for t in data['HALF']]
    require(len(half_pairs) == 4, 'half count')
    b_half = []
    for x, y in half_pairs:
        b_half.append((x, y))
        b_half.append((x, neg_y(y)))
    require(len(set(b_half)) == 8, 'half distinct')
    require(set(psi(psi(psi(p))) for p in b_half) == set(b_half), 'half fixed by Psi^3')

    b_full = [parse_pt(t) for t in data['FULL']]
    require(len(set(b_full)) == 8, 'full distinct')

    base8 = []
    cur = list(b_half)
    for _ in range(3):
        base8.append(cur)
        cur = [psi(p) for p in cur]
    cur = list(b_full)
    for _ in range(6):
        base8.append(cur)
        cur = [psi(p) for p in cur]
    require(len(base8) == 9, 'base8 count')

    base7 = []
    for key in ('R7_0', 'R7_1'):
        gen = parse_line_gen(data[key][0])
        pts = [parse_pt(t) for t in data[key][1:]]
        require(len(set(pts)) == 7 and is_transversal(gen, pts), f'{key} transversal')
        cur = list(pts)
        for _ in range(6):
            base7.append((gen, cur))
            cur = [psi(p) for p in cur]
    for key in ('FIX0', 'FIX1'):
        gen = parse_line_gen(data[key][0])
        pts = [parse_pt(t) for t in data[key][1:]]
        require(len(set(pts)) == 7 and is_transversal(gen, pts), f'{key} transversal')
        require(set(psi(psi(p)) for p in pts) == set(pts), f'{key} fixed by Psi^2')
        base7.append((gen, pts))
        base7.append((gen, [psi(p) for p in pts]))
    require(len(base7) == 16, 'base7 count')
    return base8, base7


def encode_pt(x, y):
    return 49 * (5 * y[0] + y[1]) + (7 * x[0] + x[1])


def develop(base8, base7):
    diffs = Counter()
    for blk in base8:
        for (x1, y1), (x2, y2) in permutations(blk, 2):
            dy = sub_y(y1, y2)
            require(dy != (0, 0), 'dy=0 in base8')
            diffs[(sub_x(x1, x2), dy)] += 1
    for gen, blk in base7:
        require(is_transversal(gen, blk), 'developed 7-row transversal')
        for (x1, y1), (x2, y2) in permutations(blk, 2):
            dy = sub_y(y1, y2)
            require(dy != (0, 0), 'dy=0 in base7')
            diffs[(sub_x(x1, x2), dy)] += 1
    expected = Counter(
        ((x0, x1), (y0, y1))
        for x0 in range(7) for x1 in range(7)
        for y0 in range(5) for y1 in range(5)
        if (y0, y1) != (0, 0)
    )
    require(diffs == expected, 'ordered relative differences')
    print('PASS', len(diffs), 'ordered relative differences on (Z_7 x Z_7) x F_25^*')

    # Finite points 0..1224, infinite group (size 112) 1225..1336, shared 8-block 1337..1344.
    for blk in base8:
        for sx0 in range(7):
            for sx1 in range(7):
                sx = (sx0, sx1)
                for sy0 in range(5):
                    for sy1 in range(5):
                        sy = (sy0, sy1)
                        yield [encode_pt(add_x(x, sx), add_y(y, sy)) for x, y in blk]

    for ridx, (gen, blk) in enumerate(base7):
        e1 = coset_rep(gen)
        for c in range(7):
            inf_pt = 1225 + 7 * ridx + c
            for t in range(7):
                sx = ((c * e1[0] + t * gen[0]) % 7, (c * e1[1] + t * gen[1]) % 7)
                for sy0 in range(5):
                    for sy1 in range(5):
                        sy = (sy0, sy1)
                        yield [encode_pt(add_x(x, sx), add_y(y, sy)) for x, y in blk] + [inf_pt]

    pg = pg27()
    for y in range(25):
        base = 49 * y
        for line in pg[:-1]:
            yield [base + p if p < 49 else 1337 + (p - 49) for p in line]

    for line in denniston120():
        yield [1225 + p if p < 112 else 1337 + (p - 112) for p in line]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path, nargs='?', default=Path(__file__).with_name('seed1345.txt'))
    parser.add_argument('--export', type=Path)
    args = parser.parse_args()

    pg = pg27()
    check(57, pg)
    controls(57, pg)

    arc = denniston120()
    check(120, arc)
    controls(120, arc)

    base8, base7 = load_seeds(args.path)
    design = list(develop(base8, base7))
    check(1345, design)
    controls(1345, design)

    data = ''.join(','.join(map(str, b)) + '\n' for b in design).encode('ascii')
    print('SHA-256', hashlib.sha256(data).hexdigest())
    if args.export:
        with args.export.open('xb') as f:
            f.write(data)


if __name__ == '__main__':
    main()
