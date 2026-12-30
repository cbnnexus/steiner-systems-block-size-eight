"""Reconstruct and verify twenty-one S(2,8,v) and the finite part of the 56^q proof.

Python 3.10+, standard library. Run python -I -S verify.py --help.
All group products use the left argument first in the written product.
A common right translation preserves the quotient a * inverse(b).
"""
import argparse
from collections import Counter
import hashlib
import json
from itertools import combinations, permutations, product
from pathlib import Path

DATA = json.loads(Path(__file__).with_name("seeds.json").read_text(encoding="ascii"))
ORDERS = (337, 736, 785, 1065, 1128, 1177, 1233, 1240, 1296, 1345, 1401, 1408, 1457,
          1464, 1513, 1520, 1569, 1737, 2241, 3305, 3473)


def require(test, why):
    if not test:
        raise ValueError(why)


def binary(x, y, modulus=11):
    """Product of bit polynomials, including reduction by the leading bit."""
    top = 1 << (modulus.bit_length() - 1)
    out = 0
    while y:
        if y & 1:
            out ^= x
        y >>= 1
        x <<= 1
        if x & top:
            x ^= modulus
    return out


def field(q):
    """Operation tables for the fields used in the certificates."""
    if q in (25, 169):
        p = 5 if q == 25 else 13

        def pack(a, b):
            return a % p + p * (b % p)

        def add(x, y):
            return pack(x % p + y % p, x // p + y // p)

        def mul(x, y):
            b, a = divmod(x, p)
            d, c = divmod(y, p)
            return pack(a*c + 2*b*d, a*d + b*c)
    elif q == 27:
        def digits(x):
            return x % 3, x // 3 % 3, x // 9

        def pack(a, b, c):
            return a % 3 + 3*(b % 3) + 9*(c % 3)

        def add(x, y):
            return pack(*(i+j for i, j in zip(digits(x), digits(y))))

        def mul(x, y):
            a, b, c = digits(x)
            d, e, f = digits(y)
            # T^3=T+1, T^4=T^2+T
            h = b*f+c*e
            return pack(a*d+h, a*e+b*d+h+c*f, a*f+b*e+c*d+c*f)
    else:
        require(q >= 2 and all(q % n for n in range(2, q)), "unknown field")

        def add(x, y):
            return (x+y) % q

        def mul(x, y):
            return x*y % q
    return tuple([[op(i, j) for j in range(q)] for i in range(q)] for op in (add, mul))


def affine(u, v):
    """Compose the two affine maps, applying v first."""
    b, a = divmod(u, 8)
    d, c = divmod(v, 8)
    for _ in range(b):
        c = binary(2, c)
    return 8*((b+d) % 7) + (a ^ c)


def quaternion(x, y):
    h, i = divmod(x, 4)
    k, j = divmod(y, 4)
    return 4*(h ^ k) + (i + (-j if h else j) + 2*h*k) % 4


def differences(rows, h, op, add):
    """Check ordered relative differences on H x F, allowing mixed row lengths."""
    q = len(add)
    inverse = [next(j for j in range(h) if op(i, j) == 0) for i in range(h)]
    neg = [row.index(0) for row in add]
    seen = set()
    for row in rows:
        require(len(row) in (7, 8), "row size")
        for (u, x), (v, y) in permutations(row, 2):
            d = op(u, inverse[v]), add[x][neg[y]]
            require(d[1] and d not in seen, ("bad quotient", h, q, d))
            seen.add(d)
    require(seen == set(product(range(h), range(1, q))), ("incomplete", h, q))


def affine_rows(q, add, mul):
    neg = [r.index(0) for r in add]
    squares = sorted({mul[i][i] for i in range(1, q)})
    require(neg[1] not in squares and len(squares)*2 == q-1, "squares")
    columns = list(zip(DATA["labels"], DATA["small"][str(q)], strict=True))
    require(len(columns) == 16, "columns")
    rows = [columns[:8], columns[8:]]
    inv = [next(j for j in range(56) if affine(i, j) == 0) for i in range(56)]
    test = [affine(u, inv[v]) for row in rows for (u, x), (v, y) in permutations(row, 2)
            if add[x][neg[y]] in squares]
    require(sorted(test) == list(range(56)), ("square test", q))
    return [[(u, mul[s][x]) for u, x in row] for row in rows for s in squares]


def check_family():
    inv = [next(j for j in range(56) if affine(i, j) == 0) for i in range(56)]
    ordered = DATA["ordered"]
    require(list(map(len, ordered)) == [8, 8], "ordered lists")
    test = [affine(u, inv[v]) for row in ordered for u, v in combinations(row, 2)]
    require(sorted(test) == list(range(56)), "forward quotients")
    print("PASS 56 forward quotients")
    small = {p**e for p in range(2, 128) if all(p % d for d in range(2, p))
             for e in range(1, 8) if 19 <= p**e < 128 and p**e % 4 == 3}
    require(set(DATA["small"]) == set(map(str, small)), "small field range")
    for q in sorted(small):
        add, mul = field(q)
        differences(affine_rows(q, add, mul), 56, affine, add)
        print("PASS field", q, "ordered differences", 56*(q-1))


def uniform_rows(v, q, add, mul):
    if q in (23, 27, 59):
        return 56, affine, affine_rows(q, add, mul)
    n = 16 if v == 1464 else 8
    if n == 16:
        def group(u, w):
            return 2*quaternion(u//2, w//2) + ((u ^ w) & 1)
        table = DATA["large"]
        alpha = table["mp"].__getitem__
        g, r, lengths = 2, 2, [6, 6, 12]
        raw = [table[k] for k in ("SA", "SB", "FL")]
    elif q in (13, 25):
        header, *raw = DATA["short"][str(q)]
        r = 2
        if q == 13:
            require(header == [2, 1], "Q8 header")
            group = quaternion
            g = 4

            def alpha(u):
                return (u & 4) + (u//4-u) % 4
        else:
            g = header[1]

            def group(u, w):
                return u ^ w

            def alpha(u):
                return u ^ (u >> 1)
        lengths = [(q-1)//4, (q-1)//4, (q-1)//2]
    else:
        (_, g), a, x, b, y = DATA["twist"][str(q)]
        r = 3
        lengths = [(q-1)//2]*2
        raw = [[q*u+c for u, c in zip(A, C, strict=True)] for A, C in [(a, x), (b, y)]]

        def group(u, w):
            return u ^ w

        def alpha(u):
            return binary(u, u)

    def op(u, w):
        return n*((u//n+w//n) % 7) + group(u % n, w % n)

    rows = []
    for seed, length in zip(raw, lengths, strict=True):
        row = [divmod(k, q) for k in seed]
        for _ in range(length):
            rows.append(row)
            row = [(n*((r*(u//n)) % 7) + alpha(u % n), mul[g][c]) for u, c in row]
    return n*7, op, rows


def plane(size):
    """PG(2,7) or affine lines restricted to the prescribed point set."""
    if size == 57:
        for m, b in product(range(7), repeat=2):
            yield [7*x+(m*x+b) % 7 for x in range(7)] + [49+m]
        for x in range(7):
            yield [7*x+y for y in range(7)] + [56]
        yield list(range(49, 57))
        return

    q, modulus, a = {64: (8, 11, 0), 120: (16, 19, 8), 232: (32, 37, 1)}[size]

    def mul(x, y):
        return binary(x, y, modulus)

    points = [(x, y) for x, y in product(range(q), repeat=2)
              if (mul(a, mul(x, x)) ^ mul(x, y) ^ mul(y, y)) < 8]
    require(len(points) == size, "arc size")
    label = {p: i for i, p in enumerate(points)}
    for m in range(q+1):
        for b in range(q):
            line = [(b, x) if m == q else (x, mul(m, x) ^ b) for x in range(q)]
            cut = [label[p] for p in line if p in label]
            if cut:
                require(len(cut) == 8, "line intersection")
                yield cut


def uniform(v):
    q, shared = divmod(v, 112 if v == 1464 else 56)
    add, mul = field(q)
    h, op, rows = uniform_rows(v, q, add, mul)
    differences(rows, h, op, add)
    translations = [[op(u, t) for u in range(h)] for t in range(h)]
    for row in rows:
        for delta in add:
            for perm in translations:
                yield [h*delta[x]+perm[u] for u, x in row]

    lines = list(plane(h+shared))
    if h == 112:
        order = [p for p in range(120) if p not in lines[0]] + lines[0]
        pos = {u: i for i, u in enumerate(order)}
        lines = [[pos[p] for p in line] for line in lines]
    for j in range(q):
        for line in lines:
            if j and all(x >= h for x in line):
                continue
            yield [h*j+x if x < h else h*q+x-h for x in line]


def mixed(v):
    if v in (785, 1177):
        q, g, count = (103, 46, 9) if v == 785 else (151, 32, 17)
        t = DATA["fixed"][str(v)]
        require(g != 1 and pow(g, 3, q) == 1, "order three")
        h = g*g % q
        add, mul = field(q)

        def image(row):
            return [(2*x % 7, g*y % q) for x, y in row]

        rows = []
        for a, b in t["pairs"]:
            row = list(enumerate([0, a, g*a % q, b, h*a % q, h*b % q, g*b % q]))
            require(set(image(row)) == set(row), "fixed transversal")
            rows.append(row)
        require(len(rows) == count, "fixed row count")
        for row in t["seeds"]:
            require(len(row) == 8, "long seed")
            for _ in range(3):
                rows.append(row)
                row = image(row)
        require(len(rows) == count+6, "total row count")
    elif v == 1240:
        t = DATA["mixed"]
        q = t["q"]
        add, mul = field(q)
        g = t["g7"]
        powers = [1]
        for _ in range(6):
            powers.append(mul[g][powers[-1]])
        require(len(set(powers)) == 7 and mul[g][powers[-1]] == 1, "order seven")
        rows = [[(i, mul[x][t["y0_fix"]]) for i, x in enumerate(powers)]]
        for key in ("RG", "B1", "B2"):
            if key == "B1":
                rows.append([(0, 0)] + [(t["x1_fix"], mul[x][t["y1_fix"]]) for x in powers])
            for s in powers:
                rows.append([(x, mul[s][y]) for x, y in
                             zip(t[key+"_X"], t[key+"_Y"], strict=True)])
    else:
        (q, m, g), *seed = DATA["holes"][str(v)]
        add, mul = field(q)
        rows = []
        for i in range(0, len(seed), 2):
            row = list(zip(seed[i], seed[i+1], strict=True))
            for _ in range(m):
                rows.append(row)
                row = [((2*x) % 7, mul[g][y]) for x, y in row]
    differences(rows, 7, lambda x, y: (x+y) % 7, add)
    start = 7*q
    for y in range(q):
        yield [7*y+x for x in range(7)] + [start]
    extra = start + 1
    for row in rows:
        short = len(row) == 7
        if short:
            require(sorted(x for x, _ in row) == list(range(7)), "seven-row")
        for j in range(7):
            end = [extra+j] if short else []
            for delta in add:
                yield [7*delta[y] + (x+j) % 7 for x, y in row] + end
        if short:
            extra += 7
    require(extra == v, "extra points")
    lines = list(plane(v-start))
    if v == 785:
        # The archive at this order lists vertical lines first.
        lines = lines[-8:] + lines[:-8]
    for line in lines:
        yield [start+x for x in line]


def cyclic():
    rows = [[(x*128**e) % 337 for x in row] for row in DATA["cyclic"] for e in range(3)]
    require(sorted((x-y) % 337 for row in rows for x, y in permutations(row, 2))
            == list(range(1, 337)), "cyclic differences")
    for row in rows:
        for z in range(337):
            yield [(x+z) % 337 for x in row]


def groups49(v):
    """Use F25 indices c+5d internally, 5c+d in the archived group order."""
    add, mul = field(25)

    def plus(x, y):
        return 7*((x//7+y//7) % 7) + (x+y) % 7

    def psi(row):
        return [(plus(x, x), mul[13][y]) for x, y in row]

    def label(x, y):
        return 49*(5*(y % 5)+y//5) + x

    rows = []
    periods = [3, 6, 6, 6] if v == 1233 else [3, 6, 6, 6, 2, 2]
    for i, (seed, period) in enumerate(zip(DATA["groups49"][str(v)], periods, strict=True)):
        row = []
        for a, b, c, d in seed:
            row.append((7*a+b, c+5*d))
            if i == 0:
                row.append((7*a+b, (-c) % 5 + 5*((-d) % 5)))
        start = set(row)
        for j in range(period):
            rows.append(row)
            row = psi(row)
            require((set(row) == start) == (j == period-1), "orbit length")
    differences(rows, 49, plus, add)
    lines = [(1, 0)]*6 + [(0, 1)]*6 + [(1, 2)]*4
    r = 0
    for row in rows:
        if len(row) == 8:
            shifts = [(s, []) for s in range(49)]
        else:
            a, b = lines[r]
            require(len({(b*(x//7)-a*(x % 7)) % 7 for x, _ in row}) == 7, "cosets")
            shifts = [(7*((a*t+(1-a)*c) % 7) + (b*t+a*c) % 7, [1225+7*r+c])
                      for c, t in product(range(7), repeat=2)]
            r += 1
        for s, extra in shifts:
            for c, d in product(range(5), repeat=2):
                delta = add[c+5*d]
                yield [label(plus(x, s), delta[y]) for x, y in row] + extra
    require(1225 + 7*r == v-8, "group size")
    for group in range(25):
        for block in plane(57):
            if block[0] < 49:
                yield [49*group+x if x < 49 else v-8+x-49 for x in block]
    if r:
        common, *other = plane(120)
        order = [x for x in range(120) if x not in common] + common
        pos = {x: 1225+i for i, x in enumerate(order)}
        for block in other:
            yield sorted(pos[x] for x in block)
    yield list(range(v-8, v))



def ten_groups():
    # b+7e+14z, with the square of (0,1,0) equal to (0,0,1).
    def op(h, s):
        x, b = divmod(h, 7)
        y, c = divmod(s, 7)
        return 7*(x ^ y ^ (2*(x & y & 1))) + (b+(-1)**x*c) % 7

    def alpha(h):
        x, b = divmod(h, 7)
        return 7*(x ^ ((x >> 1) & 6) ^ ((x & 1) << 3)) + b

    coords = [(1,0),(1,1),(0,2),(1,2),(2,0),(2,2),(0,1),(2,1),(0,0)]
    # Use ternary coordinate indices internally, the printed order for labels.
    idx = [a+3*b for a,b in coords]
    add = [[(x+y)%3 + 3*((x//3+y//3)%3) for x in range(9)] for y in range(9)]
    rows = []
    for r, data in enumerate(DATA["ten"]):
        seed = list(zip(data[::2], data[1::2], strict=True)) if r < 4 else list(zip(data, range(8), strict=True))
        for _ in range(4 if r < 4 else 2):
            rows.append([(h, idx[i]) for h,i in seed])
            seed = [(alpha(h), (i+2)%8 if i!=8 else 8) for h,i in seed]
    differences(rows,112,op,add)
    require(len(rows)==20, "ten groups")
    for r,row in enumerate(rows):
        if r < 16:
            require(sorted(h%7 for h,_ in row)==list(range(7)), "transversal")
        for s,t in product(range(112),idx):
            extra = [1008+7*r+((-1)**(s//7)*s)%7] if r < 16 else []
            yield [112*idx.index(add[t][y])+op(h,s) for h,y in row]+extra
    base, *others = plane(120)
    pos = [p for p in range(120) if p not in base]+base
    yield list(range(1120,1128))
    for g in range(10):
        for line in others:
            yield sorted(112*(g if x<112 else 9)+x for x in map(pos.index,line))


def op(x,y):
    b,e,z = x//32,(x>>4)&1,(x>>2)&3
    c,f,w = y//32,(y>>4)&1,(y>>2)&3
    return 32*((b+(-1)**e*c)%7)+16*(e^f)+4*((z+(-1)**e*w+2*e*f)%4)+((x^y)&3)


def quaternion_rows():
    V = [(1,0),(0,1),(1,1),(2,1),(2,0),(0,2),(2,2),(1,2),(0,0)]
    add = [[V.index(((a+c)%3,(b+d)%3)) for c,d in V] for a,b in V]
    def act(g,x,y):
        a,b = V[y]
        if g&2:
            x ^= ((x&16)>>3)^((x&1)<<3)
            a,b = a+b,a-b
        if g&1:
            x = 32*((-(x//32))%7)+((x%32)^((x>>4)&1)^((x&2)<<2))
            a,b = -b,a
        if g&4:
            a,b = -a,-b
        return x,V.index((a%3,b%3))
    rows = []
    for line in DATA["quaternion"][0]:
        seed = list(zip(line[::2],line[1::2],strict=True))
        for g in range(8):
            row = [act(g,x,y) for x,y in seed]
            require(sorted(x//32 for x,y in row)==list(range(7)), 'transversal')
            rows.append(row)
    for line,images in zip(DATA["quaternion"][1],[(0,),(0,),(0,1),(0,2),(0,1)],strict=True):
        for g in images:
            rows.append([act(g,x,y) for y,x in enumerate(line)])
    require(len(rows)==40, 'row count')
    return rows,add


def crossing():
    rows,add = quaternion_rows()
    H = range(224)
    table = [[op(x,y) for y in H] for x in H]
    for x,row in enumerate(table):
        require(row[0]==x and table[0][x]==x and sorted(row)==list(H),'group law')
        for y,xy in enumerate(row):
            require(table[xy]==[row[t] for t in table[y]],'associativity')
    inv = [r.index(0) for r in table]
    neg = [r.index(8) for r in add]
    D = Counter((table[h][inv[k]],add[y][neg[z]]) for row in rows
                for (h,y),(k,z) in permutations(row,2))
    require(D==Counter(product(H,range(8))),'right quotients')
    for r,row in enumerate(rows):
        for s,t in product(H,range(9)):
            block = [224*add[y][t]+table[h][s] for h,y in row]
            if r<32:
                block.append(2016+7*r+((-1)**(s//16)*(s//32))%7)
            yield block


def filling():
    W = list(product(range(5),range(5),range(9)))
    for line in DATA["hetman"]:
        seed = [(x//100,x//10%10,x%10) for x in line]
        require(all(p in W for p in seed),'filling labels')
        for a,b,c in W:
            yield [45*((a+x)%5)+9*((b+y)%5)+(c+z)%9 for x,y,z in seed]



def groups224():
    yield from crossing()
    small = list(filling())
    check(225,small)
    for g in range(10):
        for row in small:
            yield [224*g+x if x<224 else 2240 for x in row]


def groups1569():
    """Five seeds on Q8 x C2^2 x Z7^2, followed by 28 projective planes."""
    F = range(7)
    G = list(product(range(8), range(4), F, F))
    label = {g: i for i, g in enumerate(G)}
    # Convert 1,-1,i,-i,j,-j,k,-k to the i^a j^b convention of quaternion().
    convert = (0, 2, 1, 3, 4, 6, 5, 7)
    Q = [[convert[quaternion(x, y)] for y in convert] for x in convert]
    for seed in DATA["groups1569"]:
        orbit = set()
        for i, j in product(range(3), repeat=2):
            base = []
            for n in seed:
                q, v, a, d = G[n]
                for _ in range(i):
                    q = (0, 1, 4, 5, 6, 7, 2, 3)[q]
                for _ in range(i+j):
                    v = (0, 2, 3, 1)[v]
                base.append((q, v, (2**i * 4**j * a) % 7, (2**j * d) % 7))
            key = frozenset(base)
            if key in orbit:
                continue
            orbit.add(key)
            for r, w, b, e in G:
                yield [label[Q[q][r], v ^ w, (a+b)%7, (d+e)%7] for q, v, a, d in base]

    points = [(1, x, y) for x, y in product(F, repeat=2)]
    points += [(0, 1, y) for y in F] + [(0, 0, 1)]
    lines = [[n for n, (x, y, z) in enumerate(points) if (a*x+b*y+c*z)%7 == 0]
             for a, b, c in points]
    for group in range(28):
        members = [n for n, (q, v, a, d) in enumerate(G) if 7*(q//2)+d == group]
        members.append(1568)
        for line in lines:
            yield [members[n] for n in line]


def construct(v):
    if v == 1569:
        return groups1569()
    if v == 2241:
        return groups224()
    if v == 1128:
        return ten_groups()
    if v in (1233, 1345):
        return groups49(v)
    if v == 337:
        return cyclic()
    if v in (785, 1177, 1240, 1457, 3473):
        return mixed(v)
    return uniform(v)


def check(v, blocks):
    """Direct incidence test independent of all group and field operations."""
    require(type(v) is int and v >= 8 and v % 56 in (1, 8), "order")
    pairs = bytearray(v*(v-1)//2)
    degree = [0]*v
    count = 0
    for row in blocks:
        count += 1
        if (len(row) != 8 or any(type(i) is not int or not 0 <= i < v for i in row)
                or len(set(row)) != 8):
            raise ValueError(("invalid block", count))
        for i in row:
            degree[i] += 1
        for i, j in combinations(sorted(row), 2):
            index = j*(j-1)//2 + i
            if pairs[index]:
                raise ValueError(("repeated pair", i, j))
            pairs[index] = 1
    require(count*56 == v*(v-1), "block count")
    require(degree == [(v-1)//7]*v, "degree")
    require(0 not in pairs, "missing pair")
    return count, (v-1)//7, len(pairs)


def encode(row):
    return (",".join(map(str, row)) + "\n").encode("ascii")


def read_csv(path):
    with path.open("r", encoding="ascii", newline=None) as source:
        for line in source:
            cells = line.rstrip("\n").split(",")
            require(all(s.isdecimal() for s in cells), "invalid decimal")
            row = [int(s) for s in cells]
            require(line.encode("ascii") == encode(row), "noncanonical CSV")
            yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orders", type=int, nargs="*", help="default: all twenty-one")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--export", type=Path, help="write new v.csv files here")
    mode.add_argument("--check-dir", type=Path, help="verify existing v.csv files instead")
    args = parser.parse_args()
    check_family()
    require(set(DATA["sha256"]) == set(map(str, ORDERS)), "manifest")
    for v in args.orders or ORDERS:
        require(v in ORDERS, ("unsupported order", v))
        if args.check_dir:
            source = read_csv(args.check_dir / f"{v}.csv")
        else:
            source = construct(v)
        data = bytearray()

        def capture():
            for row in source:
                yield row
                data.extend(encode(row))

        b, r, pairs = check(v, capture())
        require(hashlib.sha256(data).hexdigest() == DATA["sha256"][str(v)],
                ("valid design but different serialization", v))
        if args.export:
            args.export.mkdir(parents=True, exist_ok=True)
            with (args.export / f"{v}.csv").open("xb") as f:
                f.write(data)
        print(f"PASS v={v} blocks={b} degree={r} pairs={pairs} digest=OK")


if __name__ == "__main__":
    main()
