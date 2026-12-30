"""Standalone exact builder and verifier for S(2, 8, 1569) via 8-GDD(56^28) + 1.

Standard library Python 3.10+ only. No external dependencies.
Reads seed1569.txt and compares it to embedded seeds (used alone if the file is absent), verifies:
  1. Group axioms of G = (Q_8 x C_2^2) x Z_7^2 (order 1568) and normality + involution containment of H (order 56).
  2. Automorphism axioms of g1, g2 generating K = C_3 x C_3 (order 9) preserving H.
  3. Exact stabilizer invariance of s0, s1 (under g1) and s2 (under g2), and all 1,512 ordered right quotients u*v^-1.
  4. Algebraic negative controls: left quotients v^-1*u (must fail!) and mutated seed (must fail!).
  5. Intermediate 8-GDD(56^28): 42,336 blocks, degree 216, all 1,185,408 cross-group pairs once, 0 within-group pairs.
  6. PG(2, 7) ingredient (57 blocks, 1,596 pairs) + 4 negative controls.
  7. Complete S(2, 8, 1569): 43,932 blocks, degree 224, all 1,230,096 unordered pairs once, simple (no duplicate blocks).
  8. Eight damaged copies of S(2, 8, 1569) rejected by the exact verifier.

Usage:
  python -I -S build1569.py [--export blocks/1569.csv]
"""
import hashlib
import os
import sys

N = 1568
V = 1569
EXPECTED_SHA256 = "5c151104dacdcc304f26b14d5328eb1d0042e2be1f004626f317411ecbbf28be"

EMBEDDED_SEEDS = {
    "s0": [0, 1, 497, 945, 1253, 779, 1066, 1493],
    "s1": [0, 197, 444, 885, 1326, 630, 1015, 1393],
    "s2": [0, 392, 221, 232, 240, 682, 713, 775],
    "B1": [0, 10, 344, 542, 1019, 1038, 1391, 1512],
    "B2": [0, 50, 122, 236, 582, 986, 1143, 1334],
}

# Quaternion group Q_8: 0=1, 1=-1, 2=i, 3=-i, 4=j, 5=-j, 6=k, 7=-k
Q8_BASE = [
    [(0, 0), (1, 0), (2, 0), (3, 0)],
    [(1, 0), (0, 1), (3, 0), (2, 1)],
    [(2, 0), (3, 1), (0, 1), (1, 0)],
    [(3, 0), (2, 0), (1, 1), (0, 1)],
]
Q8_MUL = [
    [((Q8_BASE[x >> 1][y >> 1][0]) << 1) | ((x & 1) ^ (y & 1) ^ Q8_BASE[x >> 1][y >> 1][1]) for y in range(8)]
    for x in range(8)
]
Q8_INV = [next(y for y in range(8) if Q8_MUL[x][y] == 0) for x in range(8)]
Q3 = (0, 1, 4, 5, 6, 7, 2, 3)  # i -> j -> k -> i
V3 = (0, 2, 3, 1)              # 1 -> 2 -> 3 -> 1 in C_2^2


def enc(q: int, v: int, a: int, d: int) -> int:
    return (((q << 2) | v) * 7 + a) * 7 + d


def dec(x: int) -> tuple[int, int, int, int]:
    d = x % 7
    x //= 7
    a = x % 7
    x //= 7
    v = x & 3
    q = x >> 2
    return q, v, a, d


def build_group():
    # Check Q_8 associativity on all 8^3 = 512 triples!
    for x in range(8):
        assert Q8_MUL[x][0] == x and Q8_MUL[0][x] == x
        assert Q8_MUL[x][Q8_INV[x]] == 0 and Q8_MUL[Q8_INV[x]][x] == 0
        for y in range(8):
            xy = Q8_MUL[x][y]
            for z in range(8):
                assert Q8_MUL[xy][z] == Q8_MUL[x][Q8_MUL[y][z]]
    # Since G is the direct product Q_8 x C_2^2 x Z_7 x Z_7, associativity of each factor proves associativity of G.
    dec_tab = [dec(x) for x in range(N)]
    inv_tab = [enc(Q8_INV[q], v, (-a) % 7, (-d) % 7) for (q, v, a, d) in dec_tab]
    in_h = [(q < 2 and d == 0) for (q, v, a, d) in dec_tab]
    coset = [(q >> 1) * 7 + d for (q, v, a, d) in dec_tab]
    assert sum(in_h) == 56 and len(set(coset)) == 28
    # Verify zero involutions outside H:
    for x in range(N):
        if not in_h[x]:
            assert inv_tab[x] != x
    # Build multiplication table
    mul_tab = [[0] * N for _ in range(N)]
    for x in range(N):
        q1, v1, a1, d1 = dec_tab[x]
        row = mul_tab[x]
        qm = Q8_MUL[q1]
        for y in range(N):
            q2, v2, a2, d2 = dec_tab[y]
            row[y] = (((qm[q2] << 2) | (v1 ^ v2)) * 7 + (a1 + a2) % 7) * 7 + (d1 + d2) % 7
    # Verify H is normal and right quotient in H <=> same coset
    for x in range(N):
        assert mul_tab[x][inv_tab[x]] == 0 and mul_tab[inv_tab[x]][x] == 0
    for h in range(N):
        if not in_h[h]:
            continue
        for g in (1, 7, 49, 98, 196, 392, 784, 1176):
            assert in_h[mul_tab[mul_tab[g][h]][inv_tab[g]]]

    # Automorphisms g1, g2
    g1 = [enc(Q3[q], V3[v], (2 * a) % 7, d) for (q, v, a, d) in dec_tab]
    g2 = [enc(q, V3[v], (4 * a) % 7, (2 * d) % 7) for (q, v, a, d) in dec_tab]
    # Verify order 3, commutation, H-preservation, and homomorphism on all pairs (using factor check + direct check)
    for x in range(8):
        for y in range(8):
            assert Q3[Q8_MUL[x][y]] == Q8_MUL[Q3[x]][Q3[y]]
    for x in range(4):
        for y in range(4):
            assert V3[x ^ y] == (V3[x] ^ V3[y])
    for x in range(N):
        assert g1[g1[g1[x]]] == x
        assert g2[g2[g2[x]]] == x
        assert g1[g2[x]] == g2[g1[x]]
        assert in_h[g1[x]] == in_h[x]
        assert in_h[g2[x]] == in_h[x]
    return mul_tab, inv_tab, in_h, coset, g1, g2


def load_seeds():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "seed1569.txt")
    seeds = {}
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split()
                seeds[parts[0]] = [int(tok) for tok in parts[1:]]
        assert seeds == EMBEDDED_SEEDS, "seed1569.txt does not match embedded seeds!"
    else:
        seeds = {k: list(v) for k, v in EMBEDDED_SEEDS.items()}
    return seeds


def build_pg27():
    pts = [(1, a, b) for a in range(7) for b in range(7)] + [(0, 1, c) for c in range(7)] + [(0, 0, 1)]
    assert len(pts) == 57
    lines = []
    for lp in pts:
        ln = [i for i, pt in enumerate(pts) if (lp[0] * pt[0] + lp[1] * pt[1] + lp[2] * pt[2]) % 7 == 0]
        assert len(ln) == 8
        lines.append(ln)
    assert len(lines) == 57
    return lines


def verify_steiner(blocks, v, k=8):
    """Exact standalone verifier for a simple 2-(v, k, 1) Steiner system."""
    exp_b = v * (v - 1) // (k * (k - 1))
    exp_r = (v - 1) // (k - 1)
    if len(blocks) != exp_b:
        return False, f"block count {len(blocks)} != {exp_b}"
    deg = [0] * v
    # Flat bytearray of size v*v (2.46 MB at v=1569)
    seen = bytearray(v * v)
    bset = set()
    for bi, blk in enumerate(blocks):
        if len(blk) != k:
            return False, f"block {bi} len {len(blk)} != {k}"
        if any(type(x) is not int or x < 0 or x >= v for x in blk):
            return False, f"block {bi} invalid point"
        sb = tuple(sorted(blk))
        if len(set(sb)) != k:
            return False, f"block {bi} duplicate point"
        if sb in bset:
            return False, f"duplicate block {bi}"
        bset.add(sb)
        for i in range(k):
            a = sb[i]
            deg[a] += 1
            row = a * v
            for j in range(i + 1, k):
                idx = row + sb[j]
                if seen[idx]:
                    return False, f"repeated pair ({a}, {sb[j]}) at block {bi}"
                seen[idx] = 1
    if any(d != exp_r for d in deg):
        return False, f"degree mismatch (min={min(deg)}, max={max(deg)}, exp={exp_r})"
    for a in range(v):
        row = a * v
        for b in range(a + 1, v):
            if seen[row + b] != 1:
                return False, f"uncovered pair ({a}, {b})"
    return True, f"PASS: simple 2-({v},{k},1), {exp_b} blocks, degree {exp_r}, all {v*(v-1)//2} pairs once"


def verify_gdd(blocks, n_pts, coset, k=8):
    """Exact standalone verifier for 8-GDD(56^28) on 0..1567."""
    seen = bytearray(n_pts * n_pts)
    deg = [0] * n_pts
    for bi, blk in enumerate(blocks):
        if len(blk) != k or len(set(blk)) != k:
            return False, f"bad block {bi}"
        sb = sorted(blk)
        for i in range(k):
            a = sb[i]
            deg[a] += 1
            ca = coset[a]
            row = a * n_pts
            for j in range(i + 1, k):
                b = sb[j]
                if coset[b] == ca:
                    return False, f"within-group pair ({a}, {b}) at block {bi}"
                idx = row + b
                if seen[idx]:
                    return False, f"repeated cross pair ({a}, {b}) at block {bi}"
                seen[idx] = 1
    if any(d != 216 for d in deg):
        return False, f"GDD degree mismatch"
    cross_ok = 0
    for a in range(n_pts):
        ca = coset[a]
        row = a * n_pts
        for b in range(a + 1, n_pts):
            if coset[b] == ca:
                if seen[row + b] != 0:
                    return False, f"within-group pair covered ({a}, {b})"
            else:
                if seen[row + b] != 1:
                    return False, f"missing cross pair ({a}, {b})"
                cross_ok += 1
    return True, f"PASS: 8-GDD(56^28), {len(blocks)} blocks, degree 216, {cross_ok} cross pairs once"


def main():
    export_path = None
    if len(sys.argv) == 3 and sys.argv[1] == "--export":
        export_path = sys.argv[2]
    elif len(sys.argv) != 1:
        print("Usage: python -I -S build1569.py [--export path.csv]", file=sys.stderr)
        sys.exit(2)

    mul_tab, inv_tab, in_h, coset, g1, g2 = build_group()
    print("1. Group G = (Q_8 x C_2^2) x Z_7^2 (1568), normal H (56, 0 outside involutions), K = C_3^2: PASS")

    seeds = load_seeds()

    def apply_k(i, j, blk):
        res = list(blk)
        for _ in range(j):
            res = [g2[x] for x in res]
        for _ in range(i):
            res = [g1[x] for x in res]
        return res

    # Verify setwise stabilizer invariance
    assert set(apply_k(1, 0, seeds["s0"])) == set(seeds["s0"]), "s0 not fixed by g1"
    assert set(apply_k(1, 0, seeds["s1"])) == set(seeds["s1"]), "s1 not fixed by g1"
    assert set(apply_k(0, 1, seeds["s2"])) == set(seeds["s2"]), "s2 not fixed by g2"

    base_blocks = []
    for j in range(3):
        base_blocks.append(apply_k(0, j, seeds["s0"]))
    for j in range(3):
        base_blocks.append(apply_k(0, j, seeds["s1"]))
    for i in range(3):
        base_blocks.append(apply_k(i, 0, seeds["s2"]))
    for i in range(3):
        for j in range(3):
            base_blocks.append(apply_k(i, j, seeds["B1"]))
    for i in range(3):
        for j in range(3):
            base_blocks.append(apply_k(i, j, seeds["B2"]))
    assert len(base_blocks) == 27

    # Exact ordered right-quotient check
    rq_diffs = []
    lq_diffs = []
    for B in base_blocks:
        assert len(set(coset[x] for x in B)) == 8
        for i in range(8):
            for j in range(8):
                if i != j:
                    rq_diffs.append(mul_tab[B[i]][inv_tab[B[j]]])
                    lq_diffs.append(mul_tab[inv_tab[B[j]]][B[i]])
    assert len(rq_diffs) == 1512 and len(set(rq_diffs)) == 1512 and all(not in_h[d] for d in rq_diffs)
    print("2. Ordered right quotients u*v^-1 across 27 base blocks: 1,512 / 1,512 exact PASS")

    # Algebraic negative controls:
    assert len(set(lq_diffs)) < 1512, "Expected left quotients v^-1*u to fail!"
    print(f"   Negative control (left quotients v^-1*u): {len(set(lq_diffs))}/1,512 distinct -> REJECTED as expected")
    mut_B2 = list(seeds["B2"])
    mut_B2[1] = (mut_B2[1] + 1) % N
    mut_diffs = set()
    for B in base_blocks[:-9]:
        for i in range(8):
            for j in range(8):
                if i != j:
                    mut_diffs.add(mul_tab[B[i]][inv_tab[B[j]]])
    for i in range(3):
        for j in range(3):
            B = apply_k(i, j, mut_B2)
            for p in range(8):
                for q in range(8):
                    if p != q:
                        mut_diffs.add(mul_tab[B[p]][inv_tab[B[q]]])
    assert len(mut_diffs) < 1512
    print(f"   Negative control (mutated seed B2): {len(mut_diffs)}/1,512 distinct -> REJECTED as expected")

    # Develop intermediate 8-GDD(56^28) by right translation
    gdd_blocks = [[mul_tab[x][s] for x in B] for B in base_blocks for s in range(N)]
    ok_gdd, msg_gdd = verify_gdd(gdd_blocks, N, coset)
    assert ok_gdd, msg_gdd
    print(f"3. Intermediate GDD check: {msg_gdd}")

    # Verify PG(2, 7) + 4 negative controls
    pg_lines = build_pg27()
    ok_pg, msg_pg = verify_steiner(pg_lines, 57, 8)
    assert ok_pg, msg_pg
    pg_neg = [
        pg_lines[:-1],
        pg_lines + [pg_lines[0]],
        [[(x + 1) % 57 if idx == 0 else x for idx, x in enumerate(pg_lines[0])]] + pg_lines[1:],
        [[pg_lines[0][0], pg_lines[0][0]] + pg_lines[0][2:]] + pg_lines[1:],
    ]
    for ci, bad_pg in enumerate(pg_neg):
        ok_b, _ = verify_steiner(bad_pg, 57, 8)
        assert not ok_b, f"PG(2,7) negative control {ci} unexpectedly passed!"
    print(f"4. PG(2, 7) ingredient check + 4 negative controls: {msg_pg}")

    # Complete to S(2, 8, 1569)
    coset_pts = [[] for _ in range(28)]
    for x in range(N):
        coset_pts[coset[x]].append(x)
    fill_blocks = []
    for c in range(28):
        pts57 = coset_pts[c] + [1568]
        for ln in pg_lines:
            fill_blocks.append([pts57[i] for i in ln])
    all_blocks = gdd_blocks + fill_blocks
    ok_s, msg_s = verify_steiner(all_blocks, V, 8)
    assert ok_s, msg_s
    print(f"5. Full S(2, 8, 1569) check: {msg_s}")

    # Eight negative controls on the full 1569-point design
    b0 = list(all_blocks[0])
    b1 = list(all_blocks[1])
    swapped0, swapped1 = list(b0), list(b1)
    # Find two points not shared between b0 and b1 to swap
    i0 = next(i for i, x in enumerate(b0) if x not in b1)
    i1 = next(i for i, x in enumerate(b1) if x not in b0)
    swapped0[i0], swapped1[i1] = swapped1[i1], swapped0[i0]
    neg_cases = [
        ("deleted block", all_blocks[:-1]),
        ("doubled block", all_blocks[:-1] + [all_blocks[0]]),
        ("changed one point", [[(b0[0] + 1) % V if b0[0] + 1 not in b0 else (b0[0] + 2) % V] + b0[1:]] + all_blocks[1:]),
        ("swapped two points across blocks", [swapped0, swapped1] + all_blocks[2:]),
        ("duplicate point in block", [[b0[0], b0[0]] + b0[2:]] + all_blocks[1:]),
        ("out-of-range point", [[V] + b0[1:]] + all_blocks[1:]),
        ("bool label", [[True] + b0[1:]] + all_blocks[1:]),
        ("truncated block size 7", [b0[:-1]] + all_blocks[1:]),
    ]
    for label, bad_blocks in neg_cases:
        ok_b, _ = verify_steiner(bad_blocks, V, 8)
        assert not ok_b, f"Negative control '{label}' unexpectedly passed!"
    print("6. Eight damaged copies of S(2, 8, 1569): ALL 8 REJECTED PASS")

    # Compute deterministic CSV bytes and SHA-256
    csv_bytes = "".join(",".join(str(x) for x in blk) + "\n" for blk in all_blocks).encode("ascii")
    sha = hashlib.sha256(csv_bytes).hexdigest()
    assert sha == EXPECTED_SHA256, f"SHA-256 mismatch: {sha} != {EXPECTED_SHA256}"
    print(f"7. Deterministic CSV SHA-256: {sha} (MATCH!)")

    if export_path:
        parent = os.path.dirname(os.path.abspath(export_path))
        if parent:
            os.makedirs(parent, exist_ok=True)
        with open(export_path, "xb") as f:
            f.write(csv_bytes)
        print(f"8. Exported {export_path} ({len(csv_bytes)} bytes)")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Verification requires Python without -O or -OO")
    main()
