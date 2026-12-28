# A Steiner system S(2,8,1177)

**Claim.** An ordinary 2-(1177,8,1) design exists. This is $t = 21$ in Table 3.8 of R. J. R. Abel and M. Greig, BIBDs with Small Block Size, *Handbook of Combinatorial Designs*, second edition (2007), p. 73. The construction first yields an 8-GDD of type $7^{151}\,119^1$ on 1,176 points, then adjoins one common point to complete every 7-group to a block of size 8 and fills the 120-point hole with the Denniston maximal-arc $S(2,8,120)$. No resolution, cyclicity, or priority is asserted.

## Certificate

Take the 1,057 finite points $(x, y) \in \mathbb{Z}_7 \times \mathbb{Z}_{151}$. Since $32^2 = 1024 \equiv 118 \pmod{151}$ and $32^3 \equiv 1 \pmod{151}$, the map
$$T(x, y) = (2x \bmod 7,\; 32y \bmod 151)$$
is a group automorphism of order 3 on $\mathbb{Z}_7 \times \mathbb{Z}_{151}$.

For each of the 17 pairs $(a, b)$ listed below, form one row of length 7 with first coordinates $0, 1, 2, 3, 4, 5, 6$ in order and second coordinates $(0, a, 32a, b, 118a, 118b, 32b) \bmod 151$:

    (80,52)   (22,117)  (37,140)  (65,111)  (14,29)   (77,71)
    (111,147) (69,137)  (4,16)    (60,118)  (51,83)   (12,109)
    (44,142)  (32,21)   (8,133)   (82,148)  (24,48)

Each of these 17 rows is fixed setwise by $T$ and has all seven distinct first coordinates in $\mathbb{Z}_7$.

Add the two rows of length 8 below, each followed by its images under $T$ and $T^2$, to obtain 6 rows of length 8:

    (0,0) (0,1)  (0,9)  (0,48) (0,67) (0,101) (1,142) (2,121)
    (0,0) (0,18) (0,42) (0,78) (0,99) (1,29)  (2,134) (3,110)

The same data appear in `seed1177.txt`: line 1 is the multiplier `32`, followed by 17 lines of alternating `x y` pairs for the 17 fixed 7-rows, followed by 2 lines of alternating `x y` pairs for the 2 long 8-row seeds.

**Finite difference check.** Enumerate all ordered differences $(x_i - x_j \bmod 7,\; y_i - y_j \bmod 151)$ ($i \neq j$) across these 23 base rows (17 rows of length 7 and 6 rows of length 8). There are $17 \cdot 42 + 6 \cdot 56 = 714 + 336 = 1{,}050$ ordered differences, and direct enumeration confirms they cover $\mathbb{Z}_7 \times (\mathbb{Z}_{151} \setminus \{0\})$ exactly once each, with no difference having $y_i - y_j \equiv 0 \pmod{151}$. A short check from the pairs and seeds is:

    g = 32
    R = [list(enumerate([0, a, 32*a%151, b, 118*a%151, 118*b%151, 32*b%151]))
         for a, b in pairs]
    for B in seeds:
        for e in range(3):
            R.append([(pow(2, e, 7)*x % 7, pow(g, e, 151)*y % 151) for x, y in B])
    D = [((x - u) % 7, (y - v) % 151) for B in R
         for i, (x, y) in enumerate(B) for j, (u, v) in enumerate(B) if i != j]
    assert sorted(D) == [(x, y) for x in range(7) for y in range(1, 151)]

## Development and proof

Number the 1,057 finite points $(x, y) \in \mathbb{Z}_7 \times \mathbb{Z}_{151}$ by $7y + x \in \{0, \dots, 1056\}$, partitioning them into 151 groups of size 7 indexed by $y \in \mathbb{Z}_{151}$. Add 119 infinite points $1058, \dots, 1176$ forming one group of size 119.

- **Blocks from the 17 fixed 7-rows ($17 \cdot 1{,}057 = 17{,}969$ blocks):** for the $t$-th fixed 7-row ($0 \le t < 17$) and every translate $(j, z) \in \mathbb{Z}_7 \times \mathbb{Z}_{151}$, form the shifted points $(x + j \bmod 7,\; y + z \bmod 151)$ and append the infinite point $1058 + 7t + j$.
- **Blocks from the 6 long 8-rows ($6 \cdot 1{,}057 = 6{,}342$ blocks):** translate each of the 6 rows of length 8 by every $(j, z) \in \mathbb{Z}_7 \times \mathbb{Z}_{151}$.

**Proof of the 8-GDD of type $7^{151}\,119^1$.**
1. *Finite pairs across distinct $y$-groups:* every ordered pair of finite points with distinct $y$-coordinates has difference in $\mathbb{Z}_7 \times (\mathbb{Z}_{151} \setminus \{0\})$, which occurs in a unique ordered pair of a unique base row by the finite difference check, hence in a unique translate of that row. No pair inside the same $y$-group occurs because $y_i - y_j \not\equiv 0 \pmod{151}$ in every base row.
2. *Mixed pairs between a finite point and an infinite point:* fixing an infinite point $1058 + 7t + j$ fixes $t$ and $j$. For any finite point $(x, y)$, the unique entry $(x^*, y^*)$ of the $t$-th fixed 7-row with $x^* \equiv x - j \pmod 7$ uniquely determines $z \equiv y - y^* \pmod{151}$. Thus every infinite point meets every finite point in exactly one block.
3. *Pairs of infinite points:* each block receives at most one infinite point, so no two infinite points meet.

Thus these 24,311 blocks form an 8-GDD of type $7^{151}\,119^1$ on 1,176 points.

**Filling to $S(2,8,1177)$.** Adjoin one common point $1057$.
- For each $y \in \{0, \dots, 150\}$, emit the block $\{7y, 7y+1, \dots, 7y+6, 1057\}$ ($151$ blocks).
- On the 120 points $1057, \dots, 1176$, place the Denniston maximal-arc $S(2,8,120)$ over $\mathbb{F}_{16} = \mathbb{F}_2[X]/(X^4 + X + 1)$: take the 120 affine points $(u, v) \in \mathbb{F}_{16}^2$ satisfying $X^3 u^2 + u v + v^2 \in \mathrm{span}_{\mathbb{F}_2}\{1, X, X^2\}$ (ordered lexicographically in polynomial bit representation $0, \dots, 15$), label them $1057, \dots, 1176$, and take all 255 nonempty intersections with affine lines $v = mu + b$ ($m, b \in \mathbb{F}_{16}$) and $u = b$ ($b \in \mathbb{F}_{16}$). Every such nonempty intersection has size 8 and every pair of points in $\{1057, \dots, 1176\}$ lies on a unique affine line, hence in a unique block.

All finite within-group pairs and pairs with 1057 are covered once by the 151 blocks, all pairs inside $\{1057, \dots, 1176\}$ are covered once by the 255 Denniston blocks, and all finite cross-group pairs and finite-to-infinite pairs are covered once by the 24,311 GDD blocks. Total blocks: $151 + 24{,}311 + 255 = 24{,}717$.

## Reproduction

Run `python -I -S build1177.py` with `seed1177.txt` alongside it (Python 3.10+, standard library only). It verifies Denniston $S(2,8,120)$ with six negative controls, checks multiplier order, $T$-invariance of all 17 short rows, and all 1,050 ordered relative differences, develops all 24,717 blocks, verifies block sizes, point degrees, and all 692,076 unordered pairs directly, and refuses six damaged copies of the 1,177-point design. Append `--export blocks/1177.csv` to write the CSV (eight comma-separated decimal labels per line, no header, LF endings).

- 24,717 blocks, point degree 168, 692,076 unordered pairs each covered once.
- SHA-256 of the exported CSV (`blocks/1177.csv`): `909d8a28088fee33777e44949d74b80ce2d36e049022f2c9a0234742c0a33d19`.
- Programs written separately from the description above reproduce the same set of blocks, and further exact pair counters accept the file.

## Limitations

This certificate establishes existence of one ordinary (unresolvable) 2-(1177,8,1) Steiner system and one intermediate 8-GDD of type $7^{151}\,119^1$ only. It makes no claim about resolvability, cyclicity, nonexistence, priority, or other open orders. The computational check is finite exact integer enumeration in CPython rather than a machine-checked formal proof; it does not depend on the correctness of the pruned search that produced the candidate. Novelty rests on checks of the live 2007 Handbook preview (Table 3.8, $t = 21$), arXiv (`math.CO`), Hexagon, GitHub, Koval and Hetman's `steiner22.html` table, and web search on 28 December 2026, which could miss very recent or unindexed work.
