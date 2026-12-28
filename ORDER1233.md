# A Steiner system S(2,8,1233)

**Claim.** An ordinary 2-(1233,8,1) design exists. This is $t = 22$ in Table 3.8 of R. J. R. Abel and M. Greig, BIBDs with Small Block Size, *Handbook of Combinatorial Designs*, second edition (2007), p. 73. The construction first yields an 8-GDD of type $49^{25}$ on 1,225 points, then adjoins eight shared points filled by $\mathrm{PG}(2,7)$ on each $49+8$ group sharing the 8-point line at infinity. No resolution, cyclicity, or priority is asserted.

## Certificate

Work in the additive group $G = (\mathbb{Z}_7 \times \mathbb{Z}_7) \times \mathbb{F}_{25}$ of order $49 \cdot 25 = 1{,}225$, where $\mathbb{F}_{25} = \mathbb{F}_5[u]/(u^2 - 2)$ with elements written $(y_0, y_1) = y_0 + y_1 u$ ($y_0, y_1 \in \mathbb{Z}_5$) and multiplication
$$(a_0, a_1)(b_0, b_1) = \bigl((a_0 b_0 + 2 a_1 b_1) \bmod 5,\; (a_0 b_1 + a_1 b_0) \bmod 5\bigr).$$
Let $w_6 = (3, 2) \in \mathbb{F}_{25}^*$. Direct calculation gives $w_6^2 = (2, 2)$ and $w_6^3 = (4, 0) = -1$, so $w_6$ has multiplicative order 6. Define the group automorphism $\Psi \colon G \to G$ of order 6 by
$$\Psi\bigl((x_0, x_1),\, y\bigr) = \bigl((2 x_0 \bmod 7,\; 2 x_1 \bmod 7),\; w_6 y\bigr).$$
Note that $\Psi^3((x_0, x_1), y) = ((x_0, x_1), -y)$ fixes the $\mathbb{Z}_7^2$ coordinate and negates the $\mathbb{F}_{25}$ coordinate.

Four seeds give **21 base 8-rows**.

1. **Half-orbit seed $B_{\mathrm{half}}$** (8 points, invariant under $\Psi^3$, giving 3 rows $B_{\mathrm{half}}, \Psi(B_{\mathrm{half}}), \Psi^2(B_{\mathrm{half}})$): take $\{(x, y), (x, -y)\}$ for the four pairs
   $$((0,0),(1,0)),\; ((4,5),(4,2)),\; ((3,6),(1,1)),\; ((2,2),(2,4)).$$
2. **Full-orbit seed $B_0$** (8 points, giving 6 rows $\Psi^e(B_0)$ for $e = 0, \dots, 5$):
   $$((0,0),(0,0)),\; ((3,3),(3,2)),\; ((2,4),(0,2)),\; ((2,0),(1,2)),\; ((2,2),(3,3)),\; ((4,0),(1,1)),\; ((0,3),(4,1)),\; ((5,6),(4,0)).$$
3. **Full-orbit seed $B_1$** (8 points, giving 6 rows $\Psi^e(B_1)$ for $e = 0, \dots, 5$):
   $$((0,0),(0,0)),\; ((1,1),(1,0)),\; ((0,1),(2,0)),\; ((2,3),(2,4)),\; ((2,6),(0,2)),\; ((3,6),(2,3)),\; ((6,3),(0,3)),\; ((6,4),(3,2)).$$
4. **Full-orbit seed $B_2$** (8 points, giving 6 rows $\Psi^e(B_2)$ for $e = 0, \dots, 5$):
   $$((0,0),(0,0)),\; ((1,4),(2,3)),\; ((0,4),(3,0)),\; ((0,6),(2,2)),\; ((4,1),(1,4)),\; ((4,6),(0,2)),\; ((5,1),(3,2)),\; ((5,4),(2,0)).$$

The same coordinates appear in `seed1233.txt`.

**Finite difference check.** Across the 21 base 8-rows there are $21 \cdot 56 = 1{,}176$ ordered differences $(x_i - x_j, y_i - y_j)$ ($i \neq j$). Direct enumeration confirms that these 1,176 ordered differences cover $(\mathbb{Z}_7 \times \mathbb{Z}_7) \times (\mathbb{F}_{25} \setminus \{0\})$ exactly once each, with no difference having $y_i - y_j = (0,0)$.

## Development and proof

Number the 1,225 finite points $((x_0, x_1), (y_0, y_1)) \in G$ by $49(5 y_0 + y_1) + (7 x_0 + x_1) \in \{0, \dots, 1224\}$, partitioning them into 25 groups of size 49 indexed by $y \in \mathbb{F}_{25}$.

- **Blocks of the 8-GDD of type $49^{25}$ ($21 \cdot 1{,}225 = 25{,}725$ blocks):** translate each of the 21 base 8-rows by every $(s_x, s_y) \in G$.

**Proof of the 8-GDD of type $49^{25}$.** Every ordered pair of distinct finite points $(p_1, p_2)$ in different $y$-groups has difference $p_1 - p_2 \in \mathbb{Z}_7^2 \times \mathbb{F}_{25}^*$, which occurs in a unique ordered pair of a unique base 8-row by the finite difference check, hence in a unique translate of that base 8-row. No pair inside a single $y$-group occurs because $y_i - y_j \neq (0,0)$ in every base row.

**Filling to $S(2,8,1233)$.** Adjoin eight shared points $1225, \dots, 1232$.
- For each of the 25 groups $\{49y, \dots, 49y+48\}$ together with $\{1225, \dots, 1232\}$ (57 points), place $\mathrm{PG}(2,7)$ so that $\{1225, \dots, 1232\}$ is the line at infinity, emitting the 56 affine lines ($25 \cdot 56 = 1{,}400$ blocks).
- Emit the shared infinity line $\{1225, \dots, 1232\}$ once ($1$ block).

Every pair inside a 49-group, between a 49-group and the 8 shared points, and inside the 8 shared points is covered exactly once, and every cross-group pair is covered once by the GDD. The block count is $25{,}725 + 1{,}400 + 1 = 27{,}126$.

## Reproduction

Run `python -I -S build1233.py` with `seed1233.txt` alongside it (Python 3.10+, standard library only). It tests $\mathrm{PG}(2,7)$ with six negative controls, checks all 1,176 ordered relative differences, develops all 27,126 blocks, verifies block sizes, point degrees, and all 759,528 unordered pairs directly, and refuses six damaged copies of the 1,233-point design. Append `--export blocks/1233.csv` to write the CSV (eight comma-separated decimal labels per line, LF endings).

- 27,126 blocks, point degree 176, 759,528 unordered pairs each covered once.
- SHA-256 of the exported CSV (`blocks/1233.csv`): `2a537d2d1f8286245966a86570b730a025387aa4e430560bd3891082f2201f0a`.

## Limitations

This certificate establishes existence of one ordinary 2-(1233,8,1) Steiner system and one intermediate 8-GDD of type $49^{25}$ only. It makes no claim about resolvability, cyclicity, nonexistence, priority, or other open orders. The checks use exact integer arithmetic in Python. No formal proof or human review is claimed.
