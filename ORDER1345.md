# A Steiner system S(2,8,1345)

**Claim.** An ordinary 2-(1345,8,1) design exists. This is $t = 24$ in Table 3.8 of R. J. R. Abel and M. Greig, BIBDs with Small Block Size, *Handbook of Combinatorial Designs*, second edition (2007), p. 73. The construction first yields an 8-GDD of type $49^{25}\,112^1$ on 1,337 points, then adjoins eight shared points filled by $\mathrm{PG}(2,7)$ on each $49+8$ group and the Denniston maximal-arc $S(2,8,120)$ on $112+8$. No resolution, cyclicity, or priority is asserted.

## Certificate

Work in the additive group $G = (\mathbb{Z}_7 \times \mathbb{Z}_7) \times \mathbb{F}_{25}$ of order $49 \cdot 25 = 1{,}225$, where $\mathbb{F}_{25} = \mathbb{F}_5[u]/(u^2 - 2)$ with elements written $(y_0, y_1) = y_0 + y_1 u$ ($y_0, y_1 \in \mathbb{Z}_5$) and multiplication
$$(a_0, a_1)(b_0, b_1) = \bigl((a_0 b_0 + 2 a_1 b_1) \bmod 5,\; (a_0 b_1 + a_1 b_0) \bmod 5\bigr).$$
Let $w_6 = (3, 2) \in \mathbb{F}_{25}^*$. Direct calculation gives $w_6^2 = (2, 2)$ and $w_6^3 = (4, 0) = -1$, so $w_6$ has multiplicative order 6. Define the group automorphism $\Psi \colon G \to G$ of order 6 by
$$\Psi\bigl((x_0, x_1),\, y\bigr) = \bigl((2 x_0 \bmod 7,\; 2 x_1 \bmod 7),\; w_6 y\bigr).$$
Note that $\Psi^2((x_0, x_1), y) = ((4x_0, 4x_1), w_6^2 y)$ has order 3, and $\Psi^3((x_0, x_1), y) = ((x_0, x_1), -y)$ fixes the $\mathbb{Z}_7^2$ coordinate and negates the $\mathbb{F}_{25}$ coordinate. Since scalar multiplication by $2$ preserves every 1-dimensional subspace (order-7 subgroup) $L < \mathbb{Z}_7^2$, $\Psi$ preserves every line subgroup $L$ and permutes its 7 cosets.

Two seeds give **9 base 8-rows**.

1. **Half-orbit seed $B_{\mathrm{half}}$** (8 points, invariant under $\Psi^3$, giving 3 rows $B_{\mathrm{half}}, \Psi(B_{\mathrm{half}}), \Psi^2(B_{\mathrm{half}})$): take $\{(x, y), (x, -y)\}$ for the four pairs
   $$((0,0),(1,0)),\quad ((4,4),(1,2)),\quad ((2,6),(1,1)),\quad ((1,4),(3,4)).$$
2. **Full-orbit seed $B_{\mathrm{full}}$** (8 points, giving 6 rows $\Psi^e(B_{\mathrm{full}})$ for $e = 0, \dots, 5$):
   $$((0,0),(0,0)),\; ((1,0),(2,1)),\; ((0,5),(4,1)),\; ((2,1),(4,4)),\; ((2,4),(1,3)),\; ((2,6),(4,3)),\; ((5,5),(0,2)),\; ((6,6),(0,3)).$$

Form **16 base 7-rows**, each paired with an order-7 subgroup $L = \langle e_2 \rangle < \mathbb{Z}_7^2$ whose 7 cosets it traverses once each:

3. **Full-orbit 7-row $R_0$** for $L = \langle (1,0) \rangle$ (6 rows $\Psi^e(R_0)$ for $e = 0, \dots, 5$):
   $$((0,0),(0,0)),\; ((0,1),(0,2)),\; ((2,2),(4,4)),\; ((6,3),(2,0)),\; ((2,4),(3,4)),\; ((6,5),(0,4)),\; ((0,6),(1,0)).$$
4. **Full-orbit 7-row $R_1$** for $L = \langle (0,1) \rangle$ (6 rows $\Psi^e(R_1)$ for $e = 0, \dots, 5$):
   $$((0,0),(0,0)),\; ((1,2),(2,2)),\; ((2,2),(1,4)),\; ((3,0),(1,1)),\; ((4,3),(0,2)),\; ((5,3),(0,1)),\; ((6,2),(1,2)).$$
5. **Short-orbit 7-row $F_0$** for $L = \langle (1,2) \rangle$ (invariant under $\Psi^2$, giving 2 rows $F_0, \Psi(F_0)$):
   $$((0,0),(0,0)),\; ((4,2),(2,1)),\; ((2,1),(3,1)),\; ((1,4),(0,3)),\; ((4,4),(3,2)),\; ((2,2),(4,0)),\; ((1,1),(3,3)).$$
6. **Short-orbit 7-row $F_1$** for $L = \langle (1,2) \rangle$ (invariant under $\Psi^2$, giving 2 rows $F_1, \Psi(F_1)$):
   $$((0,0),(0,0)),\; ((0,1),(2,3)),\; ((0,4),(1,0)),\; ((0,2),(2,2)),\; ((6,1),(3,0)),\; ((3,4),(1,1)),\; ((5,2),(1,4)).$$

The same coordinates appear in `seed1345.txt`. Number the 7-rows in the order of their seeds above, with increasing exponent within each orbit.

**Finite difference check.** Across the 9 base 8-rows and 16 base 7-rows there are $9 \cdot 56 + 16 \cdot 42 = 504 + 672 = 1{,}176$ ordered differences $(x_i - x_j, y_i - y_j)$ ($i \neq j$). Direct enumeration confirms that these 1,176 ordered differences cover $(\mathbb{Z}_7 \times \mathbb{Z}_7) \times (\mathbb{F}_{25} \setminus \{0\})$ exactly once each, with no difference having $y_i - y_j = (0,0)$. Moreover, each of the 16 base 7-rows has its 7 first coordinates in the 7 distinct cosets of its paired subgroup $L < \mathbb{Z}_7^2$.

## Development and proof

Number the 1,225 finite points $((x_0, x_1), (y_0, y_1)) \in G$ by $49(5 y_0 + y_1) + (7 x_0 + x_1) \in \{0, \dots, 1224\}$, partitioning them into 25 groups of size 49 indexed by $y \in \mathbb{F}_{25}$. Add 112 infinite points $1225, \dots, 1336$ forming one group of size 112.

- **Blocks from the 9 base 8-rows ($9 \cdot 1{,}225 = 11{,}025$ blocks):** translate each base 8-row by every $(s_x, s_y) \in G$.
- **Blocks from the 16 base 7-rows ($16 \cdot 1{,}225 = 19{,}600$ blocks):** for the $r$-th base 7-row $(L_r, R_r)$ ($0 \le r < 16$) with generator $e_2$ and complementary basis vector $e_1 = (1,0)$ if $e_2 = (0,1)$ else $(0,1)$, the 7 cosets of $L_r$ in $\mathbb{Z}_7^2$ are $c e_1 + L_r$ ($c = 0, \dots, 6$). For each $c \in \{0, \dots, 6\}$, attach the infinite point $1225 + 7r + c$ to all $7 \cdot 25 = 175$ translates of $R_r$ by $(c e_1 + t e_2, s_y)$ ($t \in \mathbb{Z}_7$, $s_y \in \mathbb{F}_{25}$).

**Proof of the 8-GDD of type $49^{25}\,112^1$.**
1. *Finite pairs across distinct $y$-groups:* every ordered pair of points $(p_1, p_2)$ with $y(p_1) \neq y(p_2)$ has difference $p_1 - p_2 \in \mathbb{Z}_7^2 \times \mathbb{F}_{25}^*$, which occurs in a unique ordered pair of a unique base row by the finite difference check, hence in a unique translate of that base row. No pair inside a single $y$-group occurs because $y_i - y_j \neq 0$ everywhere.
2. *Mixed pairs between a finite point and an infinite point:* fix an infinite point $1225 + 7r + c$ (fixing $r$ and $c$) and any finite point $(x, y) \in G$. Since $R_r$ traverses the 7 cosets of $L_r$ once each, shifting $R_r$ by $c e_1$ still traverses the 7 cosets of $L_r$ once each. Thus $(x, y)$ selects a unique point $(x^*, y^*) \in R_r$ in the same $L_r$-coset as $x - c e_1$, which uniquely determines $t \in \mathbb{Z}_7$ with $x^* + c e_1 + t e_2 = x$, and then uniquely determines $s_y = y - y^* \in \mathbb{F}_{25}$. Hence every infinite point meets every finite point in exactly one block.
3. *Pairs of infinite points:* each block contains at most one infinite point, so no two infinite points meet.

Thus these 30,625 blocks form an 8-GDD of type $49^{25}\,112^1$.

**Filling to $S(2,8,1345)$.** Adjoin eight shared points $1337, \dots, 1344$.
- For each of the 25 finite groups $\{49y, \dots, 49y+48\}$ together with $\{1337, \dots, 1344\}$ (57 points), place $\mathrm{PG}(2,7)$ so that $\{1337, \dots, 1344\}$ is the line at infinity, emitting the 56 remaining lines ($25 \cdot 56 = 1{,}400$ blocks).
- On the infinite group $\{1225, \dots, 1336\}$ together with $\{1337, \dots, 1344\}$ (120 points), place the Denniston maximal-arc $S(2,8,120)$ over $\mathbb{F}_{16} = \mathbb{F}_2[X]/(X^4+X+1)$ (affine points $(x,y)$ with $X^3 x^2 + xy + y^2 \in \mathrm{span}_{\mathbb{F}_2}\{1,X,X^2\}$, intersected with affine lines), relabeled so its first block (the secant $y=0$) maps to $\{1337, \dots, 1344\}$, emitting all 255 blocks (including the shared 8-block once).

Every pair inside a finite group, inside the infinite group, between any group and the 8 shared points, and inside the 8 shared points is covered exactly once, and every cross-group pair is covered once by the GDD. The block count is $30{,}625 + 1{,}400 + 255 = 32{,}280$.

## Reproduction

Run `python -I -S build1345.py` with `seed1345.txt` alongside it (Python 3.10+, standard library only). It tests $\mathrm{PG}(2,7)$ and Denniston $S(2,8,120)$ with six negative controls each, checks all 1,176 ordered relative differences, develops all 32,280 blocks, verifies block sizes, point degrees, and all 903,840 unordered pairs directly, and refuses six damaged copies of the 1,345-point design. Append `--export blocks/1345.csv` to write the CSV (eight comma-separated decimal labels per line, LF endings).

- 32,280 blocks, point degree 192, 903,840 unordered pairs each covered once.
- SHA-256 of the exported CSV (`blocks/1345.csv`): `ae46c801625547e9bd165bf435609f8f505f507e6ecd6bc29c722a9295d5db8e`.

## Limitations

This certificate establishes existence of one ordinary 2-(1345,8,1) Steiner system and one intermediate 8-GDD of type $49^{25}\,112^1$ only. It makes no claim about resolvability, cyclicity, nonexistence, priority, or other open orders. The checks use exact integer arithmetic in Python. No formal proof or human review is claimed.
