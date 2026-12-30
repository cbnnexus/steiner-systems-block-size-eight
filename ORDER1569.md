# A Steiner system with block size eight on 1,569 points

**Claim.** An ordinary 2-(1569,8,1) design exists. This is the case $t = 28$ ($56t + 1 = 1569$) in R. J. R. Abel and M. Greig, BIBDs with small block size, *Handbook of Combinatorial Designs*, second edition (2007), Section II.3.1, Table 3.8, p. 73. We construct an explicit 8-GDD of type $56^{28}$ by right translation of 27 base blocks on a non-abelian group $G$ of order 1,568 with a normal subgroup $H$ of order 56 containing all involutions of $G$, and fill each of the 28 groups with the projective plane $\mathrm{PG}(2, 7)$ through one common point.

## The group and a subgroup of nine automorphisms

Let $G = (Q_8 \times C_2^2) \times \mathbb{Z}_7^2$ of order $8 \cdot 4 \cdot 7 \cdot 7 = 1{,}568$. Represent each element by a quadruple $(q, v, a, d)$ with:
- $q \in \{0, 1, 2, 3, 4, 5, 6, 7\}$ indexing the quaternion group $Q_8 = \{1, -1, i, -i, j, -j, k, -k\}$ in that order ($0 = 1$, $1 = -1$, $2 = i$, $3 = -i$, $4 = j$, $5 = -j$, $6 = k$, $7 = -k$, where $i^2 = j^2 = k^2 = ijk = -1$);
- $v \in \{0, 1, 2, 3\}$ indexing $C_2^2 = \mathbb{F}_2^2$ under bitwise XOR ($\oplus$);
- $a, d \in \{0, 1, 2, 3, 4, 5, 6\}$ in $\mathbb{Z}_7$ under addition modulo $7$.

Number $(q, v, a, d)$ by the integer
$$
\operatorname{enc}(q, v, a, d) = ((4q + v) \cdot 7 + a) \cdot 7 + d \in \{0, \dots, 1567\}.
$$
The group product is coordinatewise:
$$
(q_1, v_1, a_1, d_1)(q_2, v_2, a_2, d_2) = (q_1 q_2,\; v_1 \oplus v_2,\; (a_1 + a_2) \bmod 7,\; (d_1 + d_2) \bmod 7).
$$
Let
$$
H = \{ (q, v, a, d) \in G : q \in \{0, 1\} \text{ and } d = 0 \} \cong C_2^3 \times \mathbb{Z}_7.
$$
Because $Z(Q_8) = \{0, 1\}$ is central in $Q_8$ and $C_2^2 \times \mathbb{Z}_7^2$ is abelian, $H$ is a normal subgroup of $G$ of order $56$ and index $28$. Its 28 cosets are indexed by
$$
c(q, v, a, d) = 7\lfloor q/2 \rfloor + d \in \{0, \dots, 27\},
$$
each of size $56$. Every element $(q, v, a, d) \in G$ satisfies $(q, v, a, d)^2 = (q^2, 0, 2a \bmod 7, 2d \bmod 7)$, so every involution of $G$ has $q \in \{0, 1\}$ and $a = d = 0$, hence lies inside $H$; there are zero involutions in $G \setminus H$.

Define the order-3 automorphism $\alpha_Q$ of $Q_8$ cycling $i \mapsto j \mapsto k \mapsto i$ and fixing $\pm 1$, i.e., image list $(0, 1, 4, 5, 6, 7, 2, 3)$ on $\{0, \dots, 7\}$, and the order-3 automorphism $\alpha_V$ of $C_2^2$ cycling $1 \mapsto 2 \mapsto 3 \mapsto 1$ and fixing $0$, i.e., image list $(0, 2, 3, 1)$ on $\{0, 1, 2, 3\}$. Define two commuting automorphisms $g_1, g_2$ of $G$ of order $3$, both preserving $H$:
$$
g_1(q, v, a, d) = (\alpha_Q(q),\; \alpha_V(v),\; 2a \bmod 7,\; d),
$$
$$
g_2(q, v, a, d) = (q,\; \alpha_V(v),\; 4a \bmod 7,\; 2d \bmod 7).
$$
Together $g_1$ and $g_2$ generate $K = C_3 \times C_3 = \{ g_1^i \circ g_2^j : i, j \in \{0, 1, 2\} \}$ of order $9$.

## Five seeds and 27 base blocks

Start from the five 8-element subsets of $\{0, \dots, 1567\}$ below (also stored in `seed1569.txt`):

    s0:  0   1  497  945 1253  779 1066 1493
    s1:  0 197  444  885 1326  630 1015 1393
    s2:  0 392  221  232  240  682  713  775
    B1:  0  10  344  542 1019 1038 1391 1512
    B2:  0  50  122  236  582  986 1143 1334

- The sets $s_0$ and $s_1$ are fixed setwise by $g_1$; take their 3 images $g_2^j(s_0)$ ($j = 0, 1, 2$) and $g_2^j(s_1)$ ($j = 0, 1, 2$).
- The set $s_2$ is fixed setwise by $g_2$; take its 3 images $g_1^i(s_2)$ ($i = 0, 1, 2$).
- For each of $B_1$ and $B_2$, take all 9 images $(g_1^i \circ g_2^j)(B)$ with outer $i \in \{0, 1, 2\}$ and inner $j \in \{0, 1, 2\}$.

This produces $3 + 3 + 3 + 9 + 9 = 27$ base blocks of size 8. Each base block has 8 points in 8 distinct cosets of $H$. Forming all ordered right quotients $u v^{-1}$ ($u \neq v$) across the 27 base blocks gives $27 \cdot 56 = 1{,}512$ elements, covering $G \setminus H$ exactly once each. (Because $Q_8$ is non-abelian, right quotients and right translation are essential: the left quotients $v^{-1} u$ cover fewer than 1,512 distinct elements.)

## Development and filling

**Intermediate 8-GDD of type $56^{28}$.** For each of the 27 base blocks $B$ (in generation order above) and each translating element $s \in \{0, \dots, 1567\}$, emit the right translate $\{ x \cdot s : x \in B \}$. Since $H$ is normal in $G$ and $(u s)(v s)^{-1} = u v^{-1}$:
- every unordered pair of elements $\{x, y\} \subset G$ in distinct cosets of $H$ has $x y^{-1} \in G \setminus H$, which equals $u v^{-1}$ for a unique ordered pair $(u, v)$ in a unique base block $B$, determining the unique right translate $s = v^{-1} y$ placing $u s = x$ and $v s = y$;
- no pair within the same coset of $H$ appears in any block, since $u v^{-1} \notin H$ for all distinct $u, v \in B$.

Thus these $27 \cdot 1{,}568 = 42{,}336$ blocks form an 8-GDD of type $56^{28}$ on $\{0, \dots, 1567\}$, with point degree $216$ and all $\binom{28}{2} \cdot 56^2 = 1{,}185{,}408$ cross-group pairs covered once.

**Filling to $S(2, 8, 1569)$.** Adjoin one common point `1568`. Take the 57 projective points of $\mathrm{PG}(2, 7)$ over $\mathbb{F}_7$ in the order $(1, a, b)$ ($0 \le a, b < 7$, $b$ fastest), $(0, 1, c)$ ($0 \le c < 7$), $(0, 0, 1)$, and the 57 lines $\{ p : \ell \cdot p \equiv 0 \pmod 7 \}$ for $\ell$ in the same order. For each coset $c = 0, \dots, 27$, list its 56 elements in ascending integer order, append `1568` as point 57, and place the 57 lines of $\mathrm{PG}(2, 7)$ on those 57 points ($28 \cdot 57 = 1{,}596$ blocks).

Every within-group pair and every pair involving `1568` occurs in a unique $\mathrm{PG}(2, 7)$ block, while every cross-group pair occurs in a unique GDD block. Total blocks: $42{,}336 + 1{,}596 = 43{,}932$, point degree $224$, covering all $\binom{1569}{2} = 1{,}230{,}096$ unordered pairs exactly once.

## Reproduction and limits

Run `python -I -S build1569.py` (Python 3.10+, standard library only) with `seed1569.txt` beside it. Append `--export new.csv` with an unused path to write the 43,932 comma-separated decimal lines (LF endings, no header). The program verifies all group and automorphism axioms, all 1,512 ordered right quotients, two algebraic negative controls (left quotients and a mutated seed), the 42,336-block 8-GDD of type $56^{28}$, the $\mathrm{PG}(2, 7)$ ingredient with four negative controls, the complete 43,932-block $S(2, 8, 1569)$, and eight damaged copies of the final design.

- 43,932 blocks, point degree 224, 1,230,096 unordered pairs each covered once, simple (no repeated blocks).
- SHA-256 of `blocks/1569.csv`: `5c151104dacdcc304f26b14d5328eb1d0042e2be1f004626f317411ecbbf28be`.

**Limitations.** This construction proves existence at one order. Right translation matters for these seeds. The action on base blocks need not preserve the choices of fillings. The verification uses exact integer arithmetic in Python and does not require assumptions about search completeness. We make no claim of priority, classification, cyclicity or formal verification.
