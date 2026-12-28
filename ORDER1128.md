# A Steiner system on 1,128 points with block size eight

An ordinary 2-(1128,8,1) design exists. This is $t=20$ in Table 3.9 of
R. J. R. Abel and M. Greig, BIBDs with Small Block Size, *Handbook of
Combinatorial Designs*, second edition (2007), p. 73.
We construct an 8-GDD of type $112^{10}$ and then fill the ten groups
using the same eight additional points.

## Six seeds

Write an element of $H$ as $(b,e,z)$ with $b$ modulo seven, $e$ a bit
and $z$ a three-bit integer. Its number is $b+7e+14z$ with $0\le b<7$.
Write $\oplus$ for bitwise exclusive or. The group law, in written order, is
\[
 (b,e,z)(c,f,u)=(b+(-1)^e c,\ e\oplus f,\ z\oplus u\oplus ef).
\]
Here $ef$ affects the low bit only. The sign action respects addition modulo
two. The last coordinate is associative by bilinearity of the extra term
$ef$ over the binary field. The identity is $(0,0,0)$ and the inverse is
$((-1)^{e+1}b,e,z\oplus e)$. This group is noncommutative.

Use $F=\mathbb F_3[X]/(X^2+1)$ with $w=1+X$. Number $w^i$ by $i$
for $0\le i<8$ and zero by 8. In coefficient order $(1,X)$ this list is

    (1,0) (1,1) (0,2) (1,2) (2,0) (2,2) (0,1) (2,1) (0,0)

On $H\times(F,+)$ take $T(h,y)=(\alpha(h),w^2 y)$, where
\[
 \alpha(b,e,z)=(b,e,z\oplus\lfloor z/2\rfloor\oplus 4e).
\]
Indeed $z\mapsto z\oplus\lfloor z/2\rfloor$ is binary linear and fixes
the low bit vector, so the product is preserved. On the four bits
$(e,z_2,z_1,z_0)$ the transformation adds each bit to its right neighbour
simultaneously, and has order four.

The following four rows give pairs of **numbers** $(h,y)$ in these conventions.
Use each row followed by its images under $T,T^2,T^3$ in that order.

    (0,8) (50,1) (23,3)  (101,6) (74,7) (61,4) (6,0)
    (0,8) (22,1) (37,5)  (52,0)  (46,6) (19,3) (104,4)
    (0,8) (1,1)  (93,5)  (87,3)  (18,4) (96,7) (90,6)
    (0,8) (85,0) (107,3) (52,4)  (60,7) (54,1) (76,5)

The last two rows give just the $H$ numbers at field indices 0 through 7.
Use each row followed only by its image under $T$.

    0 31 81 98 0 31 95 84
    0 54 94 10 14 12 66 52

These are the six lines of `seed1128.txt`, with punctuation omitted.
The last two seeds have $T^2$ images equal to right translates.
A direct finite check that suffices without using those symmetries is to
list $(h k^{-1},y-v)$ for all ordered pairs of distinct positions
$(h,y),(k,v)$ in each of the resulting twenty rows.
There are $16\cdot42+4\cdot56=896$ entries. Each element of
$H\times F^\times$ occurs once. The accompanying program checks the full
multiset equality.

## Development

A finite point $(h,y)$ has label $112i+h$ with $i$ the field index of $y$
and $h$ written as its number. Take every **right** translate of each row,
replacing its entries by $(h s,y+\delta)$ for $s=(c,f,u)\in H$ and
$\delta\in F$. In the seven-entry rows, numbered $r=0,\ldots,15$ in
generation order, append the point
\[
 1008+7r+\bigl((-1)^f c\bmod 7\bigr).
\]

The nine fibres and the 112 appended points form ten groups of size 112.
Every ordered pair in different finite fibres occurs exactly once, since
right translation preserves the displayed quotient and field difference,
and the image of one point determines the translation. No pair inside a
fibre occurs.

For a fixed appended point, fix its row $r$ and write $j=(-1)^f c$ modulo
seven. The product of a row entry $(b,e,z)$ and $s$ has first two coordinates
$b+(-1)^{e+f}j$ and $e\oplus f$. Thus for a prescribed finite point with
first two coordinates $B,E$ in $H$, the row entry must have
$b=B-(-1)^E j$. Each seven-entry row has each $b$ once. The chosen entry
then determines $s$ and $\delta$ uniquely. This proves the mixed pair
condition. No block contains two appended points.
The $20\cdot1008=20160$ blocks therefore give the asserted group divisible
design, with $564480$ cross pairs.

## The common block

In $\mathbb F_{16}=\mathbb F_2[t]/(t^4+t+1)$ use polynomial bit numbers
0 through 15. In the affine plane take the points $(x,y)$ for which
$t^3 x^2+xy+y^2$ has zero coefficient of $t^3$. Intersect with all lines
$y=mx+b$ and $x=b$. Direct enumeration gives 120 points and 255 nonempty
intersections, each of size eight. Since two points determine one line,
these cuts give a Steiner system. This is a Denniston maximal arc.

Order the points lexicographically by their bit numbers, moving the eight
points of $y=0$ to the end in their relative order. In each group numbered
$g=0,\ldots,9$, use labels $112g$ through $112g+111$ for the first 112
points. Use the same labels 1120 through 1127 for the last eight points
in all ten copies. Include their common block just once. Every within-group
pair and every pair from a group to the common points now occurs once,
as does each pair of common points. The total is
$20160+10\cdot254+1=22701$ blocks.

## Reproduction and limits

Run `python -I -S build1128.py` with Python 3.10 or later. The standard library
suffices. Append `--export blocks/1128.csv` to produce the block file. Its SHA-256 is
`eee7fdab3d94d06623efdc7e957a9aec115cb24bc4bb4b023d6c487f8d9ed8fc`. The program checks the group and automorphism, all relative
differences, all cross pairs, the arc and the completed design. It checks
degree 161 and all 635,628 pairs, and rejects seven damaged copies each
of the arc design and the final design.

The certificate proves finite existence only. It claims no priority,
classification, resolution or cyclic symmetry. The exact integer tests
are computations in Python without formal verification. The proof is
independent of the search and its completeness.
