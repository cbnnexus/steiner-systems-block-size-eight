# A Steiner system on 2,241 points

An ordinary 2-(2241,8,1) design exists. This is the case t = 40 in
R. J. R. Abel and M. Greig, BIBDs with small block size, Handbook of
Combinatorial Designs, second edition, Table 3.8, p. 73.
We give a group divisible design with ten groups of 224 and fill
the groups through one common point.

## The group and the nine vectors

Use elements $(b,e,z,u,v)$ of $H$ with coordinates modulo $7,2,4,2,2$,
respectively. Number the element by $32b+16e+4z+u+2v$.
The product in written order is

$$
(b,e,z,u,v)(c,f,w,s,t)=
(b+(-1)^e c,e+f,z+(-1)^e w+2ef,u+s,v+t).
$$

This is a group. The sign acts on both cyclic coordinates and fixes
the element 2 modulo 4. Associativity follows since the correction
$2ef$ is bilinear from the binary coordinates into that fixed subgroup.
The identity is zero and the inverse is
$((-1)^{e+1} b,e,(-1)^{e+1}z+2e,u,v)$.

Number the vectors of $V=\mathbb F_3^2$ from 0 through 8 as follows.

    (1,0) (0,1) (1,1) (2,1) (2,0) (0,2) (2,2) (1,2) (0,0)

On $H\times V$ use the following maps, each line giving its two components.

    I    (-b,e,z+2v,u+e,v)    (-y,x)
    J    ( b,e,z+2u,u,v+e)    (x+y,x-y)
    N    ( b,e,z,u,v)         (-x,-y)

Here the vector input is $(x,y)$. On $H$ the two nontrivial maps are
commuting involutions. The even increments in $z$ are additive and
unchanged by sign, so these maps preserve the product. On vectors,
$I^2=J^2=N$ and $JI=NIJ$. The eight simultaneous maps form a quaternion
group. Use the following order, with the rightmost map applied first.

    identity, I, J, IJ, N, NI, NJ, NIJ

## Nine seeds

Each of the four lines below lists seven pairs of numbers (element, vector).
Take all eight images of each line, in the order just given.

    (0,8) (52,0) (64,1) (108,6) (136,5) (174,3) (215,2)
    (0,8) (48,0) (78,3) (108,7) (131,6) (171,2) (209,4)
    (0,8) (48,3) (66,0) (124,5) (150,4) (181,6) (205,2)
    (0,8) (61,0) (80,1)  (97,6) (128,7) (178,2) (210,5)

The next five lines list only the element numbers, paired in order with
vector numbers 0 through 7. Take the indicated images only, with columns
in their original order.

    identity       0 195  12 207   8 203   4 199
    identity       0 193  15 198   0 193  15 198
    identity, I    0  24   6  21  11  19  13  30
    identity, J    0  27 183  77   1  26 182  76
    identity, I    0 137 151  52   2 139 149  54

For every ordered pair of different columns $(h,Y),(k,Z)$ of each
resulting row, form $(hk^{-1},Y-Z)$. Direct enumeration gives every
element of $H\times(V\setminus\{0\})$ once among the
$32\cdot42+8\cdot56=1792$ entries. Here 0 denotes the zero vector,
which has number 8. Each row of seven uses all seven values of $b$.

## Development

A finite point $(h,Y)$ has label $224i+h$ where $i$ is the vector number
and $h$ denotes the element number. For every row use every right
translate $(hS,Y+D)$ by $(S,D)\in H\times V$. For a seven-entry row
numbered $r$ from 0 to 31 in generation order, append the point

$$
2016+7r+((-1)^f c\bmod 7), \qquad S=(c,f,w,s,t).
$$

The nine fibres of the vector coordinate and the 224 appended points
are the ten groups. Right translation preserves the displayed
difference. Given two finite points in distinct fibres the difference
determines the ordered pair of columns uniquely. The second target
point determines the translation, which then places the first one too.

For fixed $r$ and $j=(-1)^f c$, a finite target with first two coordinates
$B,E$ can only use the column with $b=B-(-1)^E j$. That column determines
the translation, whose appended point is therefore the prescribed one.
This gives all mixed pairs once. No pair within a group occurs.
There are $40\cdot2016=80640$ blocks and 2,257,920 cross pairs.

## Filling

Use the first difference family on $\mathbb Z_5^2\times\mathbb Z_9$
of I. Hetman, [There exist Steiner systems S(2,8,225) and S(2,9,289)](https://arxiv.org/pdf/2509.10673v4#page=2),
p. 2. Each three-digit word stands for a triple.

    000 001 012 042 103 117 403 447
    000 002 146 227 245 315 337 416
    000 003 121 137 204 304 427 431
    000 004 021 031 213 238 328 343

Take all 225 coordinatewise translates of each line. Number $(a,b,c)$
by $45a+9b+c$. An exact count gives 900 blocks and all 25,200 pairs once.
For group $g=0,\ldots,9$ replace labels $x<224$ by $224g+x$ and
label 224 by the common point 2240. These ten copies supply precisely
the within-group pairs and all pairs with the common point.

## Reproduction and limits

Run `python -I -S build2241.py` with Python 3.10 or later. The program checks
the group law, the differences, every cross pair, the small design and
every pair of the completed design. It also rejects eight damaged copies
of each Steiner system. Append `--export 2241.csv` for the block file.
For the first 80,640 blocks run through rows in generation order,
then translations in increasing element number and then vector number.
The remaining blocks are in group order, then seed order, then
lexicographic order of the translating triple. Use decimal labels,
commas, no spaces and LF endings. The SHA-256 is
`564799bb758377a8cc0ef52da7ca51015fa714af83122a59b306d7b635ca7587`.

All 89,640 blocks have size eight, all degrees are 320 and all 2,509,920
pairs occur once. The claim is finite existence only. The checks use
Python integer computations and the construction needs no assumption
about the completeness of the search. No priority, resolution, symmetry
of the filled design or classification is claimed.

