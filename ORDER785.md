# A Steiner system S(2,8,785)

**Claim.** An ordinary 2-(785,8,1) design exists. This is t = 14 in Table 3.8 of R. J. R. Abel and M. Greig, BIBDs with small block size, Handbook of Combinatorial Designs, second edition (2007), p. 73. The construction also gives an 8-GDD of type 7^103 63^1 before the fillings. No resolution or priority is asserted.

## Certificate

Take the 721 points (x,y) in Z/7 times Z/103. All arithmetic below is in the indicated coordinates. Use the map T(x,y)=(2x,46y), of order three.

For each of the nine pairs (a,b) in the following list, form one row of length seven, with first coordinates in order 0 through 6 and second coordinates (0,a,46a,b,56a,56b,46b).

    (7,82)  (35,97)  (90,74)  (34,37)  (10,28)
    (15,83) (41,56)  (12,8)   (50,36)

These rows are fixed by T as sets. Add the two rows below, each followed by its images under T and T squared, to obtain six rows of length eight.

    (0,0) (0,1)  (0,22) (0,84)  (0,89) (1,48) (2,36) (3,41)
    (0,0) (0,23) (0,91) (0,101) (1,66) (1,99) (2,52) (3,21)

The same data are in seed785.txt. The first line is the multiplier 46. Each later line gives alternating x and y entries, first the nine short rows and then the two long seeds.

**Finite difference check.** Enumerate the ordered differences (x_i-x_j,y_i-y_j) within each of the fifteen rows for all i different from j. Their multiset contains each element of Z/7 times (Z/103 minus zero) exactly once. This takes 9 times 42 plus 6 times 56, or 714, differences. A short way to reproduce the calculation from the pairs and seeds is

    g = 46
    R = [list(enumerate([0,a,46*a,b,56*a,56*b,46*b])) for a,b in pairs]
    for B in seeds:
        for e in range(3):
            R.append([(2**e*x,g**e*y) for x,y in B])
    D = [((x-u)%7,(y-v)%103) for B in R for i,(x,y) in enumerate(B)
         for j,(u,v) in enumerate(B) if i != j]
    assert sorted(D) == [(x,y) for x in range(7) for y in range(1,103)]

## Development and proof

Number the finite points by 7y+x. Translate each row by every (j,z) in the product group. For the short row numbered t from 0 to 8, append the point 722+7t+j to its translate. This uses 63 extra points.

Every ordered pair of finite points with distinct y coordinates selects a unique ordered pair in the rows by the difference check, then a unique translate by matching the second point. Two different finite points of the same y coordinate never meet here. For a fixed extra point, t and j are fixed. The x coordinate of a finite point determines its unique column and the y coordinate then determines z. Two extra points never meet. This proves the group divisible design assertion, with one group of 63 extra points and 103 finite groups indexed by y.

Adjoin point 721. Add each group of seven finite points together with 721 as a block. On 721 through 784 take the affine plane over F_8. Use the polynomial X^3+X+1 with the constant coefficient in the least significant bit and number (u,v) by 721+8u+v. Use all lines u=b and v=mu+b. This covers every pair on these 64 points once. All pairs are now accounted for, so the blocks form the claimed Steiner system.

## Reproduction

Run `python -I -S build785.py` with seed785.txt alongside it. The program verifies the differences, develops all blocks, checks sizes and degrees, and counts each unordered pair directly. It also tests the affine plane and refuses six damaged copies of each design. Append `--export 785.csv` to write a new file, with eight comma-separated decimal labels per line, no header, and LF endings.

- 10,990 blocks = 15 times 721 plus 103 plus 72, point degree 112, 307,720 pairs.
- SHA-256 of that CSV in this ordering is `8876012cf603ed2174c99e50ce773035bd70d89b57e0048239f6e3e8e00a9436`.

The computational step is finite enumeration in ordinary integer arithmetic. There is no reliance on a statistical estimate or on the correctness of the search program. This certificate makes no assertion about other orders.
