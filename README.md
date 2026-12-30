# Twenty-one Steiner systems with block size eight

Each file in [blocks](blocks) gives a collection of eight-element sets on the integers from 0 through `v-1`. Each pair of points occurs in exactly one set. The files contain 1,033,487 blocks in all. Each line is one block, with eight comma-separated decimal integers, no header and LF line endings.

These orders occur in R. J. R. Abel and M. Greig, *BIBDs with Small Block Size*, [Handbook of Combinatorial Designs, second edition](https://api.pageplace.de/preview/DT0400.9781420010541_A25103714/preview-9781420010541_A25103714.pdf#page=100), 2007, Tables 3.8 and 3.9, p. 73. We give existence certificates for ordinary designs. We make no claim about resolutions, priority or the remaining orders.

| Order and file | Blocks | Blocks per point | Construction |
| ---: | ---: | ---: | --- |
| [337](blocks/337.csv) | 2,022 | 48 | cyclic |
| [736](blocks/736.csv) | 9,660 | 105 | 13 groups of 56 |
| [785](blocks/785.csv) | 10,990 | 112 | 103 groups of 7 and one of 63 |
| [1065](blocks/1065.csv) | 20,235 | 152 | 19 groups of 56 |
| [1128](blocks/1128.csv) | 22,701 | 161 | 10 groups of 112 |
| [1177](blocks/1177.csv) | 24,717 | 168 | 151 groups of 7 and one of 119 |
| [1233](blocks/1233.csv) | 27,126 | 176 | 25 groups of 49 |
| [1240](blocks/1240.csv) | 27,435 | 177 | 169 groups of 7 and one of 56 |
| [1296](blocks/1296.csv) | 29,970 | 185 | 23 groups of 56 |
| [1345](blocks/1345.csv) | 32,280 | 192 | 25 groups of 49 and one of 112 |
| [1401](blocks/1401.csv) | 35,025 | 200 | 25 groups of 56 |
| [1408](blocks/1408.csv) | 35,376 | 201 | 25 groups of 56 |
| [1457](blocks/1457.csv) | 37,882 | 208 | 199 groups of 7 and one of 63 |
| [1464](blocks/1464.csv) | 38,247 | 209 | 13 groups of 112 |
| [1513](blocks/1513.csv) | 40,851 | 216 | 27 groups of 56 |
| [1520](blocks/1520.csv) | 41,230 | 217 | 27 groups of 56 |
| [1569](blocks/1569.csv) | 43,932 | 224 | 28 groups of 56 |
| [1737](blocks/1737.csv) | 53,847 | 248 | 31 groups of 56 |
| [2241](blocks/2241.csv) | 89,640 | 320 | 10 groups of 224 |
| [3305](blocks/3305.csv) | 194,995 | 472 | 59 groups of 56 |
| [3473](blocks/3473.csv) | 215,326 | 496 | 463 groups of 7 and one of 231 |

## Reproduction

Run from this folder with Python 3.10 or later. Only the standard library is needed.

```sh
python -I -S verify.py --check-dir blocks
python -I -S verify.py
python -I -S verify.py --export out
```

The first command checks all twenty-one supplied files directly. The second reconstructs and checks all twenty-one systems using [seeds.json](seeds.json) alone as data. The third also writes a fresh set of CSV files, refusing to overwrite an existing file. Append orders such as `337 1240 2241` to restrict the systems tested. Each command also checks the finite certificates for the general construction below.

The additions at [785](#the-order-785), [1233 and 1345](#the-orders-1233-and-1345), [1128 and 1177](#the-orders-1128-and-1177), [1569](#the-order-1569) and [2241](#the-order-2241) also keep their standalone certificates and programs below.

Expect one line for the 56 forward quotients, fourteen field checks and one line per requested system. Every check must print `PASS` and the program must exit with status zero. The last line of a complete run reads

```text
PASS v=3473 blocks=215326 degree=496 pairs=6029128 digest=OK
```

The incidence test requires exactly `v(v-1)/56` blocks, eight distinct in-range integer labels per block, degree `(v-1)/7` at every point, and exactly one occurrence of each of the `v(v-1)/2` unordered pairs. SHA-256 digests in the JSON additionally check the exact ordering of the data after normalizing line endings. Reordering a valid system changes its digest. To check the mathematical conditions alone, call `check(v, blocks)` in [verify.py](verify.py) with a sequence of integer lists.

## An 8-GDD of type 56^q

For every prime power `q >= 19` congruent to 3 modulo 4, there are blocks of eight on q groups of size 56 such that each pair in different groups occurs exactly once and pairs within a group never occur.

Use the 56 affine maps on the field with eight elements, composing from right to left. Label the map `z -> X^b z + a` by `8b+a` with `0 <= b < 7`, writing a as a bit polynomial modulo `X^3+X+1`. On the product of this group with the additive field of order q, group points by field coordinate. In two lists of eight points (u,x), keep the quotient `u_i u_j^(-1)` for each ordered pair in one list with `x_i-x_j` a nonzero square. Require distinct field coordinates within each list and all 56 quotients once among the kept pairs.

Since -1 is a nonsquare, reversal gives all quotients once for the nonsquares as well. Multiply the field entries of each list by every nonzero square. The resulting q-1 rows give each ordered difference with nonzero field coordinate once. Take all common right translations `(u,x) -> (u h,x+c)`. Given any target pair from distinct groups, the difference selects a unique ordered pair of columns and the second target fixes the translation. This proves the pair condition.

For q below 128 split `labels` and the corresponding row of `small` into halves, pairing group and field entries by position. At q = 27 use base-three digits in ascending degree with `T^3=T+1`. All other small entries use prime fields. The program verifies each such row by the square test and full difference count.

For q at least 128 orient x toward y if x-y is a nonzero square. In any tournament on at least 2^(k-1) vertices there is a list of k vertices with all edges forward. This holds for one vertex. For k greater than one, some side of any vertex contains at least 2^(k-2) neighbours. Recurse on that side and put the vertex at the appropriate end. Take k = 8 and use the same forward list in both rows. The two group rows in `ordered` give all 56 quotients once for earlier over later positions, as checked directly by the program. This proves the general case without enumerating larger fields. There is no claim for q = 11 or other residues.

## From rows to the files

- `cyclic` contains two seeds modulo 337. Multiply by 1, 128 and 128 squared, then translate.
- The affine construction above gives the files for q = 23, 27 and 59. The files for 19 and 31 use the alternative additive construction `twist`. The entries `short` and `large` give three seeds each, developed by the powers specified in `uniform_rows`. For uniform groups of size h the output label is `h*c+u` with group coordinate u and field coordinate c. Fill with a common point or eight common points, keeping the shared block just once.
- `mixed` and `holes` give seven- and eight-entry rows on the product of the integers modulo seven with the field of order q. Each seven-entry row uses every first coordinate. Give its translates by (j,z) one extra point for each j, independent of z. Each such point meets every original point once. All extra points form one group. Adjoin one more common point to fill every group. At 1240 this gives a filling on 57 points for the group of size 56.
- The fillings on 57 and 64 points are planes. The fillings on 120 and 232 points are obtained by intersecting affine lines with Denniston type arcs (see [T. Maes, Section 2.1](https://hdl.handle.net/1854/LU-4337015)). The program constructs them directly and checks every pair of each completed system.

## The order 785

[ORDER785.md](ORDER785.md) is the full certificate. It gives nine rows of seven and two rows of eight on the product of the integers modulo 7 and modulo 103, the map `(x,y) -> (2x,46y)` of order three, the count of the 714 ordered differences and the proof. The same rows are in [seed785.txt](seed785.txt). Developed as in the `mixed` construction above, they give an 8-GDD of type 7^103 63^1. A common point and the affine plane of order eight on the remaining 64 points complete the system.

```sh
python -I -S build785.py
```

This rebuilds the system from seed785.txt, checks the differences, every block and every pair, and prints the SHA-256 of [blocks/785.csv](blocks/785.csv), which is `8876012cf603ed2174c99e50ce773035bd70d89b57e0048239f6e3e8e00a9436`. Every line must print `PASS`, including

```text
PASS 785 blocks=10990 degree=112 pairs=307720
```

Append `--export new.csv` to write the file again. The order 785 is `t = 14` in Table 3.8 of the Handbook chapter cited above.

## The orders 1233 and 1345

The certificates for [1233](ORDER1233.md) and [1345](ORDER1345.md) use 25 groups of 49 points. A map of order six acts on the rows of [seed1233.txt](seed1233.txt) and [seed1345.txt](seed1345.txt). In each case the resulting rows account for all 1,176 ordered differences between groups. For 1345 the shorter rows also supply a group of 112 points. All groups are filled using the same eight extra points, keeping the shared block once.

```sh
python -I -S build1233.py
python -I -S build1345.py
```

Each program checks the construction and all pairs and prints the SHA-256 of the reconstructed file. Compare it with the digest in the certificate. Append `--export new.csv` to either command to write its blocks to an unused path. The orders correspond to `t = 22` and `t = 24` in Table 3.8.

## The orders 1128 and 1177

[ORDER1128.md](ORDER1128.md) gives an 8-GDD of type 112^10. Its points are the pairs of an element of a noncommutative group of order 112 and an element of the field of order nine, together with 112 appended points. Six seeds in [seed1128.txt](seed1128.txt) are developed by a map of order four into sixteen rows of seven and four rows of eight, which account for all 896 quotients between different field coordinates. The blocks are the right translates of these rows, and right translation is essential. The ten groups are filled with the 120-point arc design on the same eight extra points, keeping the shared block once.

[ORDER1177.md](ORDER1177.md) has the same form as the certificate for 785. Seventeen rows of seven and two rows of eight on the product of the integers modulo 7 and modulo 151 are given in [seed1177.txt](seed1177.txt), with the map `(x,y) -> (2x,32y)` of order three. They account for all 1,050 ordered differences and give an 8-GDD of type 7^151 119^1. A common point and the 120-point arc design complete the system.

```sh
python -I -S build1128.py
python -I -S build1177.py
```

Each program checks the construction and all pairs and prints the SHA-256 of the reconstructed file, `eee7fdab3d94d06623efdc7e957a9aec115cb24bc4bb4b023d6c487f8d9ed8fc` for [blocks/1128.csv](blocks/1128.csv) and `909d8a28088fee33777e44949d74b80ce2d36e049022f2c9a0234742c0a33d19` for [blocks/1177.csv](blocks/1177.csv). Append `--export new.csv` to either command to write its blocks to an unused path. The orders correspond to `t = 20` in Table 3.9 and `t = 21` in Table 3.8.

## The order 1569

[ORDER1569.md](ORDER1569.md) gives five [seeds](seed1569.txt) on the direct product of the quaternion group of order eight, two cyclic groups of order two and two of order seven. Two commuting maps of order three generate 27 base blocks from the seeds. Right translation gives 42,336 blocks covering every pair between different groups exactly once. Each of the 28 groups of size 56 takes a projective plane of order seven with one shared extra point. This is the case `t = 28` in Table 3.8.

```sh
python -I -S build1569.py
```

The standalone program checks the 1,512 ordered right quotients, the group divisible design, the plane and the complete design. It reports the SHA-256 `5c151104dacdcc304f26b14d5328eb1d0042e2be1f004626f317411ecbbf28be` of [blocks/1569.csv](blocks/1569.csv). Append `--export new.csv` to reproduce the file at an unused path.

## The order 2241

[ORDER2241.md](ORDER2241.md) gives an 8-GDD of type 224^10. Its finite points are the pairs of an element of a noncommutative group of order 224 and a vector in F_3^2, together with 224 appended points. Four seven-entry seeds and five eight-entry seeds are developed under a quaternion action into thirty-two rows of seven and eight rows of eight, which account for all 1,792 ordered differences with nonzero vector coordinate. The crossing blocks are the right translates of these rows, and right translation and the sign on the appended labels are essential. All ten groups of 224 are filled through one common point with the first S(2,8,225) difference family over Z_5^2 x Z_9 of Ivan Hetman ([arXiv:2509.10673v4](https://arxiv.org/pdf/2509.10673v4#page=2), p. 2), giving 89,640 blocks on 2,241 points.

```sh
python -I -S build2241.py
```

This checks the group law, the 1,792 ordered differences, the intermediate 8-GDD of type 224^10, Hetman's 225-point filling, every pair of the completed 2241-point design and eight damaged copies of each Steiner system, and prints the SHA-256 `564799bb758377a8cc0ef52da7ca51015fa714af83122a59b306d7b635ca7587` of [blocks/2241.csv](blocks/2241.csv). Append `--export new.csv` to write the file to an unused path. The order corresponds to `t = 40` in Table 3.8.

## Credit

Christopher Nelson, Multitude Observatory - Multipass AI LLC, [ORCID 0009-0008-1359-2574](https://orcid.org/0009-0008-1359-2574), set up the automated system. AI models produced the mathematics, data and code. GPT-6.3 Astra found eleven designs and the general construction. Gemini 4 Neon checked them and found the designs at 337, 1240 and 1464. Claude Fable 5.2 checked those three, and then all fourteen and the general construction together. GPT-6.3 Astra found the design at 785 and Claude Fable 5.2 checked it. Gemini 4 Neon found the designs at 1233 and 1345. GPT-6.3 Astra independently rebuilt and checked both. GPT-6.3 Astra found the design at 1128, and designed and ran the search that found the design at 1177, for which Gemini 4 Neon assembled the certificate. Claude Fable 5.2 independently rebuilt and checked both from the written certificates. GPT-6.3 Astra found the 8-GDD of type 224^10 and assembled the 2241-point design using Ivan Hetman's S(2,8,225) filling. Gemini 4 Neon independently rebuilt and checked 2241 and all twenty designs together with the general construction from the written descriptions. Gemini 4 Neon found the design at 1569. GPT-6.3 Astra independently rebuilt it from the written description and checked every pair. These are model checks. The mathematics has no claim of human review or formal certification.
