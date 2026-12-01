# Maximal anti-Pasch PSTS(16), PSTS(17) and PSTS(18)

This folder has dedicated searches for maximal anti-Pasch partial Steiner
triple systems on 16, 17 and 18 points, and the resulting catalogues:

| v | Blocks | Leave | Classes | Search time |
| --- | --- | --- | --- | --- |
| 16 | 37 | 6K₂ + K₁,₃ | 17,223 | about 1 CPU-hour |
| 17 | 44 | C₄ | 921 | about 13 CPU-minutes |
| 18 | 48 | 9K₂ | 3,953,414 | about 3 hours on 16 cores |

The general generator in the parent folder handles these too, but v = 16
alone would take weeks. These searches are fast because they start from the
leave, which is forced in each case.

| File | Contents |
| --- | --- |
| `ap16.c`, `ap17.c`, `ap18.c` | The exact-cover searches, one process per case |
| `catalogue.py`, `catalogue17.py`, `catalogue18.c` | Build each catalogue from the search output, and check a catalogue independently |
| `nauty-check18.sh` | Check the v = 18 catalogue with nauty (non-isomorphism and \|Aut\|) |
| `ap16-catalogue.txt`, `ap17-catalogue.txt` | The 17,223 and 921 designs |
| `ap18-small-cases.txt` | The 57 designs of v = 18 cases 1 and 2 (the full catalogue is too large for the repository) |

## v = 16

### The method

**The leave is forced.** A maximal anti-Pasch PSTS(16) has b = 37 blocks, so
its leave (the graph of uncovered pairs) has C(16,2) − 3·37 = 9 edges. Each
point lies on an odd number of leave edges, because 15 is odd and blocks
cover pairs at a point two at a time. Sixteen odd degrees summing to 18 force
the degree sequence 3, 1¹⁵. So the leave is a perfect matching on 12 points
plus a claw K₁,₃ with centre f. The centre lies in 6 blocks, and every
other point lies in 7.

**Fix the labelling.** The matching pairs are (2i, 2i+1) for i = 0, …, 5,
the claw leaves are 12, 13 and 14, and f = 15.

**Four cases.** The 6 blocks through f pair up the 12 matching points, giving
a second perfect matching M. Together with the leave's matching, M forms
alternating cycles, and the cycle type is an isomorphism invariant:

| Case | Cycle type | Group G = Stab(leave, M) | Classes |
| --- | --- | --- | --- |
| 0 | {6} | 72 | 11,742 |
| 1 | {4,2} | 192 | 3,325 |
| 2 | {3,3} | 432 | 2,007 |
| 3 | {2,2,2} | 2304 | 149 |

**The search.** For each case, `ap16` fixes the leave and the blocks through f.
It then covers the remaining pairs exactly, always branching on the
uncovered pair with the fewest candidate thirds (the exact-cover heuristic of
Knuth's Algorithm X). Any block that would complete a Pasch configuration is
rejected, using a pair-to-third table, in O(v) time.

**Isomorph rejection.** An isomorphism between two designs of the same case
maps the leave to itself and the blocks through f to themselves. So it lies in
G. A complete design is kept only if its 560-bit triangle bitset is
lexicographically least in its G-orbit. Its |Aut| is the number of elements of
G that fix it.

### Results

| \|Aut\| | 1 | 2 | 3 | 4 | 6 |
| --- | --- | --- | --- | --- | --- |
| Classes | 17,105 | 94 | 16 | 6 | 2 |

- **Labelled designs:** 359,017,638,819,840,000 = 16! × 17,159⅙.
- **Mitres:** between 5 and 33 per design, most often 18. No design is 5-sparse.
- **Burnside check:** in every case, the number of labelled solutions that
  `ap16` finds equals Σ |G|/|Aut| over that case's classes.
- **Cross-check:** every one of the 8,448 classes from an earlier, partial run
  of `antipasch_psts -b 37 -B 37 -r 6 -R 7 16` appears in the catalogue, with
  the same |Aut| and mitre count.

### Reproducing the catalogue

Build with the main project (CMake target `ap16`) or on its own:

```sh
cc -O2 -std=c23 -o ap16 ap16.c
for c in 0 1 2 3; do
  ./ap16 $c print > sol$c.txt 2> log$c.txt &
done
wait
python3 catalogue.py build sol0.txt sol1.txt sol2.txt sol3.txt > ap16-catalogue.txt
python3 catalogue.py check ap16-catalogue.txt
```

The four cases ran for about 17, 15, 17 and 9 minutes on one core each.
The rebuilt catalogue is byte-for-byte identical to the one here.

### Checking the catalogue

`catalogue.py check` uses only the block lists. It does not trust the search.
For each design it checks:
- that the design is a PSTS(16) with 37 blocks and no Pasch configuration;
- that it is maximal, and that its leave is 6K₂ + K₁,₃;
- the case, the mitre count and |Aut|, recomputed and compared with the
  catalogue columns;
- that no two designs are isomorphic.

It takes about a minute and a half. CTest runs it as `leave_search_catalogue`.

### Catalogue format

After three comment lines, each line is

```
case |Aut| mitres b1 b2 … b37
```

Each block is three hexadecimal digits for its points, in increasing order. For
example, `0ad` is the block {0, 10, 13}.

## v = 17

### The method

**The leave is forced.** D(17) = 44, so the leave has C(17,2) − 3·44 = 4
edges. Every point lies on 16 pairs, an even number, so every leave degree is
even. The only graph with 4 edges and all degrees even is a 4-cycle
a–b–c–d–a. So a, b, c and d lie in 7 blocks each, and the other 13 points in 8.

**Fix the labelling.** a, b, c, d = 0, 1, 2, 3. The diagonal pair ac is
covered, by a block written {0, 2, 4}. The other 12 points are 5, …, 16.

**Two matchings per diagonal.** The 6 further blocks through a pair up the
points 5, …, 16, and so do the 6 further blocks through c. The two matchings
share no edge, so together they form alternating cycles. An alternating
4-cycle u–v–v′–u′ would give the Pasch configuration
{a,u,v}, {a,u′,v′}, {c,u,u′}, {c,v,v′}. So each diagonal has type
**{6}** (one 12-cycle) or **{3,3}** (two 6-cycles). The same holds for bd.

**Cases.** Fixing ac's structure fixes 13 blocks: {0, 2, 4} and the 12
blocks of the two matchings. `ap17 0` fixes ac as {6}, and skips designs whose
bd diagonal is {3,3}. `ap17 1` fixes ac as {3,3}.

| Case | Diagonal types | Found by | Classes |
| --- | --- | --- | --- |
| A | {6}, {6} | `ap17 0` | 733 |
| B | {3,3}, {6} | `ap17 1` | 173 |
| C | {3,3}, {3,3} | `ap17 1` | 15 |

**Isomorph rejection.** An isomorphism preserves the leave, but in cases A
and C it can swap the two diagonals, so no single fixed group works. For each
complete design, `ap17` lists every relabelling onto the standard fixed
structure: choose a diagonal of the fixed type, orient both diagonals, and
line up the cycles (12 ways for {6}, 72 for {3,3}). That is at most 576
relabellings. The design is kept if its triangle bitset is the least image.
|Aut| is the number of relabellings that send it to itself.

### Results

| \|Aut\| | 1 | 2 | 4 |
| --- | --- | --- | --- |
| Classes | 898 | 21 | 2 |

- **Labelled designs:** 323,319,872,139,264,000 = 17! × 909.
- **Mitres:** between 12 and 39 per design (2 designs have 12). No design is
  5-sparse.
- **Burnside check:** in both runs, the number of labelled solutions equals
  the sum of (relabellings ÷ |Aut|) over the classes kept.
- **Consistency between the runs:** the 8,160 solutions that `ap17 0` skips
  (bd of type {3,3}) equal Σ 48/|Aut| over case B, as found by `ap17 1`.
- **Independent check:** a separate test with networkx (VF2) recomputed |Aut|
  for all 921 designs and confirmed that no two are isomorphic.

### Reproducing the catalogue

```sh
cc -O2 -std=c23 -o ap17 ap17.c
./ap17 0 print > sol0.txt 2> log0.txt &
./ap17 1 print > sol1.txt 2> log1.txt &
wait
python3 catalogue17.py build sol0.txt sol1.txt > ap17-catalogue.txt
python3 catalogue17.py check ap17-catalogue.txt
```

Each run takes about 6½ minutes on one core. The check takes a few seconds,
and CTest runs it as `leave_search_catalogue_17`.

### Catalogue format

As for v = 16: three comment lines, then one line per class,
`case |Aut| mitres b1 … b44`. The case is 0, 1 or 2 for A, B or C. Points are
written as the digits 0–9 and the letters a–g, so `g` is the point 16.

## v = 18

### The method

**The leave is forced.** D(18) = 48, so the leave has C(18,2) − 3·48 = 9
edges. Every point lies on 17 pairs, an odd number, so every leave degree is
odd, hence at least 1. Eighteen degrees of at least 1 add up to 2·9 = 18, so
each is exactly 1: the leave is a perfect matching **9K₂**, and every point
lies in 8 blocks.

**Two matchings per leave edge.** For a leave edge pq, the 8 blocks through p
pair up the other 16 points, and so do the 8 blocks through q. As for v = 17,
an alternating 4-cycle would give a Pasch configuration, so the alternating
cycles have lengths (in edges of each matching) from {8}, {5,3} or {4,4}.
These are **types 0, 1 and 2**.

**Cases.** The case of a design is the least type over its 9 leave edges.
`ap18 t` fixes the leave edge 01 with type t (16 blocks), and skips designs
with a leave edge of smaller type.

| Case | Least type | \|G\| | L representatives | Classes |
| --- | --- | --- | --- | --- |
| 0 | {8} | 32 | 21,994 | 3,953,357 |
| 1 | {5,3} | 120 | 6,030 | 53 |
| 2 | {4,4} | 256 | 3,137 | 4 |

**Splitting the search.** The other 8 leave edges form a perfect matching L
on the 16 points 2–17. G is the group of the fixed structure (the edge 01 and
its two matchings). `ap18` takes L only up to G, keeping the least L in each
G-orbit, and covers the remaining 32 blocks exactly for each one. The L
representatives are numbered, so `ap18 t jobs job` runs one share of them.

**Isomorph rejection.** For each complete design, `ap18` lists every
relabelling that sends a leave edge of type t to 01 and its cycles to the
standard ones. It only counts images whose L is a representative. The design
is kept if its triangle bitset is the least such image. |Aut| is the number of
relabellings that send it to itself.

### Results

| \|Aut\| | 1 | 2 | 3 | 4 | 6 | 8 | 9 | 12 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Classes | 3,952,749 | 202 | 441 | 8 | 5 | 1 | 6 | 2 |

- **Classes:** 3,953,414.
- **Labelled designs:** 25,308,588,327,288,634,368,000 = 18! × 94,872,019 / 24.
- **Mitres:** between 0 and 72 per design.
- **Exactly one design is 5-sparse** (no Pasch configurations and no
  mitres). It is in case 1 and has |Aut| = 9. In `ap18-small-cases.txt` it
  is the only line with mitre count 0:

  ```
  1 9 0 023 045 067 089 0ab 0cd 0ef 0gh 12b 134 156 178 19a 1ch 1de 1fg 24f 25h
  27a 28e 29d 2cg 35d 36f 379 38b 3ah 3eg 46a 47g 48d 4bh 4ce 57e 58g 59b 5ac 68c
  69g 6be 6dh 7bc 7fh 8af 9cf 9eh adg bdf
  ```
- **Burnside check:** for each case, the number of labelled solutions equals
  the sum of (relabellings ÷ |Aut|) over the classes kept: 26,558,949, 437
  and 288.
- **Independent checks:** `catalogue18 check` re-verifies every design from
  its blocks (PSTS(18), no Pasch configuration, leave 9K₂, case, mitres).
  `nauty-check18.sh` uses nauty on the point–block incidence graphs: it finds
  3,953,414 isomorphism classes and the same |Aut| for every design.

### Reproducing the catalogue

```sh
cc -O2 -std=c23 -o ap18 ap18.c
cc -O2 -std=c23 -o catalogue18 catalogue18.c
for t in 0 1 2; do
    for j in $(seq 0 15); do
        ./ap18 $t 16 $j print > sol_t${t}_j${j}.txt 2> log_t${t}_j${j}.txt &
    done
    wait
done
{ echo "# Maximal anti-Pasch PSTS(18): 3953414 isomorphism classes, b = 48."
  echo "# Leave: 9K2. Columns: case (0 = {8}, 1 = {5,3}, 2 = {4,4}) |Aut| mitres blocks"
  for t in 0 1 2; do cat sol_t${t}_j*.txt | ./catalogue18 build $t; done; } > ap18-catalogue.txt
./catalogue18 check < ap18-catalogue.txt
sh nauty-check18.sh ap18-catalogue.txt 8
```

The search took about 3 hours on an M5 MacBook Pro with 16 jobs. The full
catalogue is about 790 MB, so it is not in this repository. Only the 57 designs
of cases 1 and 2 are, in `ap18-small-cases.txt`; CTest checks them as
`leave_search_catalogue_18`. The nauty check needs nauty's `labelg` and
`countg` (`brew install nauty`) and takes a few hours on 8 cores.

### Catalogue format

Two comment lines, then one line per class, `case |Aut| mitres b1 … b48`.
Points are written as the digits 0–9 and the letters a–h, so `h` is the
point 17.
