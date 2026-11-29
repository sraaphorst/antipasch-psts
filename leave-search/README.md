# Maximal anti-Pasch PSTS(16)

This folder has a dedicated search for maximal anti-Pasch partial Steiner
triple systems on 16 points, and the resulting catalogue. There are exactly
**17,223** isomorphism classes. Each has 37 blocks.

The general generator in the parent folder handles v = 16 too, but would take
weeks. This search takes about 1 CPU-hour, because it starts from the leave,
which is forced.

| File | Contents |
| --- | --- |
| `ap16.c` | The exact-cover search, one process per case |
| `catalogue.py` | Builds the catalogue from `ap16` output, and checks a catalogue independently |
| `ap16-catalogue.txt` | The 17,223 designs |

## The method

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

## Results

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

## Reproducing the catalogue

Build with the main project (CMake target `ap16`) or on its own:

```sh
cc -O2 -std=c17 -o ap16 ap16.c
for c in 0 1 2 3; do
  ./ap16 $c print > sol$c.txt 2> log$c.txt &
done
wait
python3 catalogue.py build sol0.txt sol1.txt sol2.txt sol3.txt > ap16-catalogue.txt
python3 catalogue.py check ap16-catalogue.txt
```

The four cases ran for about 17, 15, 17 and 9 minutes on one core each.
The rebuilt catalogue is byte-for-byte identical to the one here.

## Checking the catalogue

`catalogue.py check` uses only the block lists. It does not trust the search.
For each design it checks:
- that the design is a PSTS(16) with 37 blocks and no Pasch configuration;
- that it is maximal, and that its leave is 6K₂ + K₁,₃;
- the case, the mitre count and |Aut|, recomputed and compared with the
  catalogue columns;
- that no two designs are isomorphic.

It takes about a minute and a half. CTest runs it as `leave_search_catalogue`.

## Catalogue format

After three comment lines, each line is

```
case |Aut| mitres b1 b2 … b37
```

Each block is three hexadecimal digits for its points, in increasing order. For
example, `0ad` is the block {0, 10, 13}.
