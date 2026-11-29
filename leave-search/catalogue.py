"""Build and independently check the catalogue of maximal anti-Pasch PSTS(16).

    python3 catalogue.py build sol0.txt sol1.txt sol2.txt sol3.txt > ap16-catalogue.txt
    python3 catalogue.py check ap16-catalogue.txt

`build` turns the output of `ap16 case print` for the four cases into the
catalogue: one line per isomorphism class, "case |Aut| mitres blocks".

`check` re-derives everything from the block lists alone. For each design it
checks that it is a PSTS(16) with 37 blocks, has no Pasch configuration, is
maximal, and has leave 6K2 + K1,3. It recomputes the case (from the cycle type
of the blocks through the claw centre), the mitre count and |Aut|. It also
checks that no two designs are isomorphic, and prints the totals. Any
isomorphism between two designs fixes the leave and the blocks through the
claw centre, so after relabelling to the standard leave it lies in the group G
of the case; |Aut| is then the number of g in G that fix the design.
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction
from math import factorial

V = 16
CASE_OF_CYCLES = {(6,): 0, (4, 2): 1, (3, 3): 2, (2, 2, 2): 3}
CASE_NAMES = ['{6}', '{4,2}', '{3,3}', '{2,2,2}']

# The blocks through f = 15 in each case, as a matching on 0..11 (as in ap16.c).
MATCHINGS = [
    [(1, 2), (3, 4), (5, 6), (7, 8), (9, 10), (11, 0)],
    [(1, 2), (3, 4), (5, 6), (7, 0), (9, 10), (11, 8)],
    [(1, 2), (3, 4), (5, 0), (7, 8), (9, 10), (11, 6)],
    [(1, 2), (3, 0), (5, 6), (7, 4), (9, 10), (11, 8)],
]
# First vertex of each alternating cycle in the standard labelling.
CYCLE_STARTS = [[0], [0, 8], [0, 6], [0, 4, 8]]

TRIANGLES = {frozenset(t): i for i, t in enumerate(itertools.combinations(range(V), 3))}


def parse_blocks(words):
    return [tuple(int(c, 16) for c in w) for w in words]


def third_table(blocks):
    """Map each ordered covered pair (x, y) to the third point of its block."""
    third = {}
    for block in blocks:
        for x, y in itertools.permutations(block, 2):
            assert (x, y) not in third, f'pair {x}{y} covered twice'
            third[(x, y)] = next(z for z in block if z not in (x, y))
    return third


def has_pasch(blocks, third):
    """A Pasch configuration: blocks abc, ade, bdg, ceg for some d, e, g."""
    for a, b, c in blocks:
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            for d in range(V):
                e = third.get((x, d))
                if e is None or d in (y, z):
                    continue
                g = third.get((y, d))
                if g is not None and g == third.get((z, e)):
                    return True
    return False


def count_mitres(blocks, third):
    """Mitres: three blocks through a point a, and two more blocks that each
    meet all three in a point other than a."""
    mitres = 0
    for a in range(V):
        through = [[v for v in block if v != a] for block in blocks if a in block]
        for p, q, r in itertools.combinations(through, 3):
            for y in q:
                for z in r:
                    if third.get((p[0], y)) == z:
                        y2 = q[1] if y == q[0] else q[0]
                        z2 = r[1] if z == r[0] else r[0]
                        if third.get((p[1], y2)) == z2:
                            mitres += 1
    return mitres


def group(case):
    """G = Stab(leave, M) on the standard labelling, as a list of permutations."""
    leave_mate = {x: x ^ 1 for x in range(12)}
    m_mate = {}
    for x, y in MATCHINGS[case]:
        m_mate[x], m_mate[y] = y, x
    perms = []

    def extend(i, perm, used):
        if i == 12:
            for claw in itertools.permutations((12, 13, 14)):
                perms.append(perm + list(claw) + [15])
            return
        for y in range(12):
            if y in used:
                continue
            if leave_mate[i] < i and perm[leave_mate[i]] != leave_mate[y]:
                continue
            if m_mate[i] < i and perm[m_mate[i]] != m_mate[y]:
                continue
            extend(i + 1, perm + [y], used | {y})

    extend(0, [], frozenset())
    return perms


def standardise(blocks):
    """Check the leave and relabel to the standard leave. Returns (case, blocks)."""
    covered = {frozenset(p) for block in blocks for p in itertools.combinations(block, 2)}
    leave = [p for p in itertools.combinations(range(V), 2) if frozenset(p) not in covered]
    degree = Counter(x for edge in leave for x in edge)
    assert sorted(degree[x] for x in range(V)) == [1] * 15 + [3], 'leave is not 6K2 + K1,3'
    f = next(x for x in range(V) if degree[x] == 3)
    claw = sorted(x for edge in leave if f in edge for x in edge if x != f)
    leave_mate = {}
    for x, y in leave:
        if f not in (x, y):
            leave_mate[x], leave_mate[y] = y, x
    m_mate = {}
    for block in blocks:
        if f in block:
            x, y = (v for v in block if v != f)
            m_mate[x], m_mate[y] = y, x
    seen, cycles = set(), []
    for start in sorted(leave_mate):
        if start in seen:
            continue
        cycle, u = [], start
        while True:
            w = leave_mate[u]
            cycle += [u, w]
            seen |= {u, w}
            u = m_mate[w]
            if u == start:
                break
        cycles.append(cycle)
    cycles.sort(key=len, reverse=True)
    case = CASE_OF_CYCLES[tuple(len(c) // 2 for c in cycles)]
    relabel = {f: 15, **{x: 12 + i for i, x in enumerate(claw)}}
    for cycle, first in zip(cycles, CYCLE_STARTS[case]):
        for i, x in enumerate(cycle):
            relabel[x] = first + i
    return case, [tuple(relabel[x] for x in block) for block in blocks]


def bitset(blocks):
    return sum(1 << TRIANGLES[frozenset(block)] for block in blocks)


def build(paths):
    print('# Maximal anti-Pasch PSTS(16): 17,223 isomorphism classes, b = 37.')
    print('# Leave: matching {2i,2i+1} + claw at f with leaves c,d,e.')
    print('# Columns: case (f-matching cycle type 0={6},1={4,2},2={3,3},3={2,2,2}) |Aut| mitres blocks')
    for case, path in enumerate(paths):
        for line in open(path):
            if not line.startswith('aut '):
                continue
            aut_text, block_text = line.split(':')
            blocks = sorted(tuple(sorted(b)) for b in parse_blocks(block_text.split()))
            mitres = count_mitres(blocks, third_table(blocks))
            words = ' '.join('%x%x%x' % b for b in blocks)
            print(f'{case} {int(aut_text.split()[1])} {mitres} {words}')


def check(path):
    groups = [group(case) for case in range(4)]
    assert [len(g) for g in groups] == [72, 192, 432, 2304]
    seen = [set() for _ in range(4)]
    cases, auts, mitre_counts = Counter(), Counter(), Counter()
    orbit_sizes = [0] * 4
    labelled = Fraction(0)
    for line in open(path):
        if line.startswith('#'):
            continue
        fields = line.split()
        case, aut, mitres = map(int, fields[:3])
        blocks = parse_blocks(fields[3:])
        assert len(blocks) == 37 and all(len(set(b)) == 3 for b in blocks), line
        third = third_table(blocks)
        assert not has_pasch(blocks, third), line
        # Maximal: no triple of uncovered pairs (the leave has no triangle).
        assert all(any(p in third for p in itertools.combinations(t, 2))
                   for t in itertools.combinations(range(V), 3)), line
        assert count_mitres(blocks, third) == mitres, line
        found_case, standard = standardise(blocks)
        assert found_case == case, line
        images = [bitset([tuple(g[x] for x in b) for b in standard]) for g in groups[case]]
        me = bitset(standard)
        assert images.count(me) == aut, line
        key = min(images)
        assert key not in seen[case], f'isomorphic designs: {line}'
        seen[case].add(key)
        cases[case] += 1
        auts[aut] += 1
        mitre_counts[mitres] += 1
        orbit_sizes[case] += len(groups[case]) // aut
        labelled += Fraction(factorial(V), aut)
    print('classes per case:', ', '.join(f'{CASE_NAMES[c]} {cases[c]}' for c in range(4)))
    print('total classes:', sum(cases.values()))
    print('|Aut| counts:', dict(sorted(auts.items())))
    print('mitre counts:', dict(sorted(mitre_counts.items())))
    print('labelled solutions per case (sum of |G|/|Aut|, compare with ap16):', orbit_sizes)
    print(f'labelled designs: {labelled} = 16! * {labelled / factorial(V)}')
    assert sum(cases.values()) == 17223
    print('all checks passed')


if __name__ == '__main__':
    if len(sys.argv) == 6 and sys.argv[1] == 'build':
        build(sys.argv[2:])
    elif len(sys.argv) == 3 and sys.argv[1] == 'check':
        check(sys.argv[2])
    else:
        sys.exit(__doc__)
