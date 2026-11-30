"""Build and independently check the catalogue of maximal anti-Pasch PSTS(17).

    python3 catalogue17.py build sol0.txt sol1.txt > ap17-catalogue.txt
    python3 catalogue17.py check ap17-catalogue.txt

`build` turns the output of `ap17 0 print` and `ap17 1 print` into the
catalogue: one line per isomorphism class, "case |Aut| mitres blocks", with
case 0 = A ({6},{6}), 1 = B ({3,3},{6}), 2 = C ({3,3},{3,3}).

`check` re-derives everything from the block lists alone, using only the
standard library. For each design it checks that it is a PSTS(17) with 44
blocks, has no Pasch configuration, and has a 4-cycle a-b-c-d as its leave.
It recomputes the types of the two diagonals ac and bd (the alternating
cycles of the matchings that the blocks through the two ends form on the 12
remaining points), the case, the mitre count and |Aut|, and checks that no
two designs are isomorphic.

Every isomorphism preserves the leave, so it maps diagonals to diagonals. A
canonical form is the least triangle bitset over all relabellings that send
a diagonal of the case's fixed type (the {3,3} one when there is a choice) to
the standard structure of ap17.c; |Aut| is the number of relabellings that
reach it.
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction
from math import factorial

V = 17
DIGITS = '0123456789abcdefg'
CASE_NAMES = ['A ({6},{6})', 'B ({3,3},{6})', 'C ({3,3},{3,3})']
TYPE_NAMES = ['{6}', '{3,3}']
TRIANGLES = {frozenset(t): i for i, t in enumerate(itertools.combinations(range(V), 3))}


def parse_blocks(words):
    return [tuple(DIGITS.index(c) for c in w) for w in words]


def third_table(blocks):
    """Map each ordered covered pair (x, y) to the third point of its block."""
    third = {}
    for block in blocks:
        for x, y in itertools.permutations(block, 2):
            assert (x, y) not in third, f'pair {x},{y} covered twice'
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


def leave_cycle(third):
    """The leave as a 4-cycle (a, b, c, d), checking that it is one."""
    leave = [p for p in itertools.combinations(range(V), 2) if (p[0], p[1]) not in third]
    assert len(leave) == 4, 'leave does not have 4 edges'
    nbrs = {}
    for x, y in leave:
        nbrs.setdefault(x, []).append(y)
        nbrs.setdefault(y, []).append(x)
    assert len(nbrs) == 4 and all(len(n) == 2 for n in nbrs.values()), 'leave is not a 4-cycle'
    a = min(nbrs)
    b, d = nbrs[a]
    c = next(v for v in nbrs[b] if v != a)
    assert sorted(nbrs[c]) == sorted((b, d)), 'leave is not a 4-cycle'
    return a, b, c, d


def diagonal(p, q, third, leave):
    """The third point x of the block through p, q, and the alternating cycles
    of p's and q's matchings on the other 12 points, each listed from a vertex
    and starting with an edge of p's matching. Returns (type, x, cycles)."""
    x = third[(p, q)]
    rest = sorted(set(range(V)) - set(leave) - {x})
    seen, cycles = set(), []
    for s in rest:
        if s in seen:
            continue
        cycle, u = [], s
        while True:
            w = third[(p, u)]
            cycle += [u, w]
            seen |= {u, w}
            u = third[(q, w)]
            if u == s:
                break
        cycles.append(cycle)
    lengths = sorted(len(c) for c in cycles)
    kind = {(12,): 0, (6, 6): 1}.get(tuple(lengths))
    assert kind is not None, f'diagonal cycle lengths {lengths}'
    return kind, x, cycles


def walks(cycle):
    """Every way to read a cycle from a vertex, starting with an edge of the
    first matching (forwards from an even position, backwards from an odd one)."""
    n = len(cycle)
    for start in range(0, n, 2):
        yield [cycle[(start + k) % n] for k in range(n)]
        yield [cycle[(start + 1 - k) % n] for k in range(n)]


def relabellings(p, q, r, s, third):
    """All relabellings sending p, q, r, s to 0, 2, 1, 3, the block through p, q
    to {0, 2, 4} and the cycles to the standard ones of ap17.c."""
    kind, x, cycles = diagonal(p, q, third, (p, q, r, s))
    base = {p: 0, q: 2, r: 1, s: 3, x: 4}
    if kind == 0:
        for walk in walks(cycles[0]):
            yield {**base, **{v: 5 + k for k, v in enumerate(walk)}}
    else:
        for first, second in ((cycles[0], cycles[1]), (cycles[1], cycles[0])):
            for w1 in walks(first):
                for w2 in walks(second):
                    yield {**base, **{v: 5 + k for k, v in enumerate(w1)},
                           **{v: 11 + k for k, v in enumerate(w2)}}


def bitset(blocks, perm):
    return sum(1 << TRIANGLES[frozenset(perm[v] for v in block)] for block in blocks)


def analyse(blocks):
    """Returns (case, |Aut|, canonical key) for a complete design."""
    third = third_table(blocks)
    a, b, c, d = leave_cycle(third)
    leave = (a, b, c, d)
    types = {(a, c): diagonal(a, c, third, leave)[0], (b, d): diagonal(b, d, third, leave)[0]}
    case = sum(types.values())       # 0, 1 or 2 diagonals of type {3,3}
    fixed = 0 if case == 0 else 1     # the type that ap17 fixes on ac
    images = []
    for (p, q), (r, s) in (((a, c), (b, d)), ((b, d), (a, c))):
        if types[(p, q)] != fixed:
            continue
        for pp, qq in ((p, q), (q, p)):
            for rr, ss in ((r, s), (s, r)):
                images += [bitset(blocks, perm) for perm in relabellings(pp, qq, rr, ss, third)]
    key = min(images)
    return case, images.count(key), key, third


def build(paths):
    print('# Maximal anti-Pasch PSTS(17): 921 isomorphism classes, b = 44.')
    print('# Leave: the 4-cycle 0-1-2-3-0; diagonals 02 and 13.')
    print('# Columns: case (0 = A {6},{6}; 1 = B {3,3},{6}; 2 = C {3,3},{3,3}) |Aut| mitres blocks')
    for fixed, path in enumerate(paths):
        for line in open(path):
            if not line.startswith('bd '):
                continue
            head, body = line.split(':')
            _, bd, _, aut = head.split()
            blocks = sorted(tuple(sorted(b)) for b in parse_blocks(body.split()))
            mitres = count_mitres(blocks, third_table(blocks))
            words = ' '.join(''.join(DIGITS[v] for v in b) for b in blocks)
            print(f'{fixed + int(bd)} {int(aut)} {mitres} {words}')


def check(path):
    seen = [set() for _ in range(3)]
    cases, auts, mitre_counts = Counter(), Counter(), Counter()
    labelled = Fraction(0)
    for line in open(path):
        if line.startswith('#'):
            continue
        fields = line.split()
        case, aut, mitres = map(int, fields[:3])
        blocks = parse_blocks(fields[3:])
        assert len(blocks) == 44 and all(len(set(b)) == 3 for b in blocks), line
        found_case, found_aut, key, third = analyse(blocks)
        assert not has_pasch(blocks, third), line
        assert count_mitres(blocks, third) == mitres, line
        assert found_case == case, line
        assert found_aut == aut, line
        assert key not in seen[case], f'isomorphic designs: {line}'
        seen[case].add(key)
        cases[case] += 1
        auts[aut] += 1
        mitre_counts[mitres] += 1
        labelled += Fraction(factorial(V), aut)
    print('classes per case:', ', '.join(f'{CASE_NAMES[c]} {cases[c]}' for c in range(3)))
    print('total classes:', sum(cases.values()))
    print('|Aut| counts:', dict(sorted(auts.items())))
    print('mitre counts:', dict(sorted(mitre_counts.items())))
    print(f'labelled designs: {labelled} = 17! * {labelled / factorial(V)}')
    assert sum(cases.values()) == 921
    print('all checks passed')


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] == 'build':
        build(sys.argv[2:])
    elif len(sys.argv) == 3 and sys.argv[1] == 'check':
        check(sys.argv[2])
    else:
        sys.exit(__doc__)
