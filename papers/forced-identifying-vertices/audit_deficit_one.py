"""Second implementation of the finite reduction. No imports from the first.

Grow one path to an exceptional block, then graft a path to the other bridge.
Use integer masks for every closed neighborhood and exhaust all code subsets.
Python 3.10+, standard library. Run without -O.
"""
from collections import Counter
from itertools import combinations, permutations


def path(rows, attachment, bit, length):
    if not length:
        yield rows, attachment, bit
        return
    c, d = 1 << bit, 2 << bit
    additions = (attachment | c, attachment | d, attachment | c | d)
    # Interchanging the two new colours covers the other singleton exit.
    for exit_row in (additions[0], additions[2]):
        yield from path(rows + additions, exit_row, bit + 2, length - 1)


def candidates(bridges):
    if bridges:
        for i in range(4):
            for rows, tip, bit in path((0,), 0, 1, i):
                first = rows + (tip ^ 1,)
                for start in first:
                    for j in range(4):
                        for core, end, _ in path(first, start, bit, j):
                            last = end ^ 1
                            if last not in core:
                                yield tuple(sorted(core + (last,)))
    else:
        orders = set(permutations((0,0,1,1,2,2)))
        for i in (0, 1):
            for rows, tip, bit in path((0,), 0, 0, i):
                if tip.bit_count() > 1:
                    continue
                for order in orders:
                    core, v = list(rows), tip
                    for a in order[:-1]:
                        v ^= 1 << (bit + a)
                        if v in core:
                            break
                        core.append(v)
                    else:
                        yield tuple(sorted(core))


def ordered_rows(family):
    rows = family[1:]
    m = max(rows).bit_length()
    choices = [[i for i,row in enumerate(rows) if row & (1 << a)] for a in range(m)]
    order = sorted(range(m), key=lambda a: len(choices[a]))
    assigned = {}

    def visit(j, used):
        if j == m:
            indices = [assigned[a] for a in range(m)] + [i for i in range(len(rows)) if i not in used]
            yield tuple(rows[i] for i in indices), m
            return
        a = order[j]
        for v in choices[a]:
            if v in used:
                continue
            if any(((rows[v] >> b) ^ (rows[w] >> a)) & 1 for b,w in assigned.items()):
                continue
            assigned[a] = v
            yield from visit(j+1, used | {v})
            del assigned[a]
    yield from visit(0, set())


def completions(rows, m):
    n = len(rows)
    edges = list(combinations(range(m,n),2))
    for flags in range(1 << len(edges)):
        neighborhoods = [row | (1 << i) for i,row in enumerate(rows)]
        for i in range(m,n):
            for j in range(m):
                if rows[i] & (1 << j):
                    neighborhoods[j] |= 1 << i
        for k,(i,j) in enumerate(edges):
            if flags & (1 << k):
                neighborhoods[i] |= 1 << j
                neighborhoods[j] |= 1 << i
        yield neighborhoods


def is_unique_optimum(neighborhoods, m):
    # A code hits every neighborhood and every symmetric difference.
    constraints = set(neighborhoods) | {a ^ b for a,b in combinations(neighborhoods,2)}
    code = (1 << m)-1
    assert all(code & c for c in constraints)
    return not any(candidate != code and candidate.bit_count() <= m
                   and all(candidate & c for c in constraints)
                   for candidate in range(1 << len(neighborhoods)))


def canonical(neighborhoods, m):
    def encodings():
        for det in permutations(range(m)):
            for rest in permutations(range(m,len(neighborhoods))):
                order = det + rest
                yield tuple(sum(1 << j for j,b in enumerate(order) if neighborhoods[a] & (1 << b))
                            for a in order)
    return min(encodings())


def audit(bridges):
    systems = set(candidates(bridges))
    assignments = {pair for family in systems for pair in ordered_rows(family)}
    survivors = Counter()
    count = 0
    for rows,m in assignments:
        for graph in completions(rows,m):
            count += 1
            if is_unique_optimum(graph,m):
                survivors[canonical(graph,m)] += 1
    first, second = (9,18,28,29,30), (9,26,28,31,30)
    actual = len(systems),len(assignments),count,dict(survivors)
    expected = (1889,13,56,{first:1,second:1}) if bridges else (24,12,24,{first:3})
    assert actual == expected, actual
    print('two bridges' if bridges else 'one hexagon', *actual)


if __name__ == '__main__':
    audit(False)
    audit(True)
