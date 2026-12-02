"""Finite census in the deficit-one theorem. Python 3.10+, standard library.

A signature is a bit mask on code coordinates. The auxiliary root is mask
zero. Run without -O. This implementation grows every permitted block at
every existing row. audit_deficit_one.py instead generates exceptional paths.
"""
from collections import Counter
from itertools import combinations, permutations, product


BULL = (9, 18, 28, 29, 30)
SECOND = (9, 26, 28, 31, 30)


def hexagons(attachment):
    """Six-cycles through attachment on the first three cube coordinates."""
    def walk(path):
        if len(path) == 6:
            if (path[-1] ^ attachment).bit_count() == 1:
                yield path[1:]
            return
        for coordinate in (1, 2, 4):
            new = path[-1] ^ coordinate
            if new not in path:
                yield from walk(path + [new])
    yield from walk([attachment])


def signature_systems(mode):
    bridges = mode == 'bridges'
    exceptional_count = 2 if bridges else 1
    depth_limit = 3 if bridges else 1
    reserved_bits = 1 if bridges else 3
    complete = set()

    def grow(rows, open_squares, exceptional_used, squares, blocks):
        if len(open_squares) > exceptional_count - exceptional_used:
            return
        if not open_squares and exceptional_used == exceptional_count:
            complete.add(tuple(sorted(rows)))
            return
        for attachment, (owner, depth) in rows.items():
            options = []
            if depth < depth_limit and squares < exceptional_count * depth_limit:
                c = 1 << (reserved_bits + 2*squares)
                d = c << 1
                options.append(([attachment ^ c, attachment ^ d, attachment ^ c ^ d], True))
            if exceptional_used < exceptional_count:
                if bridges:
                    options.append(([attachment ^ 1], False))
                else:
                    options.extend((path, False) for path in hexagons(attachment))
            for new_rows, ordinary in options:
                if any(row in rows for row in new_rows):
                    continue
                children = {row: (blocks, depth + int(ordinary)) for row in new_rows}
                pending = open_squares - {owner}
                if ordinary:
                    pending = pending | {blocks}
                grow(rows | children, pending, exceptional_used + int(not ordinary),
                     squares + int(ordinary), blocks + 1)

    grow({0: (-1, 0)}, set(), 0, 0, 0)
    return complete


def realizations(rows):
    """Assign detector rows by symmetric closed adjacency, then fill free edges."""
    vertices = range(len(rows))
    supports = [{v for v in vertices if rows[v] & (1 << a)}
                for a in range(max(rows).bit_length())]

    def assign(chosen, domains):
        if not domains:
            yield chosen
            return
        a = min(domains, key=lambda j: len(domains[j]))
        for v in domains[a]:
            remaining = {
                b: {w for w in choices if w != v and ((v in supports[b]) == (w in supports[a]))}
                for b, choices in domains.items() if b != a
            }
            if all(remaining.values()):
                yield from assign(chosen | {a: v}, remaining)

    for location in assign({}, dict(enumerate(supports))):
        code = frozenset(location.values())
        prescribed = [{v} for v in vertices]
        for a, detector in location.items():
            for v in supports[a]:
                prescribed[detector].add(v)
                prescribed[v].add(detector)
        free = list(combinations(sorted(set(vertices) - code), 2))
        for flags in product([False, True], repeat=len(free)):
            neighbors = [row.copy() for row in prescribed]
            for (u, v), present in zip(free, flags):
                if present:
                    neighbors[u].add(v)
                    neighbors[v].add(u)
            assert all({a for a,v in location.items() if v in neighbors[i]}
                       == {a for a in location if rows[i] & (1 << a)} for i in vertices)
            yield neighbors, code


def identifies(neighbors, code):
    values = {frozenset(row & code) for row in neighbors}
    return len(values) == len(neighbors) and frozenset() not in values


def unique_minimum(neighbors, code):
    assert identifies(neighbors, code)
    if any(identifies(neighbors, code - {v}) for v in code):
        return False
    # Any smaller code outside code can be enlarged to a different equal-size code.
    return not any(identifies(neighbors, set(test))
                   for test in combinations(range(len(neighbors)), len(code)) if set(test) != code)


def canonical_masks(neighbors, code):
    """Lexicographically least closed masks with all detectors numbered first."""
    others = set(range(len(neighbors))) - code
    def encodings():
        for ordered_code in permutations(code):
            for ordered_others in permutations(others):
                order = ordered_code + ordered_others
                yield tuple(sum(1 << j for j,b in enumerate(order) if b in neighbors[a])
                            for a in order)
    return min(encodings())


def census(mode):
    systems = signature_systems(mode)
    by_order, survivors = Counter(), Counter()
    for family in systems:
        for neighbors, code in realizations(family[1:]):
            by_order[len(neighbors)] += 1
            if unique_minimum(neighbors, code):
                survivors[canonical_masks(neighbors, code)] += 1
    result = len(systems), dict(by_order), dict(survivors)
    expected = ((13986, {5: 20, 8: 80}, {BULL: 2, SECOND: 1}) if mode == 'bridges'
                else (48, {5: 24}, {BULL: 3}))
    assert result == expected, (mode, result)
    print(mode, *result)


def verify_final_exchanges():
    # Old labels 0..4. The centre is 5 and the new leaves are 6,7.
    for masks, alternatives in [
        (BULL, [(0,1,3,5,6), (0,1,4,5,6), (0,1,3,5,6)]),
        (SECOND, [(1,2,3,5,6), (0,1,4,5,6), (0,1,3,5,6)]),
    ]:
        original = [{j for j in range(5) if mask & (1 << j)} for mask in masks]
        assert not identifies(original, {1,2,3,4})
        for attachment, test in zip([{3}, {4}, {3,4}], alternatives):
            extended = [row | ({5} if i in attachment else set())
                        for i,row in enumerate(original)]
            extended += [attachment | {5,6,7}, {5,6}, {5,7}]
            assert identifies(extended, {0,1,2,6,7})
            assert identifies(extended, set(test))
    print('Both unextended obstructions and all six branch exchanges verified.')


if __name__ == '__main__':
    census('hexagon')
    census('bridges')
    verify_final_exchanges()
