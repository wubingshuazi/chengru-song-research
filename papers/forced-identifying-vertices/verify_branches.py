"""Check the rooted branch identity directly, including nonminimum codes.

Python 3.10+, standard library. Run without -O.
"""
from collections import Counter
from itertools import combinations
from math import comb


CORES = [
    (7, [(0,3),(0,4),(1,2),(1,3),(1,4),(3,6),(4,5)], {1,3,4}),
    (8, [(0,7),(1,2),(1,5),(1,6),(2,3),(3,4),(4,7),(5,7)], {1,3,5,7}),
]


def neighborhoods(n, edges):
    result = [1 << v for v in range(n)]
    for u, v in edges:
        result[u] |= 1 << v
        result[v] |= 1 << u
    return result


def identifies(mask, neighborhoods):
    values = [mask & neighbors for neighbors in neighborhoods]
    return all(values) and len(set(values)) == len(values)


def polynomials(neighbors, root):
    ordinary, rooted_in, rooted_out = Counter(), Counter(), Counter()
    punctured = neighbors[:root] + neighbors[root + 1:]
    for mask in range(1 << len(neighbors)):
        k = mask.bit_count()
        if identifies(mask, neighbors):
            ordinary[k] += 1
        if identifies(mask, punctured):
            (rooted_in if mask & (1 << root) else rooted_out)[k] += 1
    return ordinary, rooted_in, rooted_out


def predicted(ordinary, rooted_in, rooted_out, r):
    p = Counter({2*r+k: v for k, v in ordinary.items()})
    for multiplier, poly in [(3, rooted_in), (1, rooted_out)]:
        for j in range(r+1):
            factor = comb(r,j) * multiplier**(r-j) - int(j == 0)
            for k, count in poly.items():
                p[2*r+k+j] += factor * count
    return +p


def attach(n, edges, root, r):
    new_edges = list(edges)
    for z in range(n, n+3*r, 3):
        new_edges.extend([(root,z), (z,z+1), (z,z+2)])
    return neighborhoods(n+3*r, new_edges)


def direct(neighbors):
    return Counter(mask.bit_count() for mask in range(1 << len(neighbors))
                   if identifies(mask, neighbors))


def main():
    cases = 0
    for n in range(1, 5):
        pairs = list(combinations(range(n), 2))
        for bits in range(1 << len(pairs)):
            edges = [pair for i,pair in enumerate(pairs) if bits & (1 << i)]
            for root in range(n):
                polys = polynomials(neighborhoods(n,edges), root)
                for r in [1,2]:
                    assert predicted(*polys,r) == direct(attach(n,edges,root,r))
                    cases += 1
    print(f'All {cases} labelled small rooted graph / branch-count cases passed.')
    for n,edges,core in CORES:
        polys = polynomials(neighborhoods(n,edges), 0)
        print(f'Core of order {n}, coefficient lists:',
              [[p[k] for k in range(n+1)] for p in polys])
        g = len(core)
        assert (min(polys[0]), polys[0][g], min(polys[1]), min(polys[2])) == (g,1,g+1,g)
        for r in range(4):
            ns = attach(n,edges,0,r)
            actual = direct(ns)
            assert actual == predicted(*polys,r)
            mask = sum(1 << v for v in core)
            for z in range(n,n+3*r,3):
                mask |= 6 << z
            assert identifies(mask,ns)
            assert min(actual) == mask.bit_count() and actual[min(actual)] == 1
            full = (1 << len(ns))-1
            assert all(identifies(full ^ (1 << v),ns) for v in range(len(ns)))
            print(f'n={len(ns)}, gamma=pf={min(actual)}, unique. Full histogram passed.')
    # The specific seven-vertex rounding example from the original manuscript.
    edges = [(0,1),(0,3),(0,4),(0,6),(1,2),(1,4),(1,5),(2,3),(2,4),(2,5),(3,4),(3,6)]
    for a in range(7):
        polys = polynomials(neighborhoods(7,edges),a)
        assert polys[1][4] and polys[0][4]==1
        if a >= 4:
            assert polys[1][4] == {4:12,5:2,6:2}[a]
    print('The seven-vertex rounding witness has a size-four punctured set containing every possible root.')


if __name__ == '__main__':
    main()
