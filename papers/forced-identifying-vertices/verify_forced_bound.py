"""Exact small examples for the strict proper-minimum-forced bound.

Python 3.10+, standard library only. Enumeration is illustrative;
the manuscript's all-order result has a noncomputational proof.
"""
from itertools import combinations
from pathlib import Path
import json

def analyze(n, edges):
    ns = [1 << i for i in range(n)]
    for a,b in edges:
        ns[a] |= 1 << b
        ns[b] |= 1 << a
    assert len(set(ns)) == n, 'closed twins'
    def is_code(mask):
        values = [mask & hood for hood in ns]
        return 0 not in values and len(set(values)) == n
    full = (1 << n)-1
    always = sum(1 << i for i in range(n) if not is_code(full ^ (1 << i)))
    minimum = []
    for size in range(1,n+1):
        minimum = [sum(1 << i for i in subset) for subset in combinations(range(n),size)
                   if is_code(sum(1 << i for i in subset))]
        if minimum:
            break
    core = full
    for mask in minimum:
        core &= mask
    proper = core & ~always
    return {'n':n, 'gamma_ID':size, 'minimum_code_count':len(minimum),
            'minimum_codes':[[i for i in range(n) if m & (1 << i)] for m in minimum],
            'always_forced':[i for i in range(n) if always & (1 << i)],
            'proper_minimum_forced':[i for i in range(n) if proper & (1 << i)],
            'pf':proper.bit_count()}

def sharp_graph(r):
    # Junnila--Laihonen--Miikonen, arXiv:2609.09851, Example 1.
    # w=0, C5 vertices=1,...,5; x_i,y_i,z_i follow in triples.
    edges = [(0,1),(1,2),(2,3),(3,4),(4,5),(5,1)]
    for i in range(r):
        x,y,z = 6+3*i,7+3*i,8+3*i
        edges += [(0,z),(x,z),(y,z)]
    return 6+3*r,edges

def main():
    edges7=[(0,1),(0,3),(0,4),(0,6),(1,2),(1,4),(1,5),
            (2,3),(2,4),(2,5),(3,4),(3,6)]
    small=analyze(7,edges7)
    assert small['minimum_codes']==[[0,1,2,3]]
    assert small['always_forced']==[] and small['pf']==4
    results={'seven_vertex_rounding_example':small,'published_sharpness_examples':[]}
    for r in range(1,4):
        n,edges=sharp_graph(r)
        item=analyze(n,edges)
        expected=[1,2,5]+[v for i in range(r) for v in (6+3*i,7+3*i)]
        assert item['minimum_codes']==[expected]
        assert item['gamma_ID']==item['pf']==2*r+3
        assert item['always_forced']==[]
        assert item['pf']==(2*n+2)//3-1
        results['published_sharpness_examples'].append(item)
        print(f'n={n}: gamma={item["gamma_ID"]}, pf={item["pf"]}, unique minimum code.',flush=True)
    print('Seven-vertex rounding example and three published sharpness examples verified.')
    Path(__file__).with_name('forced_bound_examples.json').write_text(json.dumps(results,indent=2)+'\n')

if __name__=='__main__':
    main()
