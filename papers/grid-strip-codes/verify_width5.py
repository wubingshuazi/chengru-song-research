"""Rebuild height-five certificates from padded graph neighborhoods.

No imports from the automaton generator. Standard library only.
"""
from itertools import product, combinations
from pathlib import Path
import json

BASE = Path(__file__).resolve().parent
H = 5

def neighborhoods(n):
    result = []
    for r in range(H):
        for c in range(n):
            result.append({rr*n+cc for rr,cc in
                           ((r,c),(r-1,c),(r+1,c),(r,c-1),(r,c+1))
                           if 0 <= rr < H and 0 <= cc < n})
    return result

def all_tests(n):
    ns = neighborhoods(n)
    tests = [(s, len(s)-3) for s in ns]
    tests += [(a^b, len(a^b)-3) for a,b in combinations(ns,2) if len(a&b)==2]
    return tests

def projected_tests(length):
    n = length+6
    out = {}
    for cells,cap in all_tests(n):
        mask = sum(1 << (H*(c-3)+r) for r,c in
                   (divmod(x,n) for x in cells) if 3 <= c < 3+length)
        if mask.bit_count() > cap:
            out[mask] = min(out.get(mask, cap), cap)
    return tuple(out.items())

def fits(word, tests):
    omitted = sum(x << (H*c) for c,x in enumerate(word))
    return all((omitted & mask).bit_count() <= cap for mask,cap in tests)

def boundary_tests(right=False):
    n = 20
    out = []
    for cells,cap in all_tests(n):
        coords = [divmod(x,n) for x in cells]
        if (min(c for r,c in coords) >= n-3) if right else (max(c for r,c in coords) <= 2):
            offset = n-3 if right else 0
            mask = sum(1 << (H*(c-offset)+r) for r,c in coords)
            out.append((mask,cap))
    return out

def main():
    data = json.loads((BASE/'width5_certificate.json').read_text())
    tests3, tests4 = projected_tests(3), projected_tests(4)
    states = [s for s in product(range(32), repeat=3) if fits(s, tests3)]
    assert states == list(map(tuple, data['states']))
    index = {s:i for i,s in enumerate(states)}
    edges = []
    for u,s in enumerate(states):
        for d in range(32):
            v = index.get(s[1:]+(d,))
            if v is not None and fits(s+(d,), tests4):
                edges.append((u,v,d.bit_count()))
    assert edges == list(map(tuple, data['edges']))
    pot = data['certificate']['potential']
    assert all(pot[v]-pot[u] >= 5*w-6 for u,v,w in edges)
    period = data['certificate']['witness_period']
    length = len(period)
    signatures = [set()]
    for r in range(H):
        for c in range(length):
            signature = {(rr,cc%length) for rr,cc in
                         ((r,c),(r-1,c),(r+1,c),(r,c-1),(r,c+1))
                         if 0 <= rr < H and not period[cc%length] & (1<<rr)}
            signatures.append(signature)
    witness_distance = min(len(a^b) for a,b in combinations(signatures,2))
    assert witness_distance >= 3
    assert length==10 and sum(m.bit_count() for m in period)==12
    print('Independent graph rebuild:', len(states), 'states,', len(edges), 'edges; potential passed.', flush=True)

    size = len(states)
    negative = -10**6
    def advance(row):
        out = [negative]*size
        for u,v,w in edges:
            if row[u] != negative:
                out[v] = max(out[v], row[u]+w)
        return out
    def check_shift(a,b):
        return all((x==y==negative) or (x!=negative and y!=negative and x==y+12)
                   for x,y in zip(a,b))
    diagonal = [negative]*36
    for start in range(size):
        row = [negative]*size
        row[start] = 0
        saved = None
        for n in range(1,36):
            row = advance(row)
            diagonal[n] = max(diagonal[n], row[start])
            if n==25:
                saved = row
        assert check_shift(row,saved), start
    assert all(5*n-diagonal[n] == (19*n+4)//5 + (n%10 in (1,5)) for n in range(5,36))
    print('All 93636 entries satisfy A^35=A^25+12; circular bases n=5..35 passed.', flush=True)

    left, right = boundary_tests(), boundary_tests(True)
    left_ok = [fits(s,left) for s in states]
    right_ok = [fits(s,right) for s in states]
    assert sum(left_ok)==sum(right_ok)==9
    row = [sum(m.bit_count() for m in s) if ok else negative for s,ok in zip(states,left_ok)]
    open_values = {}
    saved = None
    for step in range(22):
        if step:
            row = advance(row)
        if step==11:
            saved = row
        if step>=2:
            n=step+3
            open_values[n]=5*n-max(x for x,ok in zip(row,right_ok) if ok)
    assert check_shift(row,saved)
    assert [open_values[n] for n in range(5,10)] == [23,27,29,34,38]
    assert all(open_values[n] == (19*n+18)//5+(n%10 in (0,4)) for n in range(10,25))
    print('Independent boundary vectors satisfy f21=f11+12; open bases passed.', flush=True)
    (BASE/'width5_verification.json').write_text(json.dumps({
        'state_count':len(states), 'edge_count':len(edges), 'all_states_and_edges_rebuilt':True,
        'potential_verified':True, 'witness_distance':witness_distance, 'matrix_entries_verified':size**2,
        'matrix_equality':[35,25,12], 'vector_equality':[21,11,12],
        'circular_base_lengths':[5,35], 'open_values':open_values},indent=2)+'\n')

if __name__=='__main__':
    main()
