"""Independent audit: graph-derived constraints, exact frontier DP, seam checks."""
from itertools import combinations, product
import json
from pathlib import Path

OPEN = ('00600', '006000', '0028200', '00600600', '002820600', '0060240600')
CYCLE = ('06042', '028206', '0282060', '02820602', '028206042', '0282060282')
MASKS = (0, 1, 2, 4, 5, 6, 8, 9, 10)


def neighborhoods(n, cycle):
    # Independently index vertices row-major, unlike the supplied verifier.
    out = []
    for r in range(4):
        for c in range(n):
            cells = {(r, c)}
            for rr, cc in ((r-1,c), (r+1,c), (r,c-1), (r,c+1)):
                if cycle:
                    cc %= n
                if 0 <= rr < 4 and 0 <= cc < n:
                    cells.add((rr,cc))
            out.append(frozenset(cells))
    return out


def min_distance(word, cycle):
    ns = neighborhoods(len(word), cycle)
    omitted = {(r,c) for c,m in enumerate(word) for r in range(4) if m & (1<<r)}
    signatures = [frozenset()] + [v-omitted for v in ns]
    return min(len(a^b) for a,b in combinations(signatures,2))


def constraints(n, cycle):
    ns = neighborhoods(n, cycle)
    sets = set(ns)
    for a,b in combinations(ns,2):
        if len(a&b) >= 2:
            assert len(a&b) == 2
            sets.add(a^b)
    out = []
    for cells in sets:
        cols = sorted({c for r,c in cells})
        if cycle:
            assert any(all((c-cut)%n < 4 for c in cols) for cut in range(n))
        else:
            assert cols[-1]-cols[0] <= 3
        by_col = tuple((c, sum(1<<r for r,cc in cells if cc==c)) for c in cols)
        out.append((by_col, len(cells)-3))
    return out


def consecutive(a,b):
    return not ((a&3 and b&3) or (a&12 and b&12))


def exact_max_omissions(n, cycle):
    cs = constraints(n,cycle)
    stages = [[] for _ in range(n)]
    wraps = []
    for cells, cap in cs:
        if cells[-1][0]-cells[0][0] <= 3:
            stages[cells[-1][0]].append((cells,cap))
        else:
            assert cycle
            assert all(c<3 or c>=n-3 for c,_ in cells)
            wraps.append((cells,cap))
    starts = product(MASKS, repeat=3) if cycle else [()]
    best = -1
    for prefix in starts:
        if prefix and not (consecutive(prefix[0],prefix[1]) and consecutive(prefix[1],prefix[2])):
            continue
        dp = {(): 0}
        for c in range(n):
            ndp = {}
            choices = (prefix[c],) if c<len(prefix) else MASKS
            for tail, score in dp.items():
                for m in choices:
                    if tail and not consecutive(tail[-1],m):
                        continue
                    window = tail+(m,)
                    start = c-len(window)+1
                    if any(sum((window[col-start]&bits).bit_count() for col,bits in cells)>cap
                           for cells,cap in stages[c]):
                        continue
                    state = window[-3:]
                    value = score+m.bit_count()
                    if value > ndp.get(state,-1):
                        ndp[state] = value
            dp = ndp
        for tail,value in dp.items():
            boundary = {c:m for c,m in enumerate(prefix)}
            boundary.update({n-3+c:m for c,m in enumerate(tail)})
            if not any(sum((boundary[col]&bits).bit_count() for col,bits in cells)>cap
                       for cells,cap in wraps):
                best = max(best,value)
    return best


def insert(seed, count):
    for period in ('028206','060282'):
        cut = seed.find(period[:3])
        if cut>=0:
            return tuple(map(int,seed[:cut]+period*count+seed[cut:]))
    raise AssertionError(seed)


def main():
    result = {'seeds':[], 'exact':[], 'insertions':[]}
    for cycle,seeds in ((False,OPEN),(True,CYCLE)):
        for seed in seeds:
            word = tuple(map(int,seed))
            distance = min_distance(word,cycle)
            omitted = sum(m.bit_count() for m in word)
            assert distance>=3
            assert omitted==(5*len(seed)-(0 if cycle else 13))//6
            result['seeds'].append({'cycle':cycle,'word':seed,'omissions':omitted,'distance':distance})
            for count in (1,2,3,10):
                word = insert(seed,count)
                assert min_distance(word,cycle)>=3
                assert sum(m.bit_count() for m in word)==omitted+5*count
                result['insertions'].append({'cycle':cycle,'n':len(word),'seed':seed})
        for n in range(5,31):
            actual=exact_max_omissions(n,cycle)
            expected=(5*n-(0 if cycle else 13))//6
            assert actual==expected, (n,cycle,actual,expected)
            result['exact'].append({'cycle':cycle,'n':n,'max_omissions':actual})
            print('exact',cycle,n,actual,flush=True)
    with Path(__file__).with_name('audit_four_results.json').open('w',encoding='utf-8') as f:
        json.dump(result,f,indent=2)
    print('All independent graph, exact DP, and seam checks passed.',flush=True)


if __name__=='__main__':
    main()
