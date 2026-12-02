"""Exact counts of labelled optimal codes on P5 x Cn, n >= 5.

Python 3.10+, standard library. Run without -O. --write saves the recomputed
JSON table. The separate verify_width5.py checks the input transfer graph.
"""
import argparse
import json
from collections import Counter
from heapq import heappop, heappush
from itertools import combinations
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAP = 6


def simple_cycles(outgoing, incoming):
    """Enumerate each low-slack simple cycle at its least vertex."""
    cycles = []
    size = len(outgoing)
    for start in range(size):
        distance = [CAP + 1] * size
        distance[start] = 0
        queue = [(0,start)]
        while queue:
            cost,u = heappop(queue)
            if cost != distance[u]:
                continue
            for v,slack in incoming[u]:
                candidate = cost + slack
                if v >= start and candidate < distance[v]:
                    distance[v] = candidate
                    heappush(queue,(candidate,v))

        def visit(u, used, cost):
            for v,slack in outgoing[u]:
                new_cost = cost + slack
                if new_cost + distance[v] > CAP:
                    continue
                if v == start:
                    cycles.append((new_cost,used.bit_count(),used))
                elif not used & (1 << v):
                    visit(v,used | (1 << v),new_cost)

        visit(start,1 << start,0)
    return sorted(cycles)


def determinant(cycles):
    coefficients = [Counter() for _ in range(CAP+1)]

    def extend(first,used,length,cost,sign):
        coefficients[cost][length] += sign
        for j in range(first,len(cycles)):
            slack,period,mask = cycles[j]
            if cost + slack > CAP:
                break
            if not used & mask:
                extend(j+1,used | mask,length+period,cost+slack,-sign)

    extend(0,0,0,0,1)
    return [{i:v for i,v in row.items() if v} for row in coefficients]


def multiply(a,b):
    result = Counter()
    for i,v in a.items():
        for j,w in b.items():
            result[i+j] += v*w
    return result


def zero_power(k):
    return {10*j: (-1)**j * comb(3*k,j) for j in range(3*k+1)}


def slack_for_residue(r):
    return r%5 + 5*int(r in (1,5))


def optimal_series(det):
    assert det[0] == zero_power(1)
    # The numerator of [z^s](-x D_x / D) over D(0,x)^(s+1).
    numerators = []
    for s,coeff in enumerate(det):
        num = multiply({i:-i*v for i,v in coeff.items()},zero_power(s))
        for j in range(1,s+1):
            num.subtract(multiply(multiply(det[j],numerators[s-j]),zero_power(j-1)))
        numerators.append({i:v for i,v in num.items() if v})
    rows = []
    for r in range(10):
        s = slack_for_residue(r)
        num = {i//10:v for i,v in numerators[s].items() if i%10 == r}
        exponent = 3*(s+1)
        while exponent and sum(num.values()) == 0:
            quotient = {}
            total = 0
            for i in range(max(num)+1):
                total += num.get(i,0)
                if total:
                    quotient[i] = total
            num = quotient
            exponent -= 1
        rows.append(dict(residue=r,slack=s,denominator_exponent=exponent,
                         numerator=[num.get(i,0) for i in range(max(num)+1)]))
    return rows


def coefficient(row,k):
    e = row['denominator_exponent']
    return sum(v*comb(k-j+e-1,e-1)
               for j,v in enumerate(row['numerator']) if j <= k)


def canonical_rotation(word):
    return min(word[i:]+word[:i] for i in range(len(word)))


def period_words(cycles,outgoing,states):
    words = []
    for cost,length,mask in cycles:
        if cost:
            break
        start = (mask & -mask).bit_length()-1
        u = start
        word = []
        for _ in range(length):
            word.append(states[u][-1])
            successors = [v for v,s in outgoing[u] if s == 0 and mask & (1 << v)]
            assert len(successors) == 1
            u = successors[0]
        assert u == start and len({tuple(word[i:]+word[:i]) for i in range(length)}) == 10
        words.append(canonical_rotation(word))
    return sorted(words)


def direct_count_dp(size,edges,rows,limit=45):
    """Unreweighted walks. Store only best omission count and multiplicity."""
    best = [-1]*(limit+1)
    counts = [0]*(limit+1)
    for start in range(size):
        scores = [-1]*size
        ways = [0]*size
        scores[start],ways[start] = 0,1
        for n in range(1,limit+1):
            scores_next,ways_next = [-1]*size,[0]*size
            for u,v,w in edges:
                if scores[u] < 0:
                    continue
                score = scores[u]+w
                if score > scores_next[v]:
                    scores_next[v],ways_next[v] = score,ways[u]
                elif score == scores_next[v]:
                    ways_next[v] += ways[u]
            scores,ways = scores_next,ways_next
            if scores[start] > best[n]:
                best[n],counts[n] = scores[start],ways[start]
            elif scores[start] == best[n]:
                counts[n] += ways[start]
    for n in range(5,limit+1):
        k,r = divmod(n,10)
        assert 6*n - 5*best[n] == slack_for_residue(r)
        assert coefficient(rows[r],k) == counts[n]
    return counts


def window_checks(n):
    neighborhoods = []
    for c in range(n):
        for r in range(5):
            vertices = [(r,c),(r,(c-1)%n),(r,(c+1)%n)]
            vertices += [(s,c) for s in [r-1,r+1] if 0 <= s < 5]
            neighborhoods.append(sum(1 << (5*j+i) for i,j in vertices))
    return sorted(set(neighborhoods) | {a^b for a,b in combinations(neighborhoods,2)},
                  key=int.bit_count)


def exact_five_columns():
    # Exhaust every set of five or six omissions directly on the original graph.
    checks = window_checks(5)
    full = (1 << 25)-1
    for omitted,target in [(5,325),(6,0)]:
        count = 0
        for indices in combinations(range(25),omitted):
            sensors = full ^ sum(1 << i for i in indices)
            if all((sensors&m).bit_count() >= 3 for m in checks):
                count += 1
        assert count == target


def main():
    args = argparse.ArgumentParser()
    args.add_argument('--write',action='store_true')
    args = args.parse_args()
    data = json.loads((HERE/'width5_certificate.json').read_text())
    potential = data['certificate']['potential']
    outgoing,incoming = [[] for _ in potential],[[] for _ in potential]
    for u,v,w in data['edges']:
        slack = 6-5*w+potential[v]-potential[u]
        assert slack >= 0
        outgoing[u].append((v,slack))
        incoming[v].append((u,slack))
    cycles = simple_cycles(outgoing,incoming)
    rows = optimal_series(determinant(cycles))
    words = period_words(cycles,outgoing,data['states'])
    assert len(words) == 3 and len(set(map(tuple,words))) == 3
    for word in words:
        omitted = sum(m << (5*i) for i,m in enumerate(word))
        sensors = ((1 << 50)-1) ^ omitted
        assert all((sensors&m).bit_count() >= 3 for m in window_checks(10))
    counts = direct_count_dp(len(potential),data['edges'],rows)
    exact_five_columns()
    report = dict(rows=rows,period_ten_omission_masks=words,
                  simple_cycles_by_slack=[sum(s == i for s,_,_ in cycles) for i in range(CAP+1)],
                  direct_counts_n5_to_45=counts[5:])
    path = HERE/'cylinder_counts.json'
    if args.write:
        path.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    else:
        assert report == json.loads(path.read_text())
    print('All ten rational functions verified. Direct max-count DP agrees for n=5..45.')
    print('Direct five-column search: 325 optima. Three ten-column templates:',words)


if __name__ == '__main__':
    main()
