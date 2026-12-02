"""Independent count of optimal labelled cylinders and mixed-tile audit."""
from itertools import product
from audit_four import MASKS, constraints, consecutive, min_distance


def optimum_and_count(n):
    stages=[[] for _ in range(n)]
    wraps=[]
    for cells,cap in constraints(n,True):
        (stages[cells[-1][0]] if cells[-1][0]-cells[0][0]<=3 else wraps).append((cells,cap))
    best,total=-1,0
    for prefix in product(MASKS,repeat=3):
        if not all(consecutive(a,b) for a,b in zip(prefix,prefix[1:])):
            continue
        dp={(): (0,1)}
        for c in range(n):
            ndp={}
            choices=(prefix[c],) if c<3 else MASKS
            for tail,(score,count) in dp.items():
                for m in choices:
                    if tail and not consecutive(tail[-1],m):
                        continue
                    window=tail+(m,)
                    start=c-len(window)+1
                    if any(sum((window[col-start]&bits).bit_count() for col,bits in cells)>cap
                           for cells,cap in stages[c]):
                        continue
                    state=window[-3:]
                    val=score+m.bit_count()
                    old,ways=ndp.get(state,(-1,0))
                    if val>old:
                        ndp[state]=(val,count)
                    elif val==old:
                        ndp[state]=(old,ways+count)
            dp=ndp
        for tail,(value,count) in dp.items():
            boundary=dict(enumerate(prefix))
            boundary.update({n-3+c:m for c,m in enumerate(tail)})
            if any(sum((boundary[col]&bits).bit_count() for col,bits in cells)>cap
                   for cells,cap in wraps):
                continue
            if value>best:
                best,total=value,count
            elif value==best:
                total+=count
    return best,total


if __name__=='__main__':
    for k in range(1,5):
        n=6*k
        best,count=optimum_and_count(n)
        assert (best,count)==(5*k,6*2**k),(n,best,count)
        print(n,best,count,flush=True)
    tiles=('602820','604140')
    for k in range(1,6):
        words=set()
        for choice in product(tiles,repeat=k):
            word=''.join(choice)
            assert min_distance(tuple(map(int,word)),True)>=3
            for shift in range(6):
                words.add(word[shift:]+word[:shift])
        assert len(words)==6*2**k
        print('mixed tiles',6*k,len(words),flush=True)
