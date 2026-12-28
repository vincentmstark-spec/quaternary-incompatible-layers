"""Independent small section enumeration for length seven, distance five.
Represent a column by the partition of the rows into symbol classes.
No external data, optimized library, or randomness is used.
"""
from collections import Counter,defaultdict
from itertools import combinations,permutations,product
from functools import lru_cache
from pathlib import Path
from time import process_time
import sys

def all_columns(m):
    def generate(row,k):
        if len(row)==m:
            yield row
            return
        for j in range(min(4,k+1)):
            yield from generate(row+(j,),max(k,j+1))
    yield from generate((),0)

def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))

def rows_to_book(cols):
    return tuple(''.join(map(str,a)) for a in zip(*cols))

def hamming(x,y):
    return sum(a!=b for a,b in zip(x,y))

def complement(A):
    return tuple(''.join(v)for v in product('0123',repeat=6)
                 if all(hamming(v,a)>=5 for a in A))

def build(m):
    edge=tuple(combinations(range(m),2))
    md=m-4
    budget=len(edge)-6*md
    units={e:1<<j for j,e in enumerate(edge)}
    def encode(row):
        return sum(units[i,j]for i,j in edge if row[i]==row[j])
    to_row={}
    for r in all_columns(m):
        b=encode(r)
        if b.bit_count()<=md+budget:to_row[b]=r
    groups={b:tuple(e for e in edge if (units[e]&b))for b in to_row}
    low=[b for b in to_row if b.bit_count()==md]
    base=low[0]
    def push(e,p):
        return sum(units[min(p[i],p[j]),max(p[i],p[j])]for i,j in groups[e])
    trans=defaultdict(list);basics=[]
    for y in low:
        if y&base or (base,y)in trans:continue
        basics.append(y)
        for p in permutations(range(m)):
            trans[push(base,p),push(y,p)].append(inverse(p))
    assert all((x,y)in trans for x in low for y in low if not x&y)
    # Generate all placements, in a different order from the discovery program.
    deg=sorted(to_row,key=lambda x:(x.bit_count(),x))
    def finish(first,mask,slots,left):
        if slots==0:
            yield ()
            return
        for j in range(first,len(deg)):
            y=deg[j];cost=y.bit_count()-md
            if slots*cost>left:break
            if y&mask:continue
            for v in finish(j+1,mask|y,slots-1,left-cost):
                yield (y,)+v
    placements={tuple(sorted((base,b)+p)) for b in basics for p in finish(0,base|b,4,budget)}
    covered=set()
    reps=[]
    for L in sorted(placements):
        if L in covered:continue
        orbit=set();aut=set()
        for x,y in permutations([b for b in L if b in low],2):
            for p in trans[x,y]:
                R=tuple(sorted(push(b,p) for b in L))
                orbit.add(R)
                if R==L:aut.add(p)
        assert orbit and L in orbit and aut and orbit.isdisjoint(covered)
        covered.update(orbit)
        A=rows_to_book([to_row[b]for b in L])
        assert len(set(A))==m and min(hamming(a,b)for a,b in combinations(A,2))>=5
        reps.append((A,sorted(aut)))
    assert covered==placements
    print('size',m,'columns',len(to_row),'templates',len(basics),'placements',len(placements),'classes',len(reps),'aut sizes',dict(Counter(len(g)for _,g in reps)),flush=True)
    return reps

def main(out):
    seven=build(7);eight=build(8)
    nine=[]
    for A,_ in eight:
        for w in complement(A):nine.append((A+(w,),[tuple(range(9))]))
    print('size 9 extensions before identifying duplicates',len(nine),flush=True)
    with Path(out).open("w",encoding="ascii",newline="\n") as f:
        for i,(A,G) in enumerate(seven+eight+nine):
            print(i,len(A),*A,len(G),file=f)
            for p in G:print(''.join(map(str,p)),file=f)
    print('CPU',round(process_time(),3),flush=True)
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else 'seeds.txt')
