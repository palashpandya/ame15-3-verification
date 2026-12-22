"""Enumerate the six permutations and check the deletion rules independently."""
from itertools import permutations,combinations_with_replacement
from math import comb
from collections import Counter
states=list(permutations(range(3)))
def odd(p):return sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2
e,o=([p for p in states if odd(p)==i] for i in range(2))
def triples(n):
    return [t for t in combinations_with_replacement(range(n+1),3) if sum(t)==n]
def edge(i,j):
    t,=[k for k in range(3) if e[i][k]==o[j][k]]
    return t,e[i][t]
def deleted(edge,counts):
    k,b=edge
    a,c=sorted({0,1,2}-{k})
    s,t=sorted({0,1,2}-{b})
    swaps=sum(v for p,v in counts.items() if (p[k] if p[a]==b else p[a])==t)
    return min(swaps,15-swaps)
out=Counter()
for n in range(8):
 for x,y,z in triples(n):
  for u,v,w in triples(15-n):
    counts=dict(zip(e+o,[x,y,z,u,v,w]))
    a,b=edge(2,2)
    k=15-sum(r for p,r in counts.items() if p[a]==b)
    assert k==15-z-w
    if k>7:out['free']+=1;continue
    h=deleted((a,b),counts)
    assert h==min(w+x+y,15-w-x-y)
    c,d=edge(2,1) if z+v>=y+w else edge(1,2)
    l=15-sum(r for p,r in counts.items() if p[c]==d)
    assert l==15-max(z+v,y+w)
    if l>7:out['single']+=1;continue
    out['double']+=1
    assert a!=c and b!=d and l+deleted((c,d),counts)==k+h
    direct=sum(r for p,r in counts.items() if p[3-a-c]==3-b-d)
    loops=sum(r for p,r in counts.items() if p[a]==d and p[c]==b)
    assert direct==(z+u if z+v>=y+w else w+x)
    assert l-loops==h
assert out=={'free':71,'single':69,'double':308}
shadows=[sum((-1)**i*comb(b,i)*comb(15-b,j)*3**(7-min(i+j,15-i-j)) for i in range(b+1) for j in range(16-b)) for b in range(16)]
assert shadows[1::2]==[0]*8 and shadows[::2]==[321648,82128,20400,5136,1264,336,48,144]
print(out,'and 16 swap tests checked')
