"""Cross-check all terms of the two Scott saturation proofs.
Use literal permutations, direct restriction to a two-letter alphabet, and
all choices of global relabeling to evaluate any known moment.
"""
from itertools import permutations
from collections import Counter
import math
P=list(permutations(range(3)))
def comp(a,b):return tuple(a[i] for i in b)
def inv(a):return tuple(a.index(i) for i in range(3))
r=(1,2,0);s=(1,0,2)
G=[(0,1,2),r,inv(r),s,comp(r,s),comp(inv(r),s)]
actions={tuple(G.index(comp(a,comp(inv(t) if e else t,b))) for t in G) for a in P for b in P for e in range(2)}
assert len(actions)==72
def delete(g):return tuple(x if x<2 else g[2] for x in g[:2])
def test(d,odd):
    m=d*d+d*odd-1;n=2*m+odd;L=m-1
    def verify(t,z):
        assert min(t)>=0 and sum(t)==n
        if type(z) is tuple:
            assert any(tuple(t[i] for i in g)==z for g in actions),(t,z)
        else:
            values=set()
            for g in actions:
                h=[t[i] for i in g]
                k=sum(c for c,p in zip(h,G) if p[2]!=2)
                if k<=m:
                    q=sum(c for c,p in zip(h,G) if delete(p)==(1,0))
                    values.add(d**(n-k-min(q,n-q)))
            assert values=={z},(t,z,values)
    def row(t,z,h,after):
        verify(t,z)
        assert sum(c for c,p in zip(t,G) if p[2]!=2)==m+2
        assert sum(c for c,p in zip(t,G) if delete(p)==(1,0))==h
        for i,w in zip((1,2,4,5),after):
            if not t[i]:continue
            u=list(t)
            u[i]-=1
            u[G.index(delete(G[i])+(2,))]+=1
            verify(tuple(u),w)
    if odd:
        A=lambda i:(0,i,i,1,m-i,m-i)
        B=lambda i:(1,i,i+1,1,L-i,L-i)
        verify(A(m),d);verify(B(L),d)
        for i in range(m):
            j=L-i
            row((i,0,i+1,j,1,j+1),d,m,[None,A(i),d,A(i+1)])
            row((i,1,i+1,j,1,j),B(i),m+1,[d,B(j),A(j),B(j-1)])
    else:
        C=lambda i:(1,i,i,1,L-i,L-i)
        A=lambda i:(0,i,i,2,L-i,L-i)
        B=lambda i:(1,i,i+1,2,L-1-i,L-1-i)
        D=lambda i:(2,i,i+1,1,L-1-i,L-1-i)
        verify(C(0),d);verify(C(L),d)
        verify(A(L),d*d);verify(B(L-1),d*d);verify(D(L-1),d)
        for i in range(L):
            j=L-1-i
            row((i,1,i+1,j,1,j+1),1,m,[d,C(i),d,C(i+1)])
            row((i,0,i+1,j,2,j+1),d,m-1,[None,A(i),1,A(i+1)])
            row((i,1,i+1,j,2,j),B(i),m,[d,D(j),C(i+1),D(j-1)])
            row((i,2,i+1,j,1,j),D(i),m+1,[1,B(j),A(j),B(j-1)])
if __name__=='__main__':
    import parity,evenparity
    for d in range(2,11):
        test(d,0);test(d,1)
        print(d,evenparity.test(d),parity.test(d),flush=True)
