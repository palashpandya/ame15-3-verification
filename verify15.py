"""Standalone integer verifier. No solver or external packages."""
from collections import Counter
import json
from math import factorial
from pathlib import Path
terms=json.loads(Path(__file__).with_name('witness15.json').read_text())
# First form polynomials in X,Y,A,B,C,D by counting binary string pairs.
def raw(pt):
    P=Counter()
    for flag,a,b,c,m,J,w,y in terms:
        assert type(flag) is bool and type(J) is list and type(w) is list
        assert all(type(t) is int for t in (a,b,c,m,y,*J,*w))
        assert c in (0,1) and len(J)==len(set(J))
        if flag!=pt:continue
        assert min(a,b,c,m,y)>=0 and a+b+2*c+m==15 and len(J)==len(w)
        v=dict(zip(J,w))
        assert all(0<=j<=m for j in v)
        if not pt:
            for j,u in list(v.items()):
                if j!=m-j:v[m-j]=(-1)**(b+c)*u
        for A in range(m+1):
            for B in range(m-A+1):
                for C in range(m-A-B+1):
                    D=m-A-B-C
                    z=y*v.get(C+D,0)*v.get(B+D,0)*factorial(m)
                    for i in [A,B,C,D]:z//=factorial(i)
                    if not z:continue
                    P[a,b,A+c,B,C,D+c]+=z
                    if c:P[a,b,A,B+1,C+1,D]-=z
    return P
# substitute six linear forms by Horner expansion in Z[t]/(t^3-1).
# Packed exponents use four bits per variable and a separate phase digit.
def expand(P,forms):
    if not forms:return {0:sum(P.values())}
    groups={}
    for h,z in P.items():
        groups.setdefault(h[0],{})[h[1:]]=z
    res=Counter()
    for e in reversed(range(max(groups)+1)):
        nxt=Counter()
        for i,(r,s) in enumerate(forms[0]):
            if not r:continue
            for key,z in res.items():
                nxt[(key&~3)+(4<<(4*i))+(((key&3)+s)%3)]+=r*z
        if e in groups:nxt.update(expand(groups[e],forms[1:]))
        res=nxt
    return res
def vector(row):return [(x,0) for x in row]
regular=[vector([1]*6),vector([1]*3+[-1]*3)]
for i in range(2):
    for j in range(2):
        regular.append([(int(k//3==i^j),(-1)**i*k%3) for k in range(6)])
partial=list(map(vector,[[4,-1,-1,4,-1,-1],[2,1,1,-2,-1,-1],
                          [0,1,1,0,1,1],[0,-1,1,0,1,-1],
                          [0,1,-1,0,1,-1],[0,-1,-1,0,1,1]]))
total=Counter()
for pt,forms in enumerate([regular,partial]):
    poly=expand(raw(pt),forms)
    # Conjugation swaps the two nontrivial phases before any orbit averaging.
    for key,z in poly.items():
        phase=key&3
        assert z==poly.get((key&~3)+(-phase)%3,0)
    for key,z in poly.items():
        h=[(key>>(2+4*i))&15 for i in range(6)]
        assert sum(h)==15
        # twice the real part
        total[tuple(sorted([tuple(sorted(h[:3])),tuple(sorted(h[3:]))]))]+=z*(2 if key%4==0 else -1)
value=unknown=0
for ((x,y,z),(u,v,w)),coeff in total.items():
    for l in (x,y,z):
        for r in (u,v,w):
            if l+r>=8:
                h=x+y+z-l+r
                assert l+r-min(h,15-h)==z+w-min(x+y+w,15-x-y-w)
    if z+w<8:
        assert coeff==0
        unknown+=1
    else:
        swaps=x+y+w
        value+=coeff*3**(z+w-min(swaps,15-swaps))
print(len(total),unknown,value)
assert len(total)==448 and unknown==71 and value==-30515263488
