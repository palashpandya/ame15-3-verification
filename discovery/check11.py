"""Recompute the 11-qutrit three-copy feasible point with integer principal minors."""
from s3 import *
from ppt import ppt
from fractions import Fraction
from itertools import chain,combinations
from pathlib import Path
assert (n,q)==(11,3)
z=[Fraction(x) for x in Path(__file__).with_name('formal11.txt').read_text().split()]
assert len(z)==len(free)==24
w=np.zeros(len(reps),object)
for i,e in fixed.items():w[i]=100000*q**(n-e)
for i,x in zip(free,z):
    assert (100000*x).denominator==1
    w[i]=int(100000*x)
def det(A):
    if not A:return 1
    return sum((-1)**i*a*det([r[:i]+r[i+1:] for r in A[1:]]) for i,a in enumerate(A[0]) if a)
checked=zeros=0
for k,(_,V) in enumerate(chain(blocks(),ppt()),1):
    B=V.astype(object)@w
    assert (B.T==B).all()
    for r in range(1,len(B)+1):
        for ix in combinations(range(len(B)),r):
            d=det(B[np.ix_(ix,ix)].tolist())
            assert d>=0
            checked+=1
            zeros+=int(d==0)
assert k==303
print(k,checked,zeros)
