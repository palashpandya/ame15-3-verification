import os,subprocess
from math import comb
from check import replay
def shadow(n,d,k):
    lo,hi=0,n-k
    return sum(comb(k,b)*(-1)**b*comb(n-k,a)*d**(n//2-min(a+b,n-a-b)) for a in range(n-k+1) for b in range(k+1))
def census():
    for d in range(2,10):
        for n in (2*d*d-2,2*d*d+2*d-1):
            v=min((shadow(n,d,k),k) for k in range(0,n+1,2))
            print('endpoint',n,d,'least numerator and weight',v,flush=True)
    for n in range(2,40):
        if n%2==0 and n>30:
            print(n,'Scott');continue
        v,k=min((shadow(n,4,k),k) for k in range(0,n+1,2))
        if v<0:
            print(n,'shadow',k,v);continue
        name=f'c{n}_4'
        assert replay(name)
if __name__=='__main__':census()
