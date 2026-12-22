"""Small diagnostics for the operator identity in DIVISIBILITY.md."""
from itertools import combinations
from math import comb
import numpy as np
rng=np.random.default_rng(59)
def check(K,direct=True):
    d,D,_=K.shape
    L=K.conj().transpose(0,2,1)
    assert np.allclose((L@K).sum(axis=0),d*np.eye(D))
    assert np.allclose((K@L).sum(axis=0),d*np.eye(D))
    T=(K[:,None,None]@L[None,:,None])@K[None,None,:]
    U=T.swapaxes(0,2)
    f=np.vdot(T,U).real/(d*d*D)
    if direct:
        psi=K/np.sqrt(d*D)
        raw=np.einsum('abc,def,ghi->abcdefghi',psi,psi,psi)
        checkf=np.vdot(raw,raw.transpose(0,7,5,3,1,8,6,4,2)).real*d*D*D
        assert abs(f-checkf)<1e-10
    H=np.eye(d)[:,:,None,None,None]*K[None,None,:]
    H=H+H.swapaxes(0,2)
    e=(T+U)/2-H*d/(d+1)
    assert abs(np.vdot(e,e).real-d*d*D*(f-d*(3-d)/(d+1))/2)<1e-8
    return f
for d in range(2,6):
    D=3
    K=np.linalg.qr(rng.normal(size=(d,D,D))+1j*rng.normal(size=(d,D,D)))[0]
    print('unitary slices',d,check(K))
def wedge(d):
    k=(d+1)//2
    inputs=list(combinations(range(d),k))
    outputs=list(combinations(range(d),k-1))
    D=len(inputs);assert D==len(outputs)
    V=np.zeros((d,D,D),int)
    for i,U in enumerate(inputs):
        for h,a in enumerate(U):
            V[a,outputs.index(U[:h]+U[h+1:]),i]=(-1)**h
    L=V.transpose(0,2,1)
    T=(V[:,None,None]@L[None,:,None])@V[None,None,:]
    H=np.eye(d,dtype=int)[:,:,None,None,None]*V[None,None,:]
    assert np.array_equal(T+T.swapaxes(0,2),H+H.swapaxes(0,2))
    assert np.array_equal((L@V).sum(axis=0),k*np.eye(D))
    return V*np.sqrt(d/k)
for d in (3,5,7):
    f=check(wedge(d),direct=d==3)
    print('exterior slices',d,f)
    assert abs(f-d*(3-d)/(d+1))<1e-10
for t in range(2,201):
    d=2*t+1
    assert pow(d,d*d+d-1,comb(d,t+1))!=0
s=sum(comb(3,a)*comb(20,b)*(-1)**b*3**(11-min(a+b,23-a-b)) for a in range(4) for b in range(21))
print('23-qutrit shadow numerator',s)
assert s<0
