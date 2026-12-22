"""Direct local checks with integer matrices. Run with NumPy."""
import numpy as np
from itertools import product
E=np.eye(27,dtype=int)
def perm(p):
    return E.reshape(3,3,3,27).transpose(*p,3).reshape(27,27)
R=perm((2,0,1))
S=perm((1,0,2))
G=np.array([E,R,R@R,S,R@S,R@R@S])
def trans(x):return x.reshape((3,)*6).swapaxes(2,5).reshape(27,27)
def tr(x):return x.reshape(9,3,9,3).trace(axis1=1,axis2=3)
I=np.eye(9,dtype=int)
swap=I.reshape(3,3,9).transpose(1,0,2).reshape(9,9)
assert np.array_equal([tr(x) for x in G],[3*I,swap,swap,3*swap,I,I])
V=np.kron(np.eye(3,dtype=int),np.eye(3,dtype=int).reshape(9,1))
P=V+S@V
Q=V-S@V
assert np.array_equal(P.T@P,8*np.eye(3))
assert np.array_equal(Q.T@Q,4*np.eye(3))
assert np.array_equal(S@P,P) and np.array_equal(S@Q,-Q)
from pathlib import Path
from runpy import run_path
# Replay the exact proof too, without relying on the import search path.
proof=run_path(str(Path(__file__).with_name("verify15.py")))
partial,regular=proof["partial"],proof["regular"]
X,Y,A,B,C,D=[trans(sum(k*g for (k,_),g in zip(row,G))) for row in partial]
assert np.array_equal(A,P@P.T) and np.array_equal(D,Q@Q.T)
assert np.array_equal(X,4*(E+S)-A) and np.array_equal(Y,2*(E-S)-D)
assert np.array_equal(B.T,C)
sign=1 if np.array_equal(B,P@Q.T) else -1
assert np.array_equal(B,sign*P@Q.T)
assert sign==-1
print('Off-diagonal sign',sign)
def index(x):return next(i for i,g in enumerate(G) if np.array_equal(x,g))
perms={tuple(index(a@(g.T if t else g)@b) for g in G) for a,b,t in product(G,G,[0,1])}
assert len(perms)==72 and all(len({i//3 for i in p[:3]})==1 for p in perms)
for i,j in product(range(6),repeat=2):
    k=index(G[i]@G[j])
    assert k//3==(i//3)^(j//3) and k%3==(i+(-1)**(i//3)*j)%3
    for a,b in product(range(2),repeat=2):
        f,e=regular[2+2*a+b][i]
        assert f==int((a^b)==i//3) and e==((-1)**a*i)%3
print('All local identities passed')

# Supplement the integer checks with direct spectra.
omega=np.exp(2j*np.pi/3)
rep=np.array([[r*omega**p for r,p in row] for row in regular[2:]]).T.reshape(6,2,2)
for i,j in product(range(6),repeat=2):
    assert np.allclose(rep[i]@rep[j],rep[index(G[i]@G[j])],atol=1e-12,rtol=0)
for flag,forms in enumerate([regular,partial]):
    mats=[sum(r*omega**p*g for (r,p),g in zip(row,G)) for row in forms]
    if flag:mats=list(map(trans,mats))
    x,y,a,b,c,d=mats
    for H in [x,y,np.block([[a,b],[c,d]])]:
        assert np.allclose(H,H.T.conj(),atol=1e-12,rtol=0)
        assert np.linalg.eigvalsh(H).min()>=-1e-12
print("Representation products and six PSD controls passed")
