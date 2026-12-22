"""Diagnostic full S3^n positive-type relaxation, odd n, pure AME."""
import sys
import numpy as np
from math import comb
from itertools import product
from functools import lru_cache
n,q=map(int,sys.argv[1:3])
assert n%2 and 3<=q and n<=15
@lru_cache(None)
def hist(k,d=6):
    if d==1:return [(k,)]
    return [(x,)+h for x in range(k+1) for h in hist(k-x,d-1)]
# S3 = rotations r^i then reflections r^i s.
def mul(i,j):return (i+(-1)**(i//3)*j)%3+3*((i//3)^(j//3))
def inv(i):return (-i)%3 if i<3 else i
perms=sorted({tuple(mul(a,mul(inv(i) if t else i,b)) for i in range(6))
              for a,b,t in product(range(6),range(6),range(2))})
H=hist(n)
canonical=np.arange(len(H))
lookup={h:i for i,h in enumerate(H)}
for p in perms:
    canonical=np.minimum(canonical,[lookup[tuple(h[i] for i in p)] for h in H])
reps,ids=np.unique(canonical,return_inverse=True)
fixed={}
for k,r in enumerate(reps):
    h=H[r]
    if max(h)>n//2:
        i=h.index(max(h))
        fixed[k]=2*(sum(h[3*(i//3):3*(i//3)+3])-h[i])+sum(h[3*(1-i//3):3*(1-i//3)+3])
    for i,j in product(range(3),range(3,6)):
        m=n-h[i]-h[j]
        if m<=n//2:
            swaps=h[j]+sum(h[:3])-h[i]
            e=m+min(swaps,n-swaps)
            assert fixed.setdefault(k,e)==e
free=sorted(set(range(len(reps)))-fixed.keys())
@lru_cache(None)
def step(k):
    idx={h:i for i,h in enumerate(hist(k+1))}
    return [np.array([idx[h[:i]+(h[i]+1,)+h[i+1:]] for h in hist(k)]) for i in range(6)]
# Fourier coefficient polynomials over Z[w], w^2+w+1=0.
# X,Y are scalar trivial/sign. A,B,C,D entries of the standard matrix.
def times(v,k,key):
    out=np.zeros((len(hist(k+1)),2),dtype=np.int64)
    a,b=v.T
    for i,ix in enumerate(step(k)):
        if key in 'XY':
            out[ix]+=(-1 if key=='Y' and i>=3 else 1)*v
        elif (key in 'BC')==(i>=3):
            j=(i if key in 'AB' else -i)%3
            out[ix]+=v if j==0 else np.column_stack((-b,a-b) if j==1 else (b-a,-a))
    return out
@lru_cache(maxsize=400)
def scalar(a,b,c):
    k=a+b+2*c
    if c:
        v=scalar(a,b,c-1)
        return times(times(v,k-2,'A'),k-1,'D')-times(times(v,k-2,'B'),k-1,'C')
    if b:return times(scalar(a,b-1,0),k-1,'Y')
    if a:return times(scalar(a-1,0,0),k-1,'X')
    return np.array([[1,0]],dtype=np.int64)
def blocks():
    for m in range(n+1):
        for c in range((n-m)//2+1):
            for b in range(n-m-2*c+1):
                a=n-m-2*c-b
                sign=(-1)**(b+c)
                J=[j for j in range(m//2+1) if (m-2*j)%3==0 and (2*j<m or sign==1)]
                if not J:continue
                V=np.zeros((len(J),len(J),len(reps)),dtype=np.int64)
                # rows in symmetric power, column j = (Ax+Cy)^(m-j)(Bx+Dy)^j
                for u,i in enumerate(J):
                    for z,j in enumerate(J[:u+1]):
                        for t in sorted({j,m-j}):
                            for d in range(max(0,i+t-m),min(t,i)+1):
                                v=scalar(a,b,c)
                                for k,key in enumerate('A'*(m-t-i+d)+'C'*(i-d)+'B'*(t-d)+'D'*d,n-m):
                                    v=times(v,k,key)
                                w=np.zeros((len(reps),2),dtype=np.int64)
                                np.add.at(w,ids,v)
                                assert not w[:,1].any()
                                V[u,z]+=w[:,0]*comb(m-t,i-d)*comb(t,d)*(1 if j==t else sign)
                        # normalize by number of output strings via congruence
                        V[u,z]*=comb(m,j)*(2 if 2*i<m else 1)
                        V[z,u]=V[u,z]
                yield (a,b,c,m),V
if __name__=='__main__':
    import cvxpy as cp
    print(len(reps),len(fixed),len(free),flush=True)
    bs=list(blocks())
    from ppt import ppt
    bs+=list(ppt())
    x=cp.Variable(len(free))
    t=cp.Variable()
    constraints=[]
    for label,V in bs:
        s=len(V)
        F=V.reshape(s*s,-1)
        h=F[:,list(fixed)]@np.array([q**(-e) for e in fixed.values()])
        L=F[:,free]*q**(-n)
        scale=np.maximum(1,np.abs(h.reshape(s,s).diagonal()))
        den=np.sqrt(np.outer(scale,scale)).ravel()
        M=cp.reshape(h/den+(L/den[:,None])@x,(s,s),order='C')
        constraints.append(M-t*np.eye(s)>>0)
    print(len(bs),'blocks',flush=True)
    prob=cp.Problem(cp.Maximize(t),constraints)
    prob.solve(solver='CLARABEL',tol_gap_abs=1e-11,tol_feas=1e-11,tol_gap_rel=1e-11)
    print(prob.status,t.value)
    if x.value is not None: np.savetxt(f'ppt-{n}-{q}.txt',x.value)
    for k in np.argsort([-np.trace(y.dual_value) for y in constraints])[:12]:
        print(k,bs[k][0],np.trace(constraints[k].dual_value),np.linalg.eigvalsh(constraints[k].dual_value))
    np.savez(f'/tmp/dual_s3_{n}.npz',**{str(k):y.dual_value for k,y in enumerate(constraints)})
    np.savez(f'/tmp/mat_s3_{n}.npz',**{str(k):v for k,(_,v) in enumerate(bs)})
