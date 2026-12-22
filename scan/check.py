"""Exact verifier for rational full three-copy feasible points; every block before compression."""
import numpy as np
from itertools import groupby
import subprocess,sys
def rankpsd(A):
    A=[v[:] for v in A]
    n=len(A);den=1;r=0
    for i in range(n):
        d=A[i][i]
        if d<0:return -1
        if d==0:
            if any(A[i][i+1:]):return -1
            continue
        r+=1
        for j in range(i+1,n):
            for k in range(j,n):
                num=d*A[j][k]-A[i][j]*A[i][k]
                new,rem=divmod(num,den)
                assert rem==0
                A[j][k]=new
        den=d
    return r
def generate(name,power=20):
    n,d=map(int,name[1:].split('_'))
    scale=10**power
    y=np.load(name+'.s.npz')['x']
    x=[scale]+[round(value*scale) for value in y]
    open(name+'.trial','w').write(' '.join(map(str,x))+'\n')
    return replay(name)
def replay(name):
    n,d=map(int,name[1:].split('_'))
    with open(name+'.audit','w') as f:subprocess.run(['./three',str(n),str(d),str(n),'0','check'+name,'1',name+'.trial'],check=True,stderr=f)
    bad=[];blocks=0;dims=0;ranks=0
    for key,seq in groupby((list(map(int,l.split())) for l in open('check'+name+'.rows')),key=lambda z:tuple(z[:5])):
        pt,a,b,c,m=key
        rows=list(seq)
        J=list(range((b+c)%2,m+1,2)) if pt else [j for j in range(m//2+1) if (m-2*j)%3==0 and (2*j<m or (b+c)%2==0)]
        A=[[0]*len(J) for _ in J]
        assert len(rows)==len(J)*(len(J)+1)//2
        for row in rows:
            i,j=map(J.index,row[5:7]);A[i][j]=A[j][i]=row[7]
        blocks+=1;dims+=len(J)
        r=rankpsd(A)
        if r<0:bad.append(key)
        else:ranks+=r
    print(name,blocks,dims,ranks,'failures',len(bad),bad[:4],flush=True)
    return not bad
if __name__=='__main__':
    for s in sys.argv[1:]:
        if s.endswith('.trial'):assert replay(s[:-6])
        else:generate(s)
