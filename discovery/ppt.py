from s3 import *
# order e,r,r^2,s,rs,r^2s with s swapping the two unconjugated copies
A=np.array([0,1,1,0,1,1])
D=np.array([0,-1,-1,0,1,1])
B=np.array([0,-1,1,0,1,-1])
C=np.array([0,1,-1,0,1,-1])
X=np.array([1,0,0,1,0,0])*(q+1)-A
Y=np.array([1,0,0,-1,0,0])*(q-1)-D
def mult(v,k,z):
    out=np.zeros(len(hist(k+1)),dtype=np.int64)
    for i,ix in enumerate(step(k)):
        if z[i]:out[ix]+=z[i]*v
    return out
@lru_cache(maxsize=400)
def base(a,b,c):
    k=a+b+2*c
    if c:
        v=base(a,b,c-1)
        return mult(mult(v,k-2,A),k-1,D)-mult(mult(v,k-2,B),k-1,C)
    if b:return mult(base(a,b-1,0),k-1,Y)
    if a:return mult(base(a-1,0,0),k-1,X)
    return np.array([1],dtype=np.int64)
def ppt():
    assert q==3
    for m in range(n+1):
        for c in range((n-m)//2+1):
            for b in range(n-m-2*c+1):
                a=n-m-2*c-b
                J=list(range((b+c)%2,m+1,2))
                if not J:continue
                V=np.zeros((len(J),len(J),len(reps)),dtype=np.int64)
                for u,i in enumerate(J):
                    for z,j in enumerate(J[:u+1]):
                        for d in range(max(0,i+j-m),min(j,i)+1):
                            v=base(a,b,c)
                            for k,key in enumerate([A]*(m-j-i+d)+[C]*(i-d)+[B]*(j-d)+[D]*d,n-m):
                                v=mult(v,k,key)
                            w=np.zeros(len(reps),dtype=np.int64)
                            np.add.at(w,ids,v)
                            V[u,z]+=w*comb(m-j,i-d)*comb(j,d)
                        V[u,z]*=comb(m,j)
                        V[z,u]=V[u,z]
                yield (a,b,c,m),V
