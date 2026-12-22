"""Independent integer polynomial proof. Each of six exponents occupies four bits.
All products have degree at most fifteen, so packed exponent addition has no carry.
"""
from collections import Counter
class P(dict):
    def __add__(self,q):
        r=Counter(self)
        r.update(q)
        return P({k:v for k,v in r.items() if v})
    def __sub__(self,q):return self+(-1)*q
    def __rmul__(self,n):return P({k:n*v for k,v in self.items()})
    def __mul__(self,q):
        r=Counter()
        for i,x in self.items():
            for j,y in q.items():r[i+j]+=x*y
        return P({k:v for k,v in r.items() if v})
    def __pow__(self,n):
        r=P({0:1})
        for _ in range(n):r=r*self
        return r
one=P({0:1})
e,r,t,s,u,v=[P({16**i:1}) for i in range(6)]
def triple(x,y,z):
    f=x+y+z
    g=x*y+y*z+z*x
    a=f**2-3*g
    p=2*f**3-9*f*g+27*x*y*z
    return f,a,p,p**2-2*a**3
E,a,p,l=triple(e,r,t)
F,b,q,h=triple(s,u,v)
X,Y=E+F,E-F
D=a-b
U=[one,a+b,p+q,a**2+4*a*b+b**2,p*(a+4*b)-q*(b+4*a)]
alpha=[46320,556192,755664,4132128,6506500]
beta=[1022336,14728896,26970944,62462400,76636560]
Z=P()
for i,m in enumerate([0,2,3,4,5]):
    Z=Z+((alpha[i]*Y**2*(p+q)+beta[i]*D*(p-q)) if m==3 else (alpha[i]*X*Y+beta[i]*D)*U[i])*Y**(6-m)
O=Y**7*(Z+25309284*Y**2*(l-h)+40401504*(l*(a+7*b)-h*(b+7*a)))
A=r+t+u+v
D=u+v-r-t
B=t-r+u-v
C=r-t+u-v
X,Y=4*(e+s)-A,2*(e-s)-D
T=243*A**10*(49868*Y**3*(A*D+11*B*C)+36361*Y*A**2*(A*D-B*C)+5509*Y**2*A**3+2010*X*A**4)
def collect(poly):
    grouped=Counter()
    for packed,c in poly.items():
        exps=[(packed//16**i)%16 for i in range(6)]
        assert sum(exps)==15
        grouped[tuple(sorted([tuple(sorted(exps[:3])),tuple(sorted(exps[3:]))]))]+=c
    free=Counter()
    value=0
    for ((x,y,z),(u,v,w)),c in grouped.items():
        if z+w<8:
            if c:free[x,y,z,u,v,w]=c
        else:
            h=x+y+w
            value+=c*3**(z+w-min(h,15-h))
    return free,value
f,i=collect(O)
g,j=collect(T)
print('support',len(f),len(g),'fixed',i,j,'sum',i+j)
assert len(f)==34 and f=={k:-v for k,v in g.items()}
assert (i,j)==(-162437100831360,162421843199616)
