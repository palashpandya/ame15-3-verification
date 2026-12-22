"""Odd Scott equality, three-copy recurrence. All calculations rational."""
from fractions import Fraction as Q
from math import comb
def test(d):
    m=d*d+d-1
    u=[Q((-1)**i,comb(m,i)) for i in range(m+1)]
    a=Q(2*d,d+1)
    A=[a-(d-a)*t for t in u]
    assert A[m]==d
    assert A[m-1]==Q(d*(2*d-1),m)
    assert all((i+1)*A[i]+(m-i)*A[i+1]==2*d*d for i in range(m))
    B=[Q(d*(d+2),(d+1)**2)+Q(d,d+1)*t for t in u[1:]]
    assert all((m-i)*B[i]+i*B[i-1]-d*B[m-1-i]==d*d-A[i] for i in range(m))
    assert B[-1]==Q(d,(d+1)**2)!=d
    spectrum=[(-1)**k*(m-k) for k in range(m)]
    assert (d in spectrum)==(d%2==1)
    return 2*m+1,B[-1]
if __name__=='__main__':
    for d in range(2,17):print(d,*test(d))
