from math import comb
from fractions import Fraction as Q
def test(d):
    m=d*d-1
    L=m-1
    u=[Q((-1)**i,comb(L,i)) for i in range(L+1)]
    C=[d*t for t in u]
    assert all((i+1)*C[i]+(L-i)*C[i+1]==0 for i in range(L))
    if d%2:
        assert C[L]!=d
        return 2*m,'C',C[L],d
    A=[2+L*t for t in u]
    assert A[L]==d*d
    assert all((i+1)*A[i]+(L-i)*A[i+1]==2*m for i in range(L))
    Z=[Q(L-2,L+d)+Q(2*d-L,d-1)*t for t in u[1:]]
    assert all((L-j)*Z[j]+j*Z[j-1]+d*Z[L-1-j]==L-A[j]+2*C[j] for j in range(L))
    assert -d not in [(-1)**k*(L-k) for k in range(L)]
    assert Z[-1]==Q(d*(3-d),d-1)
    assert (Z[-1]==d*d-d)==(d==2)
    return 2*m,'B-D',Z[-1],d*d-d
if __name__=='__main__':
    for d in range(2,17):print(d,*test(d))
