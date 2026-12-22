"""Diagnostic AME(6,2) only. Exact stabilizer graph evaluation via Gauss sums."""
from itertools import product,combinations
from collections import Counter
import numpy as np
from substitution import G
edges=[(i,(i+1)%5) for i in range(5)]+[(i,5) for i in range(5)]
psi=np.array([(-1)**sum(x[i]*x[j] for i,j in edges) for x in product(range(2),repeat=6)]).reshape((2,)*6)
for U in combinations(range(6),3):
    K=psi.transpose(*U,*sorted(set(range(6))-set(U))).reshape(8,8)
    assert np.array_equal(K@K.T,8*np.eye(8))
def gauss(poly):
    # Eliminate a product x_i x_j. Sum over x_i forces x_j = linear part.
    sign=1;power=18
    while poly:
        pair=next((v for v in poly if len(v)==2),None)
        if pair is None:return 0
        i,j=pair
        poly.remove(pair)
        L=[b if a==i else a for a,b in (v*2 if len(v)==1 else v for v in poly if i in v)]
        R=[b if a==j else a for a,b in (v*2 if len(v)==1 else v for v in poly if j in v)]
        poly={v for v in poly if i not in v and j not in v}
        for a,b in product(L,R):
            if a==i and b==j:sign*=-1
            else:poly.symmetric_difference_update([tuple(sorted({a,b}-{i,j}))])
        power-=1
    return sign*2**power
def expectation(g):
    poly=set()
    for i,j in edges:
        for t in range(3):
            poly.symmetric_difference_update([(3*i+t,3*j+t)])
            poly.symmetric_difference_update([(3*i+G[g[i]][t],3*j+G[g[j]][t])])
    return gauss({tuple(sorted(v)) for v in poly})
for h,target in [((1,1,1,1,1,1),-1),((0,1,1,2,1,1),1),((0,0,0,2,2,2),4),((0,2,2,2,0,0),4),((1,0,1,2,1,1),1),((2,0,1,1,1,1),2)]:
    from itertools import permutations
    words=set(permutations(np.repeat(np.arange(6),h).tolist()))
    vals=Counter(expectation(g) for g in words)
    g=next(iter(words))
    state=np.kron(np.kron(psi.ravel(),psi.ravel()),psi.ravel()).reshape((2,)*18)
    ref=np.sum(state*state.transpose(*(6*G[g[i]][t]+i for t in range(3) for i in range(6))))
    assert ref==expectation(g)
    v=sum(k*w for k,w in vals.items())/(len(words)*2**12)
    print(h,len(words),v)
    assert v==target
