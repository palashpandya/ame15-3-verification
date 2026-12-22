"""Recompute the signed swap sums from the endpoint note."""
from math import comb
def total(n,d,k):
    return sum(comb(n-k,a)*comb(k,b)*(-1)**b*d**(n//2-min(a+b,n-a-b))
               for a in range(n-k+1) for b in range(k+1))
assert total(23,3,20)==-2224
for n,d,k,target in [(59,5,58,1299419776050624),(70,6,70,9935233431624291206400),
                     (83,6,82,60163215135385536789892200)]:
    lo=min((total(n,d,j),j) for j in range(0,n+1,2))
    print(n,d,lo)
    assert lo==(target,k)

# Fifteen-qutrit table and qutrit exclusions up to Scott's bound.
fifteen = [total(15, 3, k) for k in range(0, 16, 2)]
assert fifteen == [321648, 82128, 20400, 5136, 1264, 336, 48, 144]
excluded = [
    n for n in range(2, 24)
    if any(total(n, 3, k) < 0 for k in range(0, n + 1, 2))
]
assert excluded == [8, 12, 13, 14, *range(16, 24)]
print("Fifteen-qutrit shadow numerators:", fifteen)
print("Qutrit shadow exclusions through length 23:", excluded)

# Exact-support correlation weights from the subset-purity identity.
weights = []
for k in range(16):
    total_weight = 3 ** max(0, 2 * k - 15)
    weights.append(total_weight - sum(comb(k, j) * weights[j] for j in range(k)))
assert weights == [1, *([0] * 7), 2, 8, 72, 624, 4692, 38592, 305832, 2453520]
print("Fifteen-qutrit exact-support weights:", weights[8:])
