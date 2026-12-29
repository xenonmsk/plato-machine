"""Finite bounds in Thin.md. The structural proof is separate."""
from math import comb
from itertools import product
if not __debug__:
    raise RuntimeError("enable assertions")
for B,K,limit in [(11,5,28),(10,4,21),(8,4,14)]:
    exceptions=set()
    largest=0
    for m in range(1+B//2):
        for v in range(B-2*m+1):
            for r in range(min(K,comb(v,2))+1):
                for triangle in range(1+int(r>=3)):
                    t=min(r,max(0,v-1-(comb(v,2)>r)))
                    if 2*r>v:
                        t=min(t,r-1)
                    if r==3 and triangle:
                        t=min(t,2)
                    q=m+r+int(r<K and triangle)
                    bound=q*(m+t+1)//2
                    largest=max(largest,bound)
                    if bound>limit:
                        assert B==8 and bound==15 and q==6 and m+t==4 and m==2
                        if r==4:
                            assert 4*4*2-r>B*v-2*r
                        exceptions.add(r)
    assert exceptions==({3,4} if B==8 else set())
    print(B,K,'raw bound',largest,'exceptional residual sizes',sorted(exceptions))
caps=[46,44,41,36,32,27,24,21]+[19]*6
for a,u in [(2,42),(3,37),(5,28)]:
    d=13-a
    assert all(4*(u-s)>d*(s-a) for s in range(a,13))
    print(a,d,u-13,d*d-4*(u-13))
maxsum=lambda p:max(caps[a]+caps[b] for a,b in product(range(14),repeat=2) if a+b>=p)
assert maxsum(7)==68 and maxsum(6)>68
print("seven pure vertices",maxsum(7),"six",maxsum(6))
