"""Independent bounds for the precision supplement via closest rationals."""
from fractions import Fraction as F
def adjacent(d):
    a=sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(384))
    return a,a+F(1,769*d**769)
l,u=adjacent(2)
x,y=adjacent(3)
L,U=4*(l+x),4*(u+y)
B=F(11,2**365)
assert 3<L<U<4 and U-L<F(1,2**755)
for p in (309,484):
    rate=[]
    for e in range(-1,53):
        n=min(2**53-1,int(8*F(2)**e/(L-F(1,2**350))))
        k=(n+1)//2
        s=2**(p-e-2)
        if p==309:
            lo,hi=s*(L-F(11,10*2**360)),s*U
        else:
            r=F(2**12*k*k,(2*k-1)*2**600)
            lo,hi=s*((1-B)*L-r),s*((1-B)*U+r)
        mid=(hi+lo)/2
        near=mid.limit_denominator(n)
        assert not lo <= near <= hi
        rate.append((abs(near-mid)*2/(hi-lo),e))
    val,e=min(rate)
    print("binades passed",p,54,"min centre distance in radii",float(val),"at",e)
j=4606392956247665
m=(j*L*2**257).__floor__()
assert m==(j*U*2**257).__floor__() and m%2==1 and m.bit_length()==311
h=F(m,j*2**257)
assert (1-B)*U+F(1,2**500)<h<(1-B/8)*L-F(1,2**500)
print('crossing', (j+1)//2, 'binade 51 verified')
