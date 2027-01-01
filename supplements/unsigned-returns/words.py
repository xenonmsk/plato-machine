from pathlib import Path
from itertools import permutations
if not __debug__: raise RuntimeError("Enable assertions")
W="21231232321321"
A=Path("sector.txt").read_text().splitlines()[4]
assert len(A)==26 and A=="32323123131321323231231313"
assert W[7:]+W[:7]==W.translate(str.maketrans("123","321"))
assert A.translate(str.maketrans("123","132"))==(W*3)[5:31]
for n in range(1,21):
    possible=set()
    for perm in permutations("123"):
        a=A.translate(str.maketrans("123","".join(perm)))
        for i in range(len(a)-n+1):
            for sign in (-1,1):
                possible.add((a[i:i+n],sign*(-1)**i))
    assert all(((W*3)[i:i+n],s) in possible for i in range(14) for s in (-1,1))
u="21231232321"
assert u+" nodes " in Path("seam.txt").read_text()
s=u[:0:-1]+u
assert s[3:-4]==W[7:]+W[:7] and s[:7]==s[-7:]=="1232321"
print("All 14 offsets and both signs through length 20. Padded radial seam passes.")
