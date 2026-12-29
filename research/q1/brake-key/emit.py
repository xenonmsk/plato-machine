"""Emit the finite Lean table using exact rational enclosure arithmetic."""
import sys,json,math,itertools
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from keys import numbers,compare,require
def branch(data,missing):
    if not data:return missing
    mid=len(data)//2
    key,val=data[mid]
    own=f'(if x = {key} then {val} else {missing})'
    if not mid:return own
    left,right=branch(data[:mid],missing),branch(data[mid+1:],missing)
    return f'(if x < {key} then {left}\n else if x = {key} then {val} else {right})'
def prepare(rows):
    codes={};index={};weak={};fail=[]
    for i,k in enumerate(sorted(rows)):
        pair=[]
        for j,phase in enumerate(rows[k]):
            l,h=[math.floor(t*262144) for t in phase[1]]
            require(l==h and 0<=l<262144,'undecided point')
            require(index.setdefault(l,i+1)==i+1,'cross-class overlap')
            a,b=weak.setdefault(l//2,(i,j))
            if a!=i:fail.append([a,b,i,j])
            pair.append(l)
        codes[i]=pair
    require(len(index)==329 and len(codes)==208 and len(fail)==3,'different census')
    return codes,index,fail
rows,d=numbers(Path(sys.argv[1]))
require(d=='2a40da4a8217dd73c5b191da7d3894e587bacc16c3253ebf3a4b00ccedce21aa','input digest')
codes,index,fail=prepare(rows)
a,b,c,e=fail[0]
key=b+1;other=e+1
meta=compare(rows)
meta.update({'witness_set':d,'rows':[(k,codes[i])for i,k in enumerate(sorted(rows))],
             'conflicts_at_17_bits':fail,'occupied_bins':len(index)})
head="""import BrakeFingerprint

/- The finite data identify two 18-bit cells supplied for each catalogue
   row. Physical existence and validity of the input enclosures remain
   explicit external premises. -/
namespace Trisolaris.BrakeClock.Directory
set_option autoImplicit false
set_option maxHeartbeats 20000000
set_option maxRecDepth 65536

def row (x : ℕ) : ℕ × ℕ :=
  """
src=head+branch([(k,f'({v[0]}, {v[1]})')for k,v in codes.items()],'(0,0)')+'\n\ndef owner (x : ℕ) : ℕ :=\n  '+branch(sorted(index.items()),'0')+'''

def Good (i : ℕ) : Prop :=
  owner (row i).1 = i+1 ∧ owner (row i).2 = i+1

def check : ℕ → Bool
  | 0 => true
  | i+1 => check i && decide (owner (row i).1 = i+1 ∧ owner (row i).2 = i+1)

theorem sound {n : ℕ} (h : check n = true) : ∀ i, i < n → Good i := by
  induction n with
  | zero => intro i hi;omega
  | succ n ih =>
    rw [check,Bool.and_eq_true,decide_eq_true_eq] at h
    intro i hi
    rcases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hi) with eq|lt
    · exact eq.symm ▸ (show Good n from h.2)
    · exact ih h.1 i lt

theorem verified : check 208 = true := by decide +kernel

''' + f'''theorem fewer_bits_collide :
    (row {a}).{key} / 2 = (row {c}).{other} / 2 ∧
    (row {a}).{key} ≠ (row {c}).{other} := by decide +kernel
''' + '''
theorem pairwise_distinct (q v : Fin 208 → Motion) (T : Fin 208 → ℝ)
    (released : ∀ i, Release (q i) (v i))
    (least : ∀ i, Least (q i) (T i))
    (data : ∀ i, fingerprint (q i 0) = (row i.val).1 ∧
      fingerprint (q i (T i/2)) = (row i.val).2) :
    ∀ i j, i ≠ j → ¬ Same (q i) (q j) := by
  intro i j ne' same
  have hi := sound verified i.val i.isLt
  have hj := sound verified j.val j.isLt
  have u := either_print (released i) (released j) (least i) same
  rw [(data j).1,(data i).1,(data i).2] at u
  apply ne'
  apply Fin.ext
  apply Nat.succ.inj
  rcases u with h|h
  · exact hi.1.symm.trans ((congrArg owner h.symm).trans hj.1)
  · exact hi.2.symm.trans ((congrArg owner h.symm).trans hj.1)

#print axioms verified
#print axioms fewer_bits_collide
#print axioms pairwise_distinct
end Trisolaris.BrakeClock.Directory
'''
print('Pinned',d,'occupied',len(index),'rows',len(codes),'17-bit collisions',fail)
for fn,v in [('BrakeDirectory.lean',src),('table.json',json.dumps(meta,indent=2)+'\n')]:
    dst=Path(fn)
    if dst.is_file():require(dst.read_text()==v,'mismatched '+fn)
    else:dst.write_text(v)
