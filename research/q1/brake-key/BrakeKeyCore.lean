import ClockSimilarity
import Mathlib.Tactic.FinCases
import Mathlib.Data.Fin.VecNotation

/-!
# Deciding a released orbit by either of two triangles

The phase, relabelling, metric similarity and time reversal must be fixed
for the whole motion. The triangle at one brake of the second orbit
may be compared with the two brake triangles of the first orbit.
-/
namespace Trisolaris.BrakeClock
open Set Filter Function
open scoped Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 3200000
set_option maxRecDepth 15000

noncomputable def squareSeparation (x y : Plane) : ℝ :=
  (x 0-y 0)^2+(x 1-y 1)^2

theorem squareSeparation_eq (x y : Plane) :
    separation x y ^ 2 = squareSeparation x y := by
  unfold separation squareSeparation
  exact Real.sq_sqrt (add_nonneg (sq_nonneg _) (sq_nonneg _))

theorem similarity_sq {F : Plane ≃ Plane} {s : ℝ}
    (hF : ∀ x y, separation (F x) (F y) = s^2*separation x y)
    (x y : Plane) : squareSeparation (F x) (F y) = s^4*squareSeparation x y := by
  rw [← squareSeparation_eq (F x) (F y), ← squareSeparation_eq x y, hF]
  ring

def originPlane : Plane := fun _ => 0
def basisPlane (k : Fin 2) : Plane := fun l => if l=k then 1 else 0

theorem coordinate_from_distances (x : Plane) (k : Fin 2) :
    2*x k = squareSeparation x originPlane-squareSeparation x (basisPlane k)+1 := by
  fin_cases k <;> norm_num [squareSeparation, originPlane, basisPlane] <;> ring

/-- Derive affineness for the actual spatial equivalence in the admitted
statement, without assuming that this arbitrary equivalence is linear. -/
theorem metric_similarity_affine_coordinates {F : Plane ≃ Plane} {s : ℝ}
    (hF : ∀ x y, separation (F x) (F y) = s^2*separation x y) :
    ∃ c A B : Plane, ∀ x k, F x k = c k+A k*x 0+B k*x 1 := by
  let u := F.symm originPlane
  let v : Fin 2 → Plane := fun k => F.symm (basisPlane k)
  refine ⟨fun k => (s^4*(squareSeparation u originPlane-
    squareSeparation (v k) originPlane)+1)/2,
    fun k => s^4*(v k 0-u 0),fun k => s^4*(v k 1-u 1),?_⟩
  intro x k
  have ha := similarity_sq hF x (F.symm originPlane)
  have hb := similarity_sq hF x (F.symm (basisPlane k))
  simp only [Equiv.apply_symm_apply] at ha hb
  have hc := coordinate_from_distances (F x) k
  rw [ha,hb] at hc
  change 2*F x k = s^4*squareSeparation x u-s^4*squareSeparation x (v k)+1 at hc
  simp only [squareSeparation, originPlane] at hc ⊢
  linarith only [hc,
    show s^4*((x 0-u 0)^2+(x 1-u 1)^2)-
        s^4*((x 0-v k 0)^2+(x 1-v k 1)^2) =
      s^4*(u 0^2+u 1^2-(v k 0^2+v k 1^2))+
        2*(s^4*(v k 0-u 0)*x 0+s^4*(v k 1-u 1)*x 1) by ring]

variable {q v p w : Motion} {b s T : ℝ} {F : Plane ≃ Plane} {σ : Equiv.Perm (Fin 3)}

theorem unique_release (hq : Release q v) (hp : Release p w)
    (same : q 0 = p 0) : q = p := by
  let X : ℝ → Inertial := fun t => (q t, v t)
  let Y : ℝ → Inertial := fun t => (p t, w t)
  have dx (t : ℝ) : HasDerivAt X (inertialField (X t)) t := by
    have a : HasDerivAt q (v t) t :=
      hasDerivAt_pi.mpr fun i => hasDerivAt_pi.mpr (hq.pos t i)
    have b : HasDerivAt v (acceleration q t) t :=
      hasDerivAt_pi.mpr fun i => hasDerivAt_pi.mpr (hq.vel t i)
    exact a.prodMk b
  have dy (t : ℝ) : HasDerivAt Y (inertialField (Y t)) t := by
    have a : HasDerivAt p (w t) t :=
      hasDerivAt_pi.mpr fun i => hasDerivAt_pi.mpr (hp.pos t i)
    have b : HasDerivAt w (acceleration p t) t :=
      hasDerivAt_pi.mpr fun i => hasDerivAt_pi.mpr (hp.vel t i)
    exact a.prodMk b
  let S := {t | X t = Y t}
  have xcont : Continuous X := continuous_iff_continuousAt.mpr fun u => (dx u).continuousAt
  have ycont : Continuous Y := continuous_iff_continuousAt.mpr fun u => (dy u).continuousAt
  have hclosed : IsClosed S := isClosed_eq xcont ycont
  have hopen : IsOpen S := by
    refine isOpen_iff_mem_nhds.mpr ?_
    intro u hu
    change X u = Y u at hu
    obtain ⟨K,U,hU,hk⟩ := (inertial_smooth (X u) (hq.safe u)).exists_lipschitzOnWith
    have a : ∀ᶠ s in 𝓝 u, X s ∈ U := xcont.continuousAt hU
    have c : ∀ᶠ s in 𝓝 u, Y s ∈ U := ycont.continuousAt (hu ▸ hU)
    exact ODE_solution_unique_of_eventually (v:=fun _ => inertialField) (s:=fun _ => U)
      (Eventually.of_forall fun _ => hk) (a.mono fun t ht => ⟨dx t,ht⟩)
      (c.mono fun t ht => ⟨dy t,ht⟩) hu
  have hv : v 0 = 0 := funext fun i => funext fun k => hq.start i k
  have hw : w 0 = 0 := funext fun i => funext fun k => hp.start i k
  have z : 0 ∈ S := by simp [S,X,Y,hv,hw,same]
  have all : S = univ := IsClopen.eq_univ ⟨hclosed,hopen⟩ ⟨0,z⟩
  funext t
  exact congrArg Prod.fst (show X t = Y t from show t ∈ S from all.symm ▸ mem_univ t)

def lift (q : Motion) (b s : ℝ) (F : Plane ≃ Plane) (σ : Equiv.Perm (Fin 3)) : Motion :=
  fun t i => F (q (b+t/s^3) (σ i))

theorem lift_acceleration (_hs : 0 < s)
    (hF : ∀ x y, separation (F x) (F y) = s^2*separation x y)
    {c A B : Plane} (lin : ∀ x k, F x k = c k+A k*x 0+B k*x 1)
    (q : Motion) (b : ℝ) (σ : Equiv.Perm (Fin 3)) (t : ℝ) (i : Fin 3) (k : Fin 2) :
    acceleration (lift q b s F σ) t i k =
      (A k*acceleration q (b+t/s^3) (σ i) 0+B k*acceleration q (b+t/s^3) (σ i) 1)/s^6 := by
  let u := b+t/s^3
  let fi (r : Fin 2) (j : Fin 3) :=
    if j = σ i then (0:ℝ) else (q u j r-q u (σ i) r)/separation (q u j) (q u (σ i))^3
  have step (r : Fin 2) : acceleration q u (σ i) r = ∑ j, fi r (σ j) :=
    (Equiv.sum_comp σ (fi r)).symm
  rw [step 0, step 1, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib,
    Finset.sum_div]
  unfold acceleration
  apply Finset.sum_congr rfl
  intro j _
  by_cases h : j = i
  · simp [h,fi]
  · have hj := σ.injective.ne h
    simp only [lift,fi,u,if_neg h,if_neg hj,hF,lin]
    ring

theorem lift_release (hq : Release q v) (hb : b ∈ resting v) (hs : 0 < s)
    (hF : ∀ x y, separation (F x) (F y) = s^2*separation x y)
    (σ : Equiv.Perm (Fin 3)) : ∃ z, Release (lift q b s F σ) z := by
  obtain ⟨c,A,B,lin⟩ := metric_similarity_affine_coordinates hF
  let z : Motion := fun t i k =>
    (A k*v (b+t/s^3) (σ i) 0+B k*v (b+t/s^3) (σ i) 1)/s^3
  have clock (t : ℝ) : HasDerivAt (fun r => b+r/s^3) (1/s^3) t :=
    ((hasDerivAt_id' t).div_const (s^3)).const_add b
  refine ⟨z,⟨?_,?_,?_,?_⟩⟩
  · intro t i j ne'
    simp only [lift,hF]
    exact mul_pos (pow_pos hs _) (hq.safe _ _ _ (σ.injective.ne ne'))
  · intro t i k
    have pos (l : Fin 2) := (hq.pos (b+t/s^3) (σ i) l).comp t (clock t)
    have h := (((pos 0).const_mul (A k)).add ((pos 1).const_mul (B k))).const_add (c k)
    simp only [lift,z,lin,add_assoc]
    convert! h using 1
    ring
  · intro t i k
    have vel (l : Fin 2) := (hq.vel (b+t/s^3) (σ i) l).comp t (clock t)
    have h := (((vel 0).const_mul (A k)).add ((vel 1).const_mul (B k))).div_const (s^3)
    rw [lift_acceleration hs hF lin]
    dsimp [z]
    convert! h using 1
    ring
  · intro i k
    simp [z,hb (σ i) 0,hb (σ i) 1]

def Similar (x y : Fin 3 → Plane) : Prop :=
  ∃ (s : ℝ) (F : Plane ≃ Plane) (σ : Equiv.Perm (Fin 3)),
    0 < s ∧ (∀ u v, separation (F u) (F v) = s^2*separation u v) ∧
    ∀ i, y i = F (x (σ i))

theorem from_triangle (rq : Release q v) (rp : Release p w)
    (hb : b ∈ resting v) (match' : Similar (q b) (p 0)) : Same q p := by
  obtain ⟨a,G,π',ha,hG,start⟩ := match'
  obtain ⟨u,hu⟩ := lift_release rq hb ha hG π'
  have he : lift q b a G π' 0 = p 0 := by
    funext i
    simpa [lift] using (start i).symm
  have same := unique_release hu rp he
  refine ⟨a,G,π',b,1,ha,Or.inl rfl,hG,?_⟩
  intro t i
  rw [← same]
  simp [lift]

theorem at_either_brake (rq : Release q v) (rp : Release p w)
    (hq : Least q T) :
    Same q p ↔ Similar (q 0) (p 0) ∨ Similar (q (T/2)) (p 0) := by
  constructor
  · rintro ⟨a,G,π',c,d,ha,hd,hG,eq⟩
    have witness : Similar (q c) (p 0) :=
      ⟨a,G,π',ha,hG,fun i => by simpa using eq 0 i⟩
    obtain ⟨m,hm⟩ := (rest_lattice rq hq c).mp (shift_rest ha hd eq rq rp)
    have div2 : m = 2*(m/2) ∨ m = 2*(m/2)+1 := by omega
    have per := hq.2.1.int_mul (m/2)
    rcases div2 with h|h
    · left
      have cast : (m:ℝ) = 2*((m/2 : ℤ):ℝ) := by exact_mod_cast h
      rw [hm,cast,show 2*((m/2 : ℤ):ℝ)*(T/2) = 0 + ((m/2 : ℤ):ℝ)*T by ring,per] at witness
      exact witness
    · right
      have cast : (m:ℝ) = 2*((m/2 : ℤ):ℝ)+1 := by exact_mod_cast h
      rw [hm,cast,show (2*((m/2 : ℤ):ℝ)+1)*(T/2) = T/2 + ((m/2 : ℤ):ℝ)*T by ring,per] at witness
      exact witness
  · rintro (hit|hit)
    · exact from_triangle rq rp rq.start hit
    · exact from_triangle rq rp ((first_return rq (T/2)).mp
        (by rwa [show 2*(T/2)=T by ring])).2.1 hit

#print axioms unique_release
#print axioms lift_acceleration
#print axioms lift_release
#print axioms from_triangle
#print axioms at_either_brake
end
end Trisolaris.BrakeClock
