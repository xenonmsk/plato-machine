import Mathlib.Analysis.ODE.ExistUnique
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Topology.DiscreteSubset
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.Ring.Periodic
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Brake instants and the least labelled period

Equal unit masses in the Newtonian plane. The solution is defined on the real
line, has no collisions, and has zero velocities at time zero. The results
apply to a given motion and do not certify any numerical initial condition.

* rest_iff and first_return certify periods by checking simultaneous stops.
* exists_least extracts a least period from any given positive period.
* period_lattice and rest_lattice identify all periods and all brakes.

The proofs use uniqueness off the collision set and the isolation of rest times.
No argument here distinguishes the periods of two different solutions.
-/

namespace Trisolaris
open Set Filter Function
open scoped Topology
set_option autoImplicit false
set_option maxHeartbeats 2100000

abbrev Plane := Fin 2 → ℝ
abbrev Motion := ℝ → Fin 3 → Plane

noncomputable def separation (x y : Plane) : ℝ :=
  Real.sqrt ((x 0 - y 0)^2 + (x 1 - y 1)^2)

noncomputable def acceleration (q : Motion) (t : ℝ) (i : Fin 3) (k : Fin 2) : ℝ :=
  ∑ j : Fin 3, if j = i then 0 else
    (q t j k - q t i k) / (separation (q t j) (q t i))^3

theorem newton_some_acceleration_nonzero {q : Motion} {t : ℝ}
    (hc : ∀ i j, i ≠ j → 0 < separation (q t i) (q t j)) :
    ∃ i k, acceleration q t i k ≠ 0 := by
  have hn : (0 : Fin 3) ≠ 1 := by decide
  have hh : ∃ k : Fin 2, q t 0 k ≠ q t 1 k := by
    by_contra h
    push Not at h
    have H := hc 0 1 hn
    simp [separation, h 0, h 1] at H
  obtain ⟨k,hk⟩ := hh
  obtain ⟨i,_,hmax⟩ := Finset.exists_max_image (Finset.univ : Finset (Fin 3))
    (fun j => q t j k) Finset.univ_nonempty
  have hlt : ∃ j, q t j k < q t i k := by
    have h0 := hmax 0 (Finset.mem_univ _)
    have h1 := hmax 1 (Finset.mem_univ _)
    by_cases h : q t 0 k < q t i k
    · exact ⟨0,h⟩
    · exact ⟨1,by
        have h0' : q t 0 k = q t i k := le_antisymm h0 (not_lt.mp h)
        have h1' : q t 1 k ≠ q t i k := by simpa [← h0'] using hk.symm
        exact lt_of_le_of_ne h1 h1'⟩
  obtain ⟨j,hj⟩ := hlt
  let f : Fin 3 → ℝ := fun l =>
    if l = i then 0 else (q t l k-q t i k)/separation (q t l) (q t i)^3
  have hnon (l : Fin 3) : f l ≤ 0 := by
    by_cases hl : l=i
    · simp [f,hl]
    · have hq := hmax l (Finset.mem_univ _)
      simp only [f, if_neg hl]
      exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hq) (pow_nonneg (hc l i hl).le 3)
  have hjne : j ≠ i := fun e => (ne_of_lt hj) (congrArg (fun l => q t l k) e)
  have hjneg : f j < 0 := by
    simp only [f, if_neg hjne]
    exact div_neg_of_neg_of_pos (sub_neg.mpr hj) (pow_pos (hc j i hjne) 3)
  have h0 : (∑ l ∈ (Finset.univ : Finset (Fin 3)).erase j, f l) ≤ 0 :=
    Finset.sum_nonpos (fun l _ => hnon l)
  have hsum : (∑ l ∈ (Finset.univ : Finset (Fin 3)).erase j, f l)+f j = ∑ l : Fin 3,f l :=
    Finset.sum_erase_add _ _ (Finset.mem_univ j)
  refine ⟨i,k,ne_of_lt ?_⟩
  change (∑ l : Fin 3, f l) < 0
  linarith

def resting (v : Motion) : Set ℝ := {t | ∀ i k, v t i k = 0}

/-- Finiteness of simultaneous inertial rests in any compact interval is already
enough for the infinity-of-classes argument; uniqueness is not needed here. -/
theorem finite_newton_rests {q v : Motion}
    (hc : ∀ t i j, i ≠ j → 0 < separation (q t i) (q t j))
    (hd : ∀ t i k, HasDerivAt (fun u => v u i k) (acceleration q t i k) t)
    (a b : ℝ) : (Icc a b ∩ resting v).Finite := by
  have hclose : IsClosed (resting v) := by
    have hEq : resting v = ⋂ i : Fin 3, ⋂ k : Fin 2, {t : ℝ | v t i k = 0} := by
      ext t
      simp only [resting, mem_ofPred_eq, mem_iInter]
    rw [hEq]
    exact isClosed_iInter fun i => isClosed_iInter fun k =>
      isClosed_singleton.preimage (continuous_iff_continuousAt.mpr fun t => (hd t i k).continuousAt)
  apply (isCompact_Icc.inter_right hclose).finite
  rw [isDiscrete_iff_nhdsNE]
  intro t _
  obtain ⟨i,k,hne⟩ := newton_some_acceleration_nonzero (hc t)
  have he : ∀ᶠ u in 𝓝[≠] t, v u i k ≠ 0 := (hd t i k).eventually_ne hne
  have h1 : ∀ᶠ u in 𝓝[≠] t ⊓ 𝓟 (Icc a b ∩ resting v), v u i k ≠ 0 :=
    he.filter_mono inf_le_left
  have h2 : ∀ᶠ u in 𝓝[≠] t ⊓ 𝓟 (Icc a b ∩ resting v), v u i k = 0 := by
    refine (Filter.eventually_principal.mpr ?_).filter_mono inf_le_right
    intro u hu
    exact hu.2 i k
  simpa using h1.and h2

theorem velocity_has_position_period {q v : Motion} {P : ℝ}
    (hq : ∀ t i k, HasDerivAt (fun u => q u i k) (v t i k) t)
    (hP : Periodic q P) : Periodic v P := by
  intro t
  funext i k
  have he : (fun x => q (x+P) i k) = (fun x => q x i k) := by
    funext x
    rw [hP x]
  have h : HasDerivAt (fun x => q (x+P) i k) (v (t+P) i k) t := by
    simpa [Function.comp_def] using (hq (t+P) i k).comp t ((hasDerivAt_id t).add_const P)
  rw [he] at h
  exact h.unique (hq t i k)

noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2100000

abbrev Positions := Fin 3 → Plane
abbrev Inertial := Positions × Positions

def inertialField (p : Inertial) : Inertial :=
  (p.2,acceleration (fun _ => p.1) 0)

theorem inertial_smooth (p : Inertial)
    (hc : ∀ i j, i ≠ j → 0 < separation (p.1 i) (p.1 j)) :
    ContDiffAt ℝ 1 inertialField p := by
  refine contDiffAt_snd.prodMk ?_
  apply contDiffAt_pi.mpr
  intro i
  apply contDiffAt_pi.mpr
  intro k
  change ContDiffAt ℝ 1 (fun q : Inertial => ∑ j : Fin 3, if j=i then (0:ℝ) else
    (q.1 j k - q.1 i k)/(separation (q.1 j) (q.1 i))^3) p
  apply ContDiffAt.sum
  intro j _
  by_cases hj : j=i
  · simp only [if_pos hj]; exact contDiffAt_const
  simp only [if_neg hj]
  have hpos := hc j i hj
  apply ContDiffAt.div
  · fun_prop
  · apply ContDiffAt.pow
    unfold separation
    apply ContDiffAt.sqrt
    · fun_prop
    · exact (Real.sqrt_pos.mp hpos).ne'
  · exact pow_ne_zero _ hpos.ne'

theorem brake_symmetry {q v : Motion}
    (hc : ∀ t i j, i ≠ j → 0 < separation (q t i) (q t j))
    (hq : ∀ t i k, HasDerivAt (fun u => q u i k) (v t i k) t)
    (hv : ∀ t i k, HasDerivAt (fun u => v u i k) (acceleration q t i k) t)
    {b : ℝ} (hb : b ∈ resting v) (t : ℝ) :
    q (2*b-t) = q t ∧ v (2*b-t) = -v t := by
  let X : ℝ → Inertial := fun s => (q s,v s)
  let Y : ℝ → Inertial := fun s => (q (2*b-s),-v (2*b-s))
  have dq (s : ℝ) : HasDerivAt q (v s) s :=
    hasDerivAt_pi.mpr fun i => hasDerivAt_pi.mpr (hq s i)
  have dv (s : ℝ) : HasDerivAt v (acceleration q s) s :=
    hasDerivAt_pi.mpr fun i => hasDerivAt_pi.mpr (hv s i)
  have dx (s : ℝ) : HasDerivAt X (inertialField (X s)) s :=
    (dq s).prodMk (dv s)
  have dy (s : ℝ) : HasDerivAt Y (inertialField (Y s)) s := by
    have d : HasDerivAt (fun u : ℝ => 2*b-u) (-1) s := by
      simpa using (hasDerivAt_id' s).const_sub (2*b)
    have h₁ : HasDerivAt (fun u => q (2*b-u)) (-v (2*b-s)) s := by
      simpa [Function.comp_def] using (dq (2*b-s)).scomp s d
    have h₂ : HasDerivAt (fun u => -v (2*b-u)) (acceleration q (2*b-s)) s := by
      simpa [Function.comp_def] using! ((dv (2*b-s)).scomp s d).neg
    exact h₁.prodMk h₂
  let S := {s | X s = Y s}
  have xcont : Continuous X := continuous_iff_continuousAt.mpr fun u => (dx u).continuousAt
  have ycont : Continuous Y := continuous_iff_continuousAt.mpr fun u => (dy u).continuousAt
  have hclosed : IsClosed S := isClosed_eq xcont ycont
  have hopen : IsOpen S := by
    refine isOpen_iff_mem_nhds.mpr ?_
    intro u hu
    change X u=Y u at hu
    obtain ⟨K,U,hU,hk⟩ := (inertial_smooth (X u) (hc u)).exists_lipschitzOnWith
    have a : ∀ᶠ s in 𝓝 u, X s ∈ U := xcont.continuousAt hU
    have c : ∀ᶠ s in 𝓝 u, Y s ∈ U := ycont.continuousAt (hu ▸ hU)
    exact ODE_solution_unique_of_eventually (v:=fun _ => inertialField) (s:=fun _ => U)
      (Eventually.of_forall fun _ => hk) (a.mono fun s hs => ⟨dx s,hs⟩)
      (c.mono fun s hs => ⟨dy s,hs⟩) hu
  have vb : v b = 0 := funext fun i => funext fun k => hb i k
  have bs : b ∈ S := by simp [S,X,Y,show 2*b-b=b by ring,vb]
  have all : S = univ := IsClopen.eq_univ ⟨hclosed,hopen⟩ ⟨b,bs⟩
  have eq : X t=Y t := show t ∈ S from all.symm ▸ mem_univ t
  exact ⟨(congrArg Prod.fst eq).symm,neg_eq_iff_eq_neg.mp (congrArg Prod.snd eq).symm⟩

#print axioms brake_symmetry
end
end Trisolaris

/- The period lattice of a released brake motion.
   No certificate or numerical assumption enters these implications. -/
namespace Trisolaris.BrakeClock
open Set Function
set_option autoImplicit false
set_option maxHeartbeats 4000000
set_option maxRecDepth 20000

structure Release (q v : Motion) : Prop where
  safe : ∀ t i j, i ≠ j → 0 < separation (q t i) (q t j)
  pos : ∀ t i k, HasDerivAt (fun u => q u i k) (v t i k) t
  vel : ∀ t i k, HasDerivAt (fun u => v u i k) (acceleration q t i k) t
  start : 0 ∈ resting v

def Least (q : Motion) (T : ℝ) : Prop :=
  0 < T ∧ Periodic q T ∧ ∀ s : ℝ, 0 < s → Periodic q s → T ≤ s

variable {q v : Motion}

/-- Only genuine, labelled inertial periods are considered. -/
theorem rest_iff (h : Release q v) (b : ℝ) :
    b ∈ resting v ↔ Periodic q (2*b) := by
  constructor
  · intro hb t
    have e := (brake_symmetry h.safe h.pos h.vel hb (2*0-t)).1
    rw [show 2*b-(2*0-t) = t+2*b by ring] at e
    exact e.trans (brake_symmetry h.safe h.pos h.vel h.start t).1
  · intro per
    have e := velocity_has_position_period h.pos per (2*0-b)
    rw [show 2*0-b+2*b = b by ring] at e
    have rev := (brake_symmetry h.safe h.pos h.vel h.start b).2
    intro i k
    have hi : v b i k = -v b i k := congrArg (fun w => w i k) (e.trans rev)
    linarith

/-- A candidate half-period is exact iff its interior is free of brakes. -/
theorem first_return (h : Release q v) (b : ℝ) :
    Least q (2*b) ↔
     0 < b ∧ b ∈ resting v ∧ ∀ s ∈ Ioo 0 b, s ∉ resting v := by
  constructor
  · rintro ⟨hp, he, hmin⟩
    refine ⟨by linarith, (rest_iff h b).mpr he, ?_⟩
    rintro s ⟨lo,hi⟩ hs
    have z := hmin (2*s) (by linarith) ((rest_iff h s).mp hs)
    linarith
  · rintro ⟨hp,hb,early⟩
    refine ⟨by linarith,(rest_iff h b).mp hb,?_⟩
    intro s hs per
    by_contra! bad
    have hhalf := (rest_iff h (s/2)).mpr (by rwa [show 2*(s/2) = s by ring])
    exact early (s/2) ⟨by linarith,by linarith⟩ hhalf

theorem exists_least (h : Release q v) {P : ℝ} (hp : 0 < P)
    (per : Periodic q P) : ∃ T : ℝ, Least q T ∧ T ≤ P := by
  let S := Ioc 0 (P/2) ∩ resting v
  have half : P/2 ∈ resting v :=
    (rest_iff h (P/2)).mpr (by rwa [show 2*(P/2) = P by ring])
  have finite : S.Finite :=
    (finite_newton_rests h.safe h.vel 0 (P/2)).subset
      (fun _ x => ⟨⟨x.1.1.le,x.1.2⟩,x.2⟩)
  have inhabited : S.Nonempty := ⟨P/2,⟨by linarith,le_rfl⟩,half⟩
  obtain ⟨b,hb,hmin⟩ := finite.isCompact.exists_isLeast inhabited
  refine ⟨2*b,(first_return h b).mpr ⟨hb.1.1,hb.2,?_⟩,by linarith [hb.1.2]⟩
  rintro s ⟨lo,hi⟩ hr
  exact (not_lt.mpr (hmin (show s ∈ S from ⟨⟨lo,hi.le.trans hb.1.2⟩,hr⟩))) hi

theorem period_lattice {T : ℝ} (ht : Least q T) (P : ℝ) :
    Periodic q P ↔ ∃ n : ℤ, P = n*T := by
  constructor
  · intro per
    let n := ⌊P / T⌋
    have l : n*T ≤ P := (le_div_iff₀ ht.1).mp (Int.floor_le (P / T))
    have u : P < ((n : ℝ) + 1)*T :=
      (div_lt_iff₀ ht.1).mp (Int.lt_floor_add_one (P / T))
    refine ⟨n,le_antisymm ?_ l⟩
    by_contra! bad
    have r := per.sub_period (ht.2.1.int_mul n)
    have m := ht.2.2 _ (sub_pos.mpr bad) r
    linarith
  · rintro ⟨n,rfl⟩
    exact ht.2.1.int_mul n

theorem rest_lattice (h : Release q v) {T : ℝ} (ht : Least q T) (b : ℝ) :
    b ∈ resting v ↔ ∃ n : ℤ, b = n*(T/2) := by
  rw [rest_iff h b,period_lattice ht]
  constructor
  · rintro ⟨n,hb⟩
    exact ⟨n,by linarith⟩
  · rintro ⟨n,hb⟩
    exact ⟨n,by linarith⟩

#print axioms rest_iff
#print axioms first_return
#print axioms exists_least
#print axioms period_lattice
#print axioms rest_lattice
end Trisolaris.BrakeClock
