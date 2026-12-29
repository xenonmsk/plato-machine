import BrakePeriods
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Algebra.BigOperators.Group.Finset.Defs

/-!
# Similarity and the first-return clock

A *fixed* Euclidean similarity of length ratio s² induces a time ratio s³.
Labels may be permuted once, time may be reversed, and the time origin
may change. We compare least labelled periods, even when the two recorded
releases correspond to opposite ends of a brake-to-brake arc.
-/

namespace Trisolaris.BrakeClock
open Function
set_option autoImplicit false
set_option maxHeartbeats 3000000

def Same (q p : Motion) : Prop :=
  ∃ (s : ℝ) (F : Plane ≃ Plane) (σ : Equiv.Perm (Fin 3)) (b ε : ℝ),
    0 < s ∧ (ε = 1 ∨ ε = -1) ∧
    (∀ x y, separation (F x) (F y) = s^2 * separation x y) ∧
    ∀ t i, p t i = F (q (b + ε * t / s^3) (σ i))

variable {q p v w : Motion} {s b e T P : ℝ} {F : Plane ≃ Plane}
  {σ : Equiv.Perm (Fin 3)}

theorem period_iff (hs : 0 < s) (he : e = 1 ∨ e = -1)
    (eq : ∀ t i, p t i = F (q (b + e * t / s^3) (σ i))) (r : ℝ) :
    Periodic p (s^3*r) ↔ Periodic q r := by
  have hn := hs.ne'
  have forward (h : Periodic q (e*r)) : Periodic p (s^3*r) := by
    intro t
    funext i
    rw [eq,eq,show b+e*(t+s^3*r)/s^3 = (b+e*t/s^3) + e*r by field_simp; ring,h]
  have backward (h : Periodic p (s^3*r)) : Periodic q (e*r) := by
    intro t
    funext i
    let u := e * (t-b) * s^3
    have start : b + e*u/s^3 = t := by
      dsimp [u]
      rcases he with h'|h' <;> rw [h'] <;> field_simp <;> ring
    have z := congrFun (h u) (σ.symm i)
    rw [eq,eq,show b+e*(u+s^3*r)/s^3 = (b+e*u/s^3) + e*r by field_simp; ring,
        start,σ.apply_symm_apply] at z
    exact F.injective z
  constructor
  · intro h
    rcases he with h'|h'
    · simpa [h'] using backward h
    · simpa [h'] using (backward h).neg
  · intro h
    apply forward
    rcases he with h'|h'
    · simpa [h'] using h
    · simpa [h'] using h.neg

theorem least_scale (hs : 0 < s) (he : e = 1 ∨ e = -1)
    (eq : ∀ t i, p t i = F (q (b + e * t / s^3) (σ i)))
    (hq : Least q T) (hp : Least p P) : P = s^3*T := by
  have hs3 : 0 < s^3 := pow_pos hs _
  have h := (period_iff hs he eq (P/s^3)).mp (by rw [mul_div_cancel₀ P hs3.ne'];exact hp.2.1)
  apply le_antisymm (hp.2.2 _ (mul_pos hs3 hq.1) ((period_iff hs he eq T).mpr hq.2.1))
  rw [mul_comm]
  exact (le_div_iff₀ hs3).mp (hq.2.2 _ (div_pos hp.1 hs3) h)

/-- A shift matching two brake starts is itself a brake time. -/
theorem shift_rest (hs : 0 < s) (he : e = 1 ∨ e = -1)
    (eq : ∀ t i, p t i = F (q (b + e * t / s^3) (σ i)))
    (hq : Release q v) (hp : Release p w) : b ∈ resting v := by
  have hn := hs.ne'
  rw [rest_iff hq]
  intro t
  have rev := (brake_symmetry hq.safe hq.pos hq.vel hq.start t).1
  rw [← rev]
  funext i
  let u := e * (-t-b) * s^3
  have first : b + e*u/s^3 = 2*0-t := by
    dsimp [u]
    rcases he with h'|h' <;> rw [h'] <;> field_simp <;> ring
  have last : b + e*(2*0-u)/s^3 = t+2*b := by
    dsimp [u]
    rcases he with h'|h' <;> rw [h'] <;> field_simp <;> ring
  have z := congrFun (brake_symmetry hp.safe hp.pos hp.vel hp.start u).1 (σ.symm i)
  rw [eq,eq,last,first,σ.apply_symm_apply] at z
  exact F.injective z

/-- Positive Newton potential of an ordered triple, each unordered pair once.
The diagonal terms vanish because the reciprocal of zero in ℝ is zero. -/
noncomputable def U (x : Fin 3 → Plane) : ℝ :=
  (∑ i, ∑ j, (separation (x i) (x j))⁻¹) / 2

theorem potential_scale
    (hF : ∀ x y, separation (F x) (F y) = s^2 * separation x y)
    (eq : ∀ t i, p t i = F (q (b + e * t / s^3) (σ i))) :
    U (p 0) = U (q b) / s^2 := by
  have h (i j : Fin 3) : (separation (p 0 i) (p 0 j))⁻¹ =
      (separation (q b (σ i)) (q b (σ j)))⁻¹ / s^2 := by
    simp [eq,hF,mul_inv_rev,div_eq_mul_inv,mul_comm]
  have eqsum : (∑ i, ∑ j, (separation (p 0 i) (p 0 j))⁻¹) =
      (∑ i, ∑ j, (separation (q b i) (q b j))⁻¹) / s^2 := by
    simp_rw [h]
    simp_rw [Finset.sum_div]
    have row (i : Fin 3) := Equiv.sum_comp σ (fun j => (separation (q b i) (q b j))⁻¹ / s^2)
    simp_rw [row]
    rw [Equiv.sum_comp σ (fun i => ∑ j, (separation (q b i) (q b j))⁻¹ / s^2)]
  unfold U
  rw [eqsum,div_right_comm]

noncomputable def stamp (r : ℝ) (x : Fin 3 → Plane) : ℝ := r^2 * (U x)^3

/-- Two endpoint tests suffice. No conservation law needs to be supplied. -/
theorem either_end (rq : Release q v) (rp : Release p w)
    (hq : Least q T) (hp : Least p P) (same : Same q p) :
    stamp P (p 0) = stamp T (q 0) ∨ stamp P (p 0) = stamp T (q (T/2)) := by
  obtain ⟨a,F',π',c,d,ha,hd,hF,eq⟩ := same
  have ht := least_scale ha hd eq hq hp
  have hU := potential_scale hF eq
  have hs : stamp P (p 0) = stamp T (q c) := by
    unfold stamp
    rw [ht,hU]
    have hn := ha.ne'
    field_simp
  rw [hs]
  obtain ⟨m,hm⟩ := (rest_lattice rq hq c).mp (shift_rest ha hd eq rq rp)
  have div2 : m = 2*(m/2) ∨ m = 2*(m/2)+1 := by omega
  have per := hq.2.1.int_mul (m/2)
  rcases div2 with h|h
  · left
    have cast : (m:ℝ) = 2*((m/2 : ℤ):ℝ) := by exact_mod_cast h
    rw [hm,cast,show 2*((m/2 : ℤ):ℝ)*(T/2) = 0 + ((m/2 : ℤ):ℝ)*T by ring,per]
  · right
    have cast : (m:ℝ) = 2*((m/2 : ℤ):ℝ)+1 := by exact_mod_cast h
    rw [hm,cast,show (2*((m/2 : ℤ):ℝ)+1)*(T/2) = T/2 + ((m/2 : ℤ):ℝ)*T by ring,per]

theorem separate (rq : Release q v) (rp : Release p w)
    (hq : Least q T) (hp : Least p P)
    (h0 : stamp P (p 0) ≠ stamp T (q 0))
    (h1 : stamp P (p 0) ≠ stamp T (q (T/2))) : ¬ Same q p :=
  fun h => (either_end rq rp hq hp h).elim h0 h1

#print axioms period_iff
#print axioms least_scale
#print axioms shift_rest
#print axioms potential_scale
#print axioms either_end
#print axioms separate
end Trisolaris.BrakeClock
