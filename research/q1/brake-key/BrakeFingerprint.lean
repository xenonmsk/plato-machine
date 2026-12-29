import BrakeTriangleKey

/-!
# A phase-robust scalar exclusion test

The squared middle side divided by the squared longest side is unchanged
by a similarity of triangles. Membership of the reference solution up to
all the allowed symmetries restricts this scalar at a brake of the second
solution to one of two real values. Flooring after positive rescaling
preserves this necessary condition. It is not sufficient for identity.
-/

namespace Trisolaris.BrakeClock
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 4500000
set_option maxRecDepth 20000

def ratio (a b c : ℝ) : ℝ :=
  (a+b+c - max a (max b c) - min a (min b c)) / max a (max b c)

def measureAt (x : Fin 3 → Plane) (i j k : Fin 3) : ℝ :=
  ratio (squareSeparation (x j) (x k)) (squareSeparation (x k) (x i))
        (squareSeparation (x i) (x j))

theorem ratio_sorted {a b c : ℝ} (h : a ≤ b) (g : b ≤ c) : ratio a b c = b/c := by
  unfold ratio
  rw [max_eq_right g,max_eq_right (h.trans g),min_eq_left g,min_eq_left h]
  ring

theorem ratio_scale (a b c : ℝ) {s : ℝ} (hs : 0 < s) :
    ratio (s*a) (s*b) (s*c) = ratio a b c := by
  unfold ratio
  rw [← mul_max_of_nonneg _ _ hs.le,← mul_max_of_nonneg _ _ hs.le,
    ← mul_min_of_nonneg _ _ hs.le,← mul_min_of_nonneg _ _ hs.le]
  rw [← mul_add,← mul_add,← mul_sub,← mul_sub,mul_div_mul_left _ _ hs.ne']

theorem swap_square (a b : Plane) : squareSeparation a b = squareSeparation b a := by
  unfold squareSeparation
  ring

theorem perm_measure (x : Fin 3 → Plane) (i j k : Fin 3)
    (ne₁ : i ≠ j) (ne₂ : j ≠ k) (ne₃ : k ≠ i) :
    measureAt x i j k = measureAt x 0 1 2 := by
  have tr (t : Fin 3) : t=0 ∨ t=1 ∨ t=2 := by omega
  rcases tr i with rfl|rfl|rfl <;> rcases tr j with rfl|rfl|rfl <;> rcases tr k with rfl|rfl|rfl <;>
    first | exact (ne₁ rfl).elim | exact (ne₂ rfl).elim | exact (ne₃ rfl).elim |
      simp [measureAt,ratio,swap_square,add_comm,add_left_comm,add_assoc,
        max_comm,max_left_comm,max_assoc,min_comm,min_left_comm,min_assoc]

theorem similar_measure {x y} (similar : Similar x y) :
    measureAt y 0 1 2 = measureAt x 0 1 2 := by
  obtain ⟨s,F,σ,hs,hF,h⟩ := similar
  have eq : measureAt y 0 1 2 = measureAt x (σ 0) (σ 1) (σ 2) := by
    unfold measureAt
    simp only [h,similarity_sq hF]
    exact ratio_scale _ _ _ (pow_pos hs _)
  exact eq.trans (perm_measure x _ _ _ (σ.injective.ne (by decide))
    (σ.injective.ne (by decide)) (σ.injective.ne (by decide)))

def fingerprint (x : Fin 3 → Plane) : ℕ := ⌊262144 * measureAt x 0 1 2⌋₊

theorem either_print {q p v w : Motion} {T : ℝ}
    (rq : Release q v) (rp : Release p w) (hq : Least q T) (same : Same q p) :
    fingerprint (p 0) = fingerprint (q 0) ∨ fingerprint (p 0) = fingerprint (q (T/2)) := by
  rcases (at_either_brake rq rp hq).mp same with h|h
  · left
    unfold fingerprint
    rw [similar_measure h]
  · right
    unfold fingerprint
    rw [similar_measure h]

#print axioms perm_measure
#print axioms ratio_sorted
#print axioms either_print
end
end Trisolaris.BrakeClock
