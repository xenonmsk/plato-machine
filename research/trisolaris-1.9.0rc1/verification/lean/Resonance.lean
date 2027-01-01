import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Finite nonresonance tests for two reciprocal indices

All numerical tests are integer comparisons. Their interpretation uses the
real cosine recurrence. The hypotheses refer only to angle bounds. Linking
those bounds to a trajectory and to its physical monodromy is a separate step.
-/

namespace Resonance
set_option autoImplicit false
set_option maxHeartbeats 800000

/-- Endpoints are signed numerators over positive denominators. -/
structure Segment where
  l : ℤ
  d : ℤ
  u : ℤ
  e : ℤ

/-- Scaled centre and an absolute error radius in the same units. -/
structure Ball where
  c : ℤ
  r : ℤ

def Segment.contains (s : Segment) (z : ℝ) : Prop :=
  s.l ≤ (s.d : ℝ) * z ∧ (s.e : ℝ) * z ≤ s.u

def Ball.covers (b : Ball) (D : ℤ) (z : ℝ) : Prop :=
  |(D : ℝ) * z - b.c| ≤ b.r

def brackets (s : Segment) (D : ℤ) (b : Ball) : Bool :=
  decide (0 < s.d ∧ 0 < s.e ∧ s.l * s.e ≤ s.u * s.d ∧
      (b.c - b.r) * s.d ≤ D * s.l ∧ D * s.u ≤ (b.c + b.r) * s.e)

theorem brackets_sound {s : Segment} {D : ℤ} {b : Ball} {z : ℝ}
    (hd : 0 < D) (h : brackets s D b = true) (hz : s.contains z) : b.covers D z := by
  unfold brackets at h
  obtain ⟨d, e, _, hl, hu⟩ := of_decide_eq_true h
  have hp : (0 : ℝ) < D := by exact_mod_cast hd
  have dl : (0 : ℝ) < s.d := by exact_mod_cast d
  have du : (0 : ℝ) < s.e := by exact_mod_cast e
  have p : ((b.c : ℝ) - b.r) * s.d ≤ (D : ℝ) * s.l := by exact_mod_cast hl
  have q : (D : ℝ) * s.u ≤ ((b.c : ℝ) + b.r) * s.e := by exact_mod_cast hu
  apply abs_le.mpr
  constructor
  · apply le_of_mul_le_mul_left _ dl
    linarith only [p, mul_le_mul_of_nonneg_left hz.1 hp.le]
  · apply le_of_mul_le_mul_left _ du
    linarith only [q, mul_le_mul_of_nonneg_left hz.2 hp.le]

/-- Integer test for a single rounded step z*y - x. -/
def step (D : ℤ) (w a b c : Ball) : Bool :=
  decide (D * w.r * 2 + |w.c| * b.r + D * a.r +
    |w.c * b.c - D * (a.c + c.c)| ≤ D * c.r)

private theorem triangle (a b c d : ℝ) :
    |a + b + c + d| ≤ |a| + |b| + |c| + |d| := by
  calc
    _ ≤ |a + b + c| + |d| := abs_add_le _ _
    _ ≤ |a + b| + |c| + |d| := add_le_add_left (abs_add_le _ _) _
    _ ≤ _ := add_le_add_left (add_le_add_left (abs_add_le _ _) _) _

theorem step_sound {D : ℤ} {w a b c : Ball} {z x y : ℝ}
    (hd : 0 < D) (hs : step D w a b c = true) (hy : |y| ≤ 2)
    (hw : w.covers D z) (ha : a.covers D x) (hb : b.covers D y) :
    c.covers D (z*y-x) := by
  unfold step at hs
  have bounds : (D : ℝ) * w.r * 2 + |(w.c : ℝ)| * b.r + (D : ℝ) * a.r +
      |(w.c : ℝ) * b.c - (D : ℝ) * ((a.c : ℝ) + c.c)| ≤ (D : ℝ) * c.r := by
    exact_mod_cast of_decide_eq_true hs
  have hp : (0 : ℝ) < D := by exact_mod_cast hd
  unfold Ball.covers at *
  apply le_of_mul_le_mul_left _ hp
  calc
    _ = |(D : ℝ) * (D*z - w.c) * y +
          w.c * (D*y - b.c) + -(D * (D*x - a.c)) +
          ((w.c : ℝ) * b.c - D * ((a.c : ℝ) + c.c))| := by
      rw [← abs_of_pos hp, ← abs_mul, abs_of_pos hp]
      congr 1
      ring
    _ ≤ _ := triangle _ _ _ _
    _ ≤ _ := by
      rw [abs_mul, abs_mul, abs_mul, abs_neg, abs_mul, abs_of_pos hp]
      refine le_trans ?_ bounds
      have h₁ := mul_le_mul (mul_le_mul_of_nonneg_left hw hp.le) hy
        (abs_nonneg y) (mul_nonneg hp.le ((abs_nonneg _).trans hw))
      have h₂ := mul_le_mul_of_nonneg_left hb (abs_nonneg (w.c : ℝ))
      have h₃ := mul_le_mul_of_nonneg_left ha hp.le
      linarith only [h₁, h₂, h₃]

noncomputable def mode (t : ℝ) (k : ℕ) : ℝ := 2 * Real.cos (k * t)

theorem mode_succ (t : ℝ) (k : ℕ) :
    mode t (k + 2) = 2 * Real.cos t * mode t (k + 1) - mode t k := by
  have h := Real.cos_add_cos ((k + 2 : ℝ) * t) (k * t)
  rw [show (((k : ℝ) + 2)*t + k*t)/2 = (k + 1 : ℝ)*t by ring,
    show (((k : ℝ) + 2)*t - k*t)/2 = t by ring] at h
  unfold mode
  push_cast
  linarith only [h]

theorem mode_bound (t : ℝ) (k : ℕ) : |mode t k| ≤ 2 := by
  unfold mode
  rw [abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  linarith only [Real.abs_cos_le_one (k*t)]


abbrev Track := List Ball

def point (a : Track) (i : ℕ) : Ball := a.getD i ⟨0, -1⟩

def trackCheck (s : Segment) (D : ℤ) (N : ℕ) (a : Track) : Bool :=
  decide ((point a 0).c = D * 2 ∧ 0 ≤ (point a 0).r) &&
  brackets s D (point a 1) &&
  (List.range (N - 1)).all (fun k =>
    step D (point a 1) (point a k) (point a (k+1)) (point a (k+2)))

theorem track_sound {s : Segment} {D : ℤ} {N : ℕ} {a : Track} {t : ℝ}
    (hd : 0 < D) (hc : trackCheck s D N a = true)
    (hz : s.contains (2 * Real.cos t)) (n : ℕ) (hn : n ≤ N) :
    (point a n).covers D (mode t n) := by
  simp only [trackCheck, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true,
    List.mem_range] at hc
  obtain ⟨⟨⟨hzero, hr⟩, hbr⟩, hsteps⟩ := hc
  have base := brackets_sound hd hbr hz
  induction n using Nat.twoStepInduction with
  | zero =>
    have hh : (0 : ℝ) ≤ (point a 0).r := by exact_mod_cast hr
    simpa [Ball.covers, mode, hzero] using hh
  | one => simpa [mode] using base
  | more k ih jh =>
    rw [mode_succ]
    exact step_sound hd (hsteps k (by omega)) (mode_bound t (k+1)) base
      (ih (by omega)) (jh (by omega))

def apart (g : ℤ) (a b : Ball) : Bool := decide (g + a.r + b.r ≤ |a.c - b.c|)

theorem apart_sound {D g : ℤ} {a b : Ball} {x y : ℝ}
    (hd : 0 < D) (h : apart g a b = true) (ha : a.covers D x) (hb : b.covers D y) :
    (g : ℝ) ≤ D * |x - y| := by
  have hh : (g : ℝ) + a.r + b.r ≤ |(a.c : ℝ) - b.c| := by
    unfold apart at h
    exact_mod_cast of_decide_eq_true h
  have h₁ := abs_sub_le (a.c : ℝ) (D*x) b.c
  have h₂ := abs_sub_le ((D : ℝ)*x) (D*y) b.c
  have hp : (0 : ℝ) < D := by exact_mod_cast hd
  rw [abs_sub_comm (a.c : ℝ) (D*x)] at h₁
  rw [← mul_sub, abs_mul, abs_of_pos hp] at h₂
  unfold Ball.covers at ha hb
  linarith only [hh, h₁, h₂, ha, hb]

def separated (g : ℤ) (N : ℕ) (a b : Track) : Bool :=
  (List.range (N+1)).all fun i =>
    (List.range (N+1-i)).all fun j =>
      decide (i+j = 0) || apart g (point a i) (point b j)

theorem separated_sound {g : ℤ} {N : ℕ} {a b : Track} {i j : ℕ}
    (h : separated g N a b = true)
    (hne : 0 < i+j) (hle : i+j ≤ N) : apart g (point a i) (point b j) = true := by
  simp only [separated, List.all_eq_true, List.mem_range, Bool.or_eq_true,
    decide_eq_true_eq] at h
  exact (h i (by omega) j (by omega)).resolve_left (by omega)

theorem mode_signed (t : ℝ) (k : ℤ) :
    mode t k.natAbs = 2 * Real.cos (k * t) := by
  have h : (k.natAbs : ℝ) = |(k : ℝ)| := by
    rw [← Int.cast_natCast, Int.natCast_natAbs, Int.cast_abs]
  unfold mode
  rw [h]
  rcases le_total 0 (k : ℝ) with pos | neg
  · rw [abs_of_nonneg pos]
  · rw [abs_of_nonpos neg, neg_mul, Real.cos_neg]

/-- Excludes all signed pure and mixed resonances through total order N. -/
def Nonresonant (N : ℕ) (x y : ℝ) : Prop :=
  ∀ k l m : ℤ, 0 < k.natAbs + l.natAbs → k.natAbs + l.natAbs ≤ N →
    (k : ℝ) * x + l * y ≠ m * (2 * Real.pi)

/-- A uniform lower bound on distances to integer multiples of 2π, in radians. -/
def Margin (N : ℕ) (x y ε : ℝ) : Prop :=
  ∀ k l m : ℤ, 0 < k.natAbs + l.natAbs → k.natAbs + l.natAbs ≤ N →
    ε ≤ |(k : ℝ) * x + l * y - m * (2 * Real.pi)|

theorem single {D g : ℤ} {a b : Ball} {x y : ℝ} {k l : ℤ}
    (hd : 0 < D) (ht : apart g a b = true)
    (ha : a.covers D (mode x k.natAbs)) (hb : b.covers D (mode y l.natAbs)) (m : ℤ) :
    (g : ℝ) / (2 * D) ≤ |(k : ℝ) * x + l * y - m * (2 * Real.pi)| := by
  have hp : (0 : ℝ) < D := by exact_mod_cast hd
  have h := apart_sound hd ht ha hb
  have hl := Real.abs_cos_sub_cos_le ((k : ℝ) * x) ((m : ℝ) * (2 * Real.pi) - l*y)
  rw [Real.cos_int_mul_two_pi_sub,
    show (k : ℝ)*x - (m*(2*Real.pi) - l*y) = k*x + l*y - m*(2*Real.pi) by ring] at hl
  rw [mode_signed, mode_signed, ← mul_sub, abs_mul, abs_of_pos (by norm_num : (0:ℝ)<2)] at h
  apply (div_le_iff₀ (mul_pos (by norm_num : (0:ℝ) < 2) hp)).mpr
  refine h.trans ?_
  rw [mul_comm _ (2 * (D : ℝ)), mul_comm 2 (D : ℝ), mul_assoc]
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hl (by norm_num)) hp.le

theorem certify {D g : ℤ} {N : ℕ} {s t : Segment} {a b : Track} {x y : ℝ}
    (hd : 0 < D) (ha : trackCheck s D N a = true) (hb : trackCheck t D N b = true)
    (ht : separated g N a b = true) (hx : s.contains (2 * Real.cos x))
    (hy : t.contains (2 * Real.cos y)) : Margin N x y ((g : ℝ) / (2 * D)) := by
  intro k l m hpos hsum
  apply single hd (separated_sound ht hpos hsum)
  · exact track_sound hd ha hx _ (by omega)
  · exact track_sound hd hb hy _ (by omega)

theorem exclude {N : ℕ} {x y ε : ℝ} (he : 0 < ε)
    (h : Margin N x y ε) : Nonresonant N x y := by
  intro k l m hp hs eq
  have key := h k l m hp hs
  rw [eq, sub_self, abs_zero] at key
  exact he.not_ge key

end Resonance
