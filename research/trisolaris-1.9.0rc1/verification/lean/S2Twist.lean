import S2Order

/-!
Finite part of the S2 calculation. The hypotheses are the two reciprocal
index enclosures and four rounded entries of the twist matrix.
The flow, reduction, normal form and KAM application lie outside this theorem.
No symmetry hypothesis on the off-diagonal entries is used.
-/
namespace BrakeS2
open Resonance Orbitfc67d53340c3c1b0N24D27
set_option autoImplicit false

def Encloses (a b c d : ℝ) : Prop :=
  (-4047168 ≤ a ∧ a ≤ -3772733) ∧
  (4673421 ≤ b ∧ b ≤ 5638231) ∧
  (4673421 ≤ c ∧ c ≤ 5638231) ∧
  (17134309 ≤ d ∧ d ≤ 17916055)

theorem negative {a b c d : ℝ} (h : Encloses a b c d) :
    a*d - b*c < -84000000000000 := by
  rcases h with ⟨⟨_, ha⟩, ⟨hb, _⟩, ⟨hc, _⟩, ⟨hd, _⟩⟩
  have h1 := mul_le_mul_of_nonneg_right ha (show 0 ≤ d by linarith)
  have h2 := mul_le_mul_of_nonneg_right hb (show 0 ≤ c by linarith)
  linarith only [h1,h2,hc,hd]

theorem regular (x y a b c d : ℝ) (hx : first.contains (2 * Real.cos x))
    (hy : second.contains (2 * Real.cos y)) (h : Encloses a b c d) :
    Nonresonant 24 x y ∧ a*d - b*c ≠ 0 := by
  exact ⟨result x y hx hy, ne_of_lt (lt_trans (negative h) (by norm_num))⟩

#print axioms negative
#print axioms regular
end BrakeS2
