import BrakeKeyCore

/-!
# Two normalized squared distances determine a released orbit

A triangle may be collinear. Its base has positive length. Reflection is
allowed and is needed in the reconstruction. All six changes of labelling
on the reference side and both subsequent rest phases are considered.
-/

namespace Trisolaris.BrakeClock
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 4000000
set_option maxRecDepth 20000

/-- An affine frame with the first endpoint at zero and second at (1,0). -/
def coords (x y z : Plane) : ℝ × ℝ :=
  (((y 0-x 0)*(z 0-x 0)+(y 1-x 1)*(z 1-x 1))/squareSeparation x y,
   ((y 0-x 0)*(z 1-x 1)-(y 1-x 1)*(z 0-x 0))/squareSeparation x y)

def unframe (x y : Plane) (p : ℝ × ℝ) : Plane :=
  ![x 0+(y 0-x 0)*p.1-(y 1-x 1)*p.2,
    x 1+(y 1-x 1)*p.1+(y 0-x 0)*p.2]

def frame (x y : Plane) (h : squareSeparation x y ≠ 0) : Plane ≃ ℝ × ℝ where
  toFun := coords x y
  invFun := unframe x y
  left_inv := by
    intro p
    funext k
    fin_cases k <;> simp [coords,unframe] <;> field_simp <;>
      unfold squareSeparation <;> ring
  right_inv := by
    intro p
    apply Prod.ext <;> simp [coords,unframe] <;> field_simp <;>
      unfold squareSeparation <;> ring

def dist2 (p q : ℝ × ℝ) : ℝ := (p.1-q.1)^2 + (p.2-q.2)^2

variable {x y u v z w : Plane}
theorem at_left (x y : Plane) : coords x y x = (0,0) := by
  simp [coords]

theorem at_right (h : squareSeparation x y ≠ 0) : coords x y y = (1,0) := by
  apply Prod.ext <;> simp only [coords] <;> field_simp <;> unfold squareSeparation <;> ring

theorem in_frame (h : squareSeparation x y ≠ 0) (z w : Plane) :
    dist2 (coords x y z) (coords x y w) = squareSeparation z w / squareSeparation x y := by
  unfold dist2 coords
  dsimp
  field_simp
  unfold squareSeparation
  ring

/-- The test uses only rational operations on inertial coordinates. -/
def code (x y z : Plane) : ℝ × ℝ :=
  (squareSeparation z x / squareSeparation x y,
   squareSeparation z y / squareSeparation x y)

def reflect (a : ℝ) (ha : a^2=1) : (ℝ × ℝ) ≃ (ℝ × ℝ) where
  toFun := fun p => (p.1,a*p.2)
  invFun := fun p => (p.1,a*p.2)
  left_inv := by intro p; simp [← mul_assoc,← pow_two,ha]
  right_inv := by intro p; simp [← mul_assoc,← pow_two,ha]

theorem matching_axes (h : squareSeparation x y ≠ 0) (g : squareSeparation u v ≠ 0)
    (eq : code x y z = code u v w) :
    ∃ a : ℝ, ∃ ha : a^2=1, reflect a ha (coords x y z) = coords u v w := by
  have e0 := congrArg Prod.fst eq
  have e1 := congrArg Prod.snd eq
  dsimp only [code] at e0 e1
  rw [← in_frame h,← in_frame g,at_left,at_left] at e0
  rw [← in_frame h,← in_frame g,at_right h,at_right g] at e1
  generalize coords x y z = p at *
  generalize coords u v w = q at *
  simp only [dist2,sub_zero] at e0 e1
  have e : p.1=q.1 := by nlinarith
  have f : p.2^2=q.2^2 := by rw [e] at e0;linarith
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp f with h'|h'
  · refine ⟨1,by norm_num,?_⟩
    apply Prod.ext <;> simp [reflect,e,h']
  · refine ⟨-1,by norm_num,?_⟩
    apply Prod.ext <;> simp [reflect,e,h']

theorem sss (h : 0 < separation x y) (g : 0 < separation u v)
    (eq : code x y z = code u v w) :
    ∃ (s : ℝ) (F : Plane ≃ Plane), 0 < s ∧
      (∀ a b, separation (F a) (F b) = s^2 * separation a b) ∧
      F x=u ∧ F y=v ∧ F z=w := by
  have hx : squareSeparation x y ≠ 0 :=
    (squareSeparation_eq x y) ▸ (pow_ne_zero 2 h.ne')
  have hu : squareSeparation u v ≠ 0 :=
    (squareSeparation_eq u v) ▸ (pow_ne_zero 2 g.ne')
  obtain ⟨r,hr,he⟩ := matching_axes hx hu eq
  let F := ((frame x y hx).trans (reflect r hr)).trans (frame u v hu).symm
  have rel (a) : coords u v (F a) = reflect r hr (coords x y a) :=
    (frame u v hu).apply_symm_apply _
  let s := Real.sqrt (separation u v / separation x y)
  have hs : 0 < s := Real.sqrt_pos.mpr (div_pos g h)
  have s4 : s^4*squareSeparation x y = squareSeparation u v := by
    rw [show s^4=(s^2)^2 by ring,show s^2=separation u v/separation x y from
      Real.sq_sqrt (div_pos g h).le,← squareSeparation_eq,← squareSeparation_eq,
      ← mul_pow,div_mul_cancel₀ _ h.ne']
  refine ⟨s,F,hs,?_,?_,?_,?_⟩
  · intro a b
    have e := in_frame hu (F a) (F b)
    have flip (p q : ℝ × ℝ) : dist2 (reflect r hr p) (reflect r hr q) = dist2 p q := by
      simp only [dist2,reflect,Equiv.coe_fn_mk]
      rw [← mul_sub,mul_pow,hr,one_mul]
    rw [rel,rel,flip,in_frame hx] at e
    have hsq : separation (F a) (F b) ^ 2 = (s^2*separation a b)^2 := by
      rw [squareSeparation_eq,mul_pow,squareSeparation_eq,← pow_mul]
      apply mul_right_cancel₀ hx
      have m := (div_eq_div_iff hx hu).mp e
      rw [← s4] at m
      rw [← mul_assoc] at m
      simpa only [show 2*2=(4:ℕ) by decide,mul_comm,mul_assoc,mul_left_comm] using m.symm
    have lp : 0 ≤ separation (F a) (F b) := Real.sqrt_nonneg _
    have rp : 0 ≤ s^2 * separation a b := mul_nonneg (sq_nonneg _) (Real.sqrt_nonneg _)
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp hsq with e'|e' <;> linarith
  · apply (frame u v hu).injective
    change coords u v (F x) = coords u v u
    rw [rel,at_left,at_left]
    simp [reflect]
  · apply (frame u v hu).injective
    change coords u v (F y) = coords u v v
    rw [rel,at_right hx,at_right hu]
    simp [reflect]
  · apply (frame u v hu).injective
    exact (rel z).trans he

def TableHit (q p : Fin 3 → Plane) : Prop :=
  ∃ σ : Equiv.Perm (Fin 3),
    code (q (σ 0)) (q (σ 1)) (q (σ 2)) = code (p 0) (p 1) (p 2)

theorem table_iff (a b : Fin 3 → Plane)
    (ha : ∀ i j, i ≠ j → 0 < separation (a i) (a j))
    (hb : ∀ i j, i ≠ j → 0 < separation (b i) (b j)) :
    Similar a b ↔ TableHit a b := by
  constructor
  · rintro ⟨s,F,σ,hs,hF,hx⟩
    refine ⟨σ,?_⟩
    simp only [code,hx,similarity_sq hF,mul_div_mul_left _ _ (pow_ne_zero 4 hs.ne')]
  · rintro ⟨σ,hσ⟩
    obtain ⟨s,F,hs,hF,x0,x1,x2⟩ :=
      sss (ha _ _ (σ.injective.ne (show (0 : Fin 3) ≠ 1 by decide))) (hb 0 1 (by decide)) hσ
    refine ⟨s,F,σ,hs,hF,?_⟩
    intro i
    fin_cases i
    · exact x0.symm
    · exact x1.symm
    · exact x2.symm

theorem two_triangle_key {q p v w : Motion} {T : ℝ}
    (rq : Release q v) (rp : Release p w) (hq : Least q T) :
    Same q p ↔ TableHit (q 0) (p 0) ∨ TableHit (q (T/2)) (p 0) := by
  rw [at_either_brake rq rp hq,table_iff _ _ (rq.safe 0) (rp.safe 0),
      table_iff _ _ (rq.safe (T/2)) (rp.safe 0)]

#print axioms sss
#print axioms table_iff
#print axioms two_triangle_key
end
end Trisolaris.BrakeClock
