import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Scalar checks for the first-collinearity argument

This file checks the launch derivative, continuation inequalities and sign
transfer. It does not construct a solution of the three-body ODE. Each
hypothesis about the trajectory appears explicitly in the statement using it.
-/
namespace SideOrder
open Set Filter Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 800000

/-- One coordinate, its velocity, and the initial acceleration. Only
a neighbourhood of launch is needed. -/
structure Rest (x v : ℝ → ℝ) (x₀ acc : ℝ) : Prop where
  init : x 0 = x₀
  still : v 0 = 0
  velocity : ∀ᶠ t in 𝓝 0, HasDerivAt x (v t) t
  accel : HasDerivAt v acc 0

variable {x v y w : ℝ → ℝ} {u a b c d : ℝ}

theorem Rest.sq (h : Rest x v u a) :
    Rest (fun t => x t * x t) (fun t => v t * x t + x t * v t) (u*u) (2*u*a) where
  init := by rw [h.init]
  still := by simp [h.still]
  velocity := h.velocity.mono fun _ hx => hx.fun_mul hx
  accel := by
    have d₀ := h.velocity.self_of_nhds
    have h₂ := (h.accel.fun_mul d₀).fun_add (d₀.fun_mul h.accel)
    rw [h.still, h.init] at h₂
    rw [show 2*u*a = a*u + 0*0 + (0*0 + u*a) by ring]
    exact h₂

theorem Rest.add (h : Rest x v u a) (k : Rest y w b c) :
    Rest (fun t => x t + y t) (fun t => v t + w t) (u+b) (a+c) where
  init := by rw [h.init, k.init]
  still := by simp [h.still, k.still]
  velocity := (h.velocity.and k.velocity).mono fun _ h => h.1.fun_add h.2
  accel := h.accel.fun_add k.accel

theorem Rest.sub (h : Rest x v u a) (k : Rest y w b c) :
    Rest (fun t => x t - y t) (fun t => v t - w t) (u-b) (a-c) where
  init := by rw [h.init, k.init]
  still := by simp [h.still, k.still]
  velocity := (h.velocity.and k.velocity).mono fun _ h => h.1.fun_sub h.2
  accel := h.accel.fun_sub k.accel

/-- At an isosceles start, x,y and X,Y are the components of q₃−q₁ and
q₃−q₂ respectively. The four accelerations are differences of the
Newtonian accelerations in these coordinates, with base length one. -/
theorem launchGap {X Y V W : ℝ → ℝ} {H : ℝ}
    (hx : Rest x v (1/2) (-(a-b)/2 / d^3 - (b + c/2 / d^3)))
    (hy : Rest y w H (-(a+b)*H / d^3 - c*H / d^3))
    (hX : Rest X V (-1/2) (-(a-b)/2 / d^3 - (-a - c/2 / d^3)))
    (hY : Rest Y W H (-(a+b)*H / d^3 - c*H / d^3)) :
    ∃ vel, Rest (fun t => (x t*x t + y t*y t) - (X t*X t + Y t*Y t))
      vel 0 ((a-b) * (1 - 1/d^3)) := by
  have h := (hx.sq.add hy.sq).sub (hX.sq.add hY.sq)
  refine ⟨fun t => (v t*x t + x t*v t + (w t*y t + y t*w t)) -
    (V t*X t + X t*V t + (W t*Y t + Y t*W t)), ?_⟩
  convert h using 1 <;> ring

theorem openingAcceleration (hm : b < a) (hd : 1 < d) :
    0 < (a-b) * (1 - 1/d^3) := by
  have h3 : 1 < d^3 := by
    have := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1) hd.le 2
    nlinarith [mul_nonneg (sub_nonneg.mpr hd.le) (sub_nonneg.mpr this)]
  exact mul_pos (sub_pos.mpr hm) (sub_pos.mpr ((div_lt_iff₀ (by linarith : 0 < d^3)).2
    (by linarith)))

/-- An initially stationary coordinate with strictly positive acceleration
strictly increases above its initial level on a short right interval. -/
theorem Rest.opens (h : Rest x v u a) (ha : 0 < a) :
    ∃ T > 0, ∀ t ∈ Ioc 0 T, u < x t := by
  have hs := h.accel.tendsto_slope_zero.eventually (lt_mem_nhds ha)
  have hv : ∀ᶠ t in 𝓝 0, 0 < t → 0 < v t := by
    rw [eventually_nhdsWithin_iff] at hs
    filter_upwards [hs] with t ht tp
    have hh := ht (show t ∈ ({0} : Set ℝ)ᶜ from ne_of_gt tp)
    simp only [zero_add, h.still, sub_zero, smul_eq_mul] at hh
    exact pos_of_mul_pos_right hh (inv_nonneg.mpr tp.le)
  obtain ⟨δ, hδ, hnear⟩ := Metric.eventually_nhds_iff.mp (h.velocity.and hv)
  refine ⟨δ/2, by linarith, ?_⟩
  intro t ht
  have near : ∀ z ∈ Icc 0 t, HasDerivAt x (v z) z ∧ (0 < z → 0 < v z) := by
    intro z hz
    apply hnear
    rw [Real.dist_eq, sub_zero, abs_of_nonneg hz.1]
    linarith [ht.2, hz.2]
  have hcont : ContinuousOn x (Icc 0 t) :=
    fun z hz => (near z hz).1.continuousAt.continuousWithinAt
  obtain ⟨z,hz,hz'⟩ := exists_hasDerivAt_eq_slope x v ht.1 hcont
    (fun z hz => (near z (Ioo_subset_Icc_self hz)).1)
  have hp := (near z (Ioo_subset_Icc_self hz)).2 hz.1
  rw [hz', h.init, sub_zero] at hp
  have hprod := (lt_div_iff₀ ht.1).mp hp
  linarith


/-- Scalar kinematics on a closed interval. The derivatives are ambient
derivatives, so a trajectory defined only locally can use a shorter interval. -/
structure Motion (x v f : ℝ → ℝ) (T : ℝ) : Prop where
  velocity : ∀ t ∈ Icc 0 T, HasDerivAt x (v t) t
  accel : ∀ t ∈ Icc 0 T, HasDerivAt v (f t) t
  still : v 0 = 0

variable {f g : ℝ → ℝ} {T k : ℝ}

theorem fallsOn (h : ∀ t ∈ Icc 0 T, HasDerivAt x (v t) t)
    (hv : ∀ t ∈ Icc 0 T, v t ≤ 0) : AntitoneOn x (Icc 0 T) := by
  apply antitoneOn_of_hasDerivWithinAt_nonpos (f' := v) (convex_Icc _ _)
  · exact fun t ht => (h t ht).continuousAt.continuousWithinAt
  · exact fun t ht => (h t (interior_subset ht)).hasDerivWithinAt
  · exact fun t ht => hv t (interior_subset ht)

theorem Motion.restrict (h : Motion x v f T) (ht : a ≤ T) :
    Motion x v f a where
  velocity t ht' := h.velocity t ⟨ht'.1, ht'.2.trans ht⟩
  accel t ht' := h.accel t ⟨ht'.1, ht'.2.trans ht⟩
  still := h.still

theorem Motion.upper (h : Motion x v f T) (hT : 0 ≤ T)
    (hk : ∀ t ∈ Icc 0 T, f t ≤ k) :
    v T ≤ k*T ∧ x T ≤ x 0 + k*T^2/2 := by
  have dv : AntitoneOn (fun t => v t - k*t) (Icc 0 T) := by
    apply fallsOn (v := fun t => f t - k*1)
    · exact fun t ht => (h.accel t ht).fun_sub ((hasDerivAt_id' t).const_mul k)
    · intro t ht
      linarith [hk t ht]
  have bound : ∀ t ∈ Icc 0 T, v t ≤ k*t := by
    intro t ht
    have hh := dv (show (0:ℝ) ∈ Icc 0 T from ⟨le_rfl,hT⟩) ht ht.1
    dsimp at hh
    rw [h.still] at hh
    linarith
  have dx : AntitoneOn (fun t => x t - k/2*(t*t)) (Icc 0 T) := by
    apply fallsOn (v := fun t => v t - k/2*(1*t+t*1))
    · exact fun t ht => (h.velocity t ht).fun_sub
        (((hasDerivAt_id' t).fun_mul (hasDerivAt_id' t)).const_mul (k/2))
    · intro t ht
      linarith [bound t ht]
  refine ⟨bound T ⟨hT,le_rfl⟩, ?_⟩
  have hh := dx (show (0:ℝ) ∈ Icc 0 T from ⟨le_rfl,hT⟩)
    (show T ∈ Icc 0 T from ⟨hT,le_rfl⟩) hT
  dsimp at hh
  linarith

theorem Motion.concave (h : Motion x v f T) (hT : 0 ≤ T)
    (hn : ∀ t ∈ Icc 0 T, f t ≤ 0) :
    AntitoneOn v (Icc 0 T) ∧ AntitoneOn x (Icc 0 T) := by
  have hv := fallsOn h.accel hn
  refine ⟨hv, fallsOn h.velocity ?_⟩
  intro t ht
  exact (hv ⟨le_rfl,hT⟩ ht ht.1).trans h.still.le

theorem Motion.xBounds (h : Motion x v f T) (hT : 0 ≤ T) (hx : x 0 = 1)
    (hf : ∀ t ∈ Icc 0 T, f t ≤ -(99/100)*x t)
    (hp : ∀ t ∈ Icc 0 T, 0 ≤ x t) (hne : 1/2 ≤ x T) :
    v T ≤ -(99/200)*T ∧ x T ≤ 1 - 99*T^2/400 := by
  have hanti := (h.concave hT (fun t ht => by linarith [hf t ht, hp t ht])).2
  have hforce : ∀ t ∈ Icc 0 T, f t ≤ -(99/200) := by
    intro t ht
    linarith [hf t ht, hanti ht ⟨hT,le_rfl⟩ ht.2]
  obtain ⟨hs, hq⟩ := h.upper hT hforce
  exact ⟨hs, by linarith⟩


/-- A trajectory with the stated scalar force comparison cannot keep x
nonnegative all the way to t=3. The endpoint itself may have x=0. -/
theorem noThree (h : Motion x v f 3) (hx : x 0 = 1)
    (hf : ∀ t ∈ Icc (0:ℝ) 3, f t ≤ -(99/100)*x t)
    (hp : ∀ t ∈ Icc (0:ℝ) 3, 0 ≤ x t) : False := by
  have hv := (h.concave (by norm_num) (fun t ht => by linarith [hf t ht,hp t ht])).1
  have hvs : ∀ t ∈ Ioo (0:ℝ) 3, HasDerivAt x (v t) t := fun t ht =>
    h.velocity t (Ioo_subset_Icc_self ht)
  have z1 : (1:ℝ) ∈ Icc (0:ℝ) 3 := by constructor <;> norm_num
  have h1 : Icc (0:ℝ) 1 ⊆ Icc (0:ℝ) 3 :=
    Icc_subset_Icc le_rfl (by norm_num)
  obtain ⟨t,ht,ht'⟩ := exists_hasDerivAt_eq_slope x v (by norm_num : (1:ℝ) < 3)
    (fun z hz => (h.velocity z ⟨by linarith [hz.1],hz.2⟩).continuousAt.continuousWithinAt)
    (fun z hz => hvs z ⟨by linarith [hz.1],hz.2⟩)
  have ha := hv z1 (show t ∈ Icc (0:ℝ) 3 from ⟨by linarith [ht.1],ht.2.le⟩) ht.1.le
  have hp3 := hp 3 ⟨by norm_num,le_rfl⟩
  by_cases hcase : 1/2 ≤ x 1
  · obtain ⟨hs,hq⟩ := (h.restrict (show (1:ℝ) ≤ 3 by norm_num)).xBounds
      (by norm_num) hx (fun z hz => hf z (h1 hz)) (fun z hz => hp z (h1 hz)) hcase
    norm_num at ht' hs hq
    linarith
  · obtain ⟨s,hs,hs'⟩ := exists_hasDerivAt_eq_slope x v (by norm_num : (0:ℝ) < 1)
      (fun z hz => (h.velocity z (h1 hz)).continuousAt.continuousWithinAt)
      (fun z hz => h.velocity z (h1 (Ioo_subset_Icc_self hz)))
    have hb := hv (h1 (Ioo_subset_Icc_self hs)) z1 hs.2.le
    norm_num at ht' hs'
    linarith

/-- Time comparison with the horizontal displacement, the small vertical
acceleration, and a lower bound on the outer radial displacement. -/
theorem comparison {s L L₀ : ℝ} (hT : 0 < T) (ht : T ≤ 3)
    (hx : Motion x v f T) (hx₀ : x 0 = 1)
    (hf : ∀ t ∈ Icc 0 T, f t ≤ -(99/100)*x t)
    (hp : ∀ t ∈ Icc 0 T, 0 ≤ x t)
    (hy : Motion y w g T) (hy₀ : y 0 = 0)
    (hg : ∀ t ∈ Icc 0 T, g t ≤ 1/100000)
    (hs : s ≤ x T + y T)
    (hL₀ : 100 ≤ L₀) (hL : L₀ - T^2/8000 ≤ L) :
    s ≤ 1 - T^2/33 ∧ s < 1 ∧ s*L₀ < L := by
  have hpos : 0 < T^2 := by positivity
  have hxb : x T ≤ 1-T^2/32 := by
    by_cases hcase : 1/2 ≤ x T
    · linarith [(hx.xBounds hT.le hx₀ hf hp hcase).2]
    · have h9 : T^2 ≤ 3^2 := pow_le_pow_left₀ hT.le ht 2
      linarith
  have hsb : s ≤ 1 - T^2/33 := by
    linarith [(hy.upper hT.le hg).2]
  have hlt : s < 1 := by linarith
  refine ⟨hsb,hlt,?_⟩
  linarith [mul_le_mul_of_nonneg_left hL₀ (sub_nonneg.mpr hlt.le)]

/-- A barrier for the difference of squared distances, expressed without angles. -/
theorem positiveGap {s L L₀ δ dot D : ℝ} (hs : 0 < s) (hδ : 0 < δ)
    (hL₀ : 0 < L₀) (hL : s*L₀ < L)
    (hcos : s*δ*L ≤ dot*L₀) (hD : D = 2*(dot-δ*s^2)) : 0 < D := by
  have h : δ*s^2*L₀ < dot*L₀ := calc
    _ = s*δ*(s*L₀) := by ring
    _ < s*δ*L := mul_lt_mul_of_pos_left hL (by positivity)
    _ ≤ _ := hcos
  linarith [lt_of_mul_lt_mul_right h hL₀.le]


/-- The inverse-cube difference can be bounded algebraically. Here M is
the common lower bound H−2 and u,v denote d₂,d₁ respectively. -/
theorem inverseCube {M u v s : ℝ} (hm : 0 < M)
    (hu : M ≤ u) (hv : u < v) (hd : v-u ≤ s) :
    0 < 1/u^3 - 1/v^3 ∧ 1/u^3 - 1/v^3 ≤ 3*s/M^4 := by
  have hu' := lt_of_lt_of_le hm hu
  have hv' := lt_trans hu' hv
  have hs : 0 < s := by linarith
  have factor : 1/u^3 - 1/v^3 = ((v-u)*(v^2+u*v+u^2))/(u^3*v^3) := by
    field_simp
    ring
  rw [factor]
  have hdiff := sub_pos.mpr hv
  constructor
  · positivity
  have hpoly : v^2+u*v+u^2 ≤ 3*v^2 := by
    nlinarith [mul_nonneg hu'.le hdiff.le, mul_nonneg hv'.le hdiff.le]
  have hn := mul_le_mul hd hpoly (by positivity) hs.le
  have hu3 := pow_le_pow_left₀ hm.le hu 3
  have hmv : M ≤ v := hu.trans hv.le
  have hb : M^4 ≤ u^3*v := by
    rw [pow_succ]
    exact mul_le_mul hu3 hmv hm.le (by positivity)
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  calc
    _ ≤ s*(3*v^2)*M^4 := mul_le_mul_of_nonneg_right hn (by positivity)
    _ ≤ s*(3*v^2)*(u^3*v) := mul_le_mul_of_nonneg_left hb (by positivity)
    _ = _ := by ring

theorem tideBound {M L s ρ : ℝ} (hM : 98 ≤ M) (hL : 0 ≤ L)
    (hu : L ≤ 2*M) (hc' : c ≤ 1) (hs : 0 < s)
    (hr : 0 < ρ) (hr' : ρ ≤ 3*s/M^4) :
    c*ρ*L < s/100000 := by
  have hm : 0 < M := by linarith
  have h1 : c*ρ ≤ 3*s/M^4 := (mul_le_of_le_one_left hr.le hc').trans hr'
  calc
    _ ≤ 3*s/M^4*(2*M) := mul_le_mul h1 hu hL (by positivity)
    _ = 6*s/M^3 := by field_simp; ring
    _ < _ := by
      apply (div_lt_iff₀ (by positivity : 0 < M^3)).mpr
      have h3 := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 98) hM 3
      linarith [mul_le_mul_of_nonneg_left h3 hs.le]

/-- Relative acceleration written as −A r + B R. The positivity of the
signed area and B imply strict growth of angular momentum. -/
theorem innerForce {s L x y X Y A B fx fy : ℝ}
    (hs : 0 < s) (hs' : s ≤ 1) (hx : 0 < x) (hy : 0 ≤ y)
    (hX : s*X ≤ L*x) (hY : Y ≤ L) (harea : 0 < x*Y-y*X)
    (hA : 1 ≤ A) (hB : 0 < B) (htide : B*L < s/100000)
    (hfx : fx = -A*x+B*X) (hfy : fy = -A*y+B*Y) :
    fx ≤ -(99/100)*x ∧ fy ≤ 1/100000 ∧ 0 < x*fy-y*fx := by
  have h : s*(B*X) < s*(x/100000) := calc
    _ = B*(s*X) := by ring
    _ ≤ B*(L*x) := mul_le_mul_of_nonneg_left hX hB.le
    _ = B*L*x := by ring
    _ < s/100000*x := mul_lt_mul_of_pos_right htide hx
    _ = _ := by ring
  refine ⟨?_,?_,?_⟩
  · linarith [lt_of_mul_lt_mul_left h hs.le, mul_le_mul_of_nonneg_right hA hx.le]
  · linarith [mul_le_mul_of_nonneg_left hY hB.le,mul_le_mul_of_nonneg_right hA hy]
  · rw [hfx,hfy]
    linarith [mul_pos hB harea]

/-- A positive angular momentum floor prevents collapse of the short edge
even when the separation estimate degenerates with the mass difference. -/
theorem clearance {s K P B ℓ : ℝ}
    (hs : 0 < s) (hs' : s ≤ 1) (hP : 0 < P) (hB : 0 < B) (hℓ : 0 < ℓ)
    (hkin : P*ℓ^2/(2*s^2) ≤ K) (hen : K < P/s+B) :
    0 < P*ℓ^2/(2*(P+B)) ∧ P*ℓ^2/(2*(P+B)) < s := by
  have h := (div_lt_iff₀ (by positivity : 0 < 2*s^2)).mp (lt_of_le_of_lt hkin hen)
  have heq : (P/s+B)*(2*s^2) = 2*P*s + 2*B*s^2 := by field_simp
  rw [heq] at h
  refine ⟨by positivity,(div_lt_iff₀ (by positivity : 0 < 2*(P+B))).mpr ?_⟩
  have hss : s^2 ≤ s := by nlinarith
  linarith [mul_le_mul_of_nonneg_left hss hB.le]

/-- At alignment, X,Y = k(x,y), with k positive. Zero angular momentum
and positive inner spin force the area derivative to be strictly negative. -/
theorem crossing {k x y X Y dx dy dX dY P Q : ℝ}
    (hk : 0 < k) (hX : X = k*x) (hY : Y = k*y)
    (hP : 0 < P) (hQ : 0 < Q) (hspin : 0 < x*dy-y*dx)
    (hzero : P*(x*dy-y*dx)+Q*(X*dY-Y*dX) = 0) :
    dx*Y-dy*X+x*dY-y*dX < 0 := by
  have houter : X*dY-Y*dX < 0 := by
    by_contra! h
    linarith [mul_pos hP hspin, mul_nonneg hQ.le h]
  have h : k*(dx*Y-dy*X+x*dY-y*dX) < k*0 := calc
    _ = X*dY-Y*dX - k^2*(x*dy-y*dx) := by rw [hX,hY]; ring
    _ < _ := by linarith [mul_pos (pow_pos hk 2) hspin]
  exact lt_of_mul_lt_mul_left h hk.le


/-- Uniform force bound when the third body is distant. In the application
both d₁ and d₂ exceed H−2. -/
theorem outerForce {d₁ d₂ : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hab : a+b = 1) (hc : 0 < c) (hc' : c ≤ 1)
    (h₁ : 98 ≤ d₁) (h₂ : 98 ≤ d₂) :
    (1+c)*(a/d₁^2+b/d₂^2) < 1/4000 := by
  have h₁' := div_le_div_of_nonneg_left ha.le (by norm_num : (0:ℝ) < 98^2)
    (pow_le_pow_left₀ (by norm_num) h₁ 2)
  have h₂' := div_le_div_of_nonneg_left hb.le (by norm_num : (0:ℝ) < 98^2)
    (pow_le_pow_left₀ (by norm_num) h₂ 2)
  have h : a/d₁^2+b/d₂^2 ≤ 1/98^2 := by linarith
  calc
    _ ≤ (1+c)*(1/98^2) := mul_le_mul_of_nonneg_left h (by positivity)
    _ < _ := by linarith

/-- A lower bound on the second derivative of radial distance gives the
lower bound used in the time comparison. -/
theorem Motion.radial (h : Motion x v f T) (hT : 0 ≤ T)
    (hf : ∀ t ∈ Icc 0 T, -(1/4000) ≤ f t) : x 0 - T^2/8000 ≤ x T := by
  have hn : Motion (fun z => -x z) (fun z => -v z) (fun z => -f z) T :=
    ⟨fun z hz => (h.velocity z hz).neg, fun z hz => (h.accel z hz).neg, by simp [h.still]⟩
  have hq := (hn.upper hT (k := 1/4000) (fun z hz => by linarith [hf z hz])).2
  linarith

theorem spinPositive (hT : 0 < T) (hinit : x 0 = 0)
    (hspin : ∀ t ∈ Icc 0 T, HasDerivAt x (v t) t)
    (htorque : ∀ t ∈ Ioo 0 T, 0 < v t) :
    StrictMonoOn x (Icc 0 T) ∧ 0 < x T := by
  have hmono : StrictMonoOn x (Icc 0 T) := by
    apply strictMonoOn_of_deriv_pos (convex_Icc _ _)
      (fun t ht => (hspin t ht).continuousAt.continuousWithinAt)
    intro t ht
    rw [(hspin t (interior_subset ht)).deriv]
    exact htorque t (by rwa [interior_Icc] at ht)
  exact ⟨hmono, hinit ▸ hmono ⟨le_rfl,hT.le⟩ ⟨hT.le,le_rfl⟩ hT⟩

/-- The marker is positive when R = k r with k > a and a+b = 1.
q₃−q₂ = (k−a)r and q₁−q₂ = −r. -/
theorem middleAtAlignment {k x y : ℝ} (hk : a < k) (hs : 0 < x^2+y^2) :
    0 < -((-x)*((k-a)*x) + (-y)*((k-a)*y)) := by
  linarith [mul_pos (sub_pos.mpr hk) hs]


/-- A is signed double area. The marker for body 2 is the negative dot
product of the two edges pointing out of that body. D is the squared side
difference. Positivity of D alone would not identify the middle body. -/
def First (A rate D marker : ℝ → ℝ) : Prop :=
  ∃ t > 0, A t = 0 ∧ HasDerivAt A (rate t) t ∧ rate t < 0 ∧
    0 < D t ∧ 0 < marker t ∧ ∀ s ∈ Ico 0 t, 0 < A s

theorem bracket {A rate D marker : ℝ → ℝ} {l r : ℝ}
    (hl : 0 < l) (hlr : l < r)
    (hleft : ∀ t ∈ Icc 0 l, 0 < A t) (hright : A r < 0)
    (hkin : ∀ t ∈ Icc l r, HasDerivAt A (rate t) t)
    (hstrip : ∀ t ∈ Icc l r, rate t < 0 ∧ 0 < D t ∧ 0 < marker t) :
    First A rate D marker := by
  have hl' := hleft l ⟨hl.le,le_rfl⟩
  have hcont : ContinuousOn A (Icc l r) :=
    fun t ht => (hkin t ht).continuousAt.continuousWithinAt
  obtain ⟨t, ht, ht0⟩ := intermediate_value_Icc' hlr.le hcont
    (show (0:ℝ) ∈ Icc (A r) (A l) from ⟨hright.le,hl'.le⟩)
  have hterm := hstrip t ht
  refine ⟨t, hl.trans_le ht.1, ht0, hkin t ht, hterm.1, hterm.2.1, hterm.2.2, ?_⟩
  intro s hs
  by_cases h : s ≤ l
  · exact hleft s ⟨hs.1,h⟩
  · have ha : StrictAntiOn A (Icc l r) := by
      apply strictAntiOn_of_deriv_neg (convex_Icc _ _) hcont
      intro z hz
      rw [(hkin z (interior_subset hz)).deriv]
      exact (hstrip z (interior_subset hz)).1
    exact ht0 ▸ ha ⟨le_of_not_ge h,hs.2.le.trans ht.2⟩ ht hs.2

abbrev Point := ℝ × ℝ

/-- Compact-time transfer using joint continuity at the reference release.
The last hypothesis is the local relation between rate and area for nearby
starts, independent of which start reaches zero first. -/
theorem robustFirst {A rate D marker : Point → ℝ → ℝ} {l r : ℝ} {p : Point}
    (hl : 0 < l) (hlr : l < r)
    (hleft : ∀ t ∈ Icc 0 l, 0 < A p t) (hright : A p r < 0)
    (hstrip : ∀ t ∈ Icc l r, rate p t < 0 ∧ 0 < D p t ∧ 0 < marker p t)
    (hA : ∀ t ∈ Icc 0 r, ContinuousAt (fun z : Point × ℝ => A z.1 z.2) (p,t))
    (hv : ∀ t ∈ Icc l r, ContinuousAt (fun z : Point × ℝ => rate z.1 z.2) (p,t))
    (hD : ∀ t ∈ Icc l r, ContinuousAt (fun z : Point × ℝ => D z.1 z.2) (p,t))
    (hm : ∀ t ∈ Icc l r, ContinuousAt (fun z : Point × ℝ => marker z.1 z.2) (p,t))
    (hkin : ∀ᶠ q in 𝓝 p, ∀ t ∈ Icc l r, HasDerivAt (A q) (rate q t) t) :
    ∀ᶠ q in 𝓝 p, First (A q) (rate q) (D q) (marker q) := by
  have left : ∀ᶠ q in 𝓝 p, ∀ t ∈ Icc 0 l, 0 < A q t := by
    apply isCompact_Icc.eventually_forall_of_forall_eventually
    intro t ht
    exact (hA t ⟨ht.1,ht.2.trans hlr.le⟩).eventually (lt_mem_nhds (hleft t ht))
  have strip : ∀ᶠ q in 𝓝 p, ∀ t ∈ Icc l r,
      rate q t < 0 ∧ 0 < D q t ∧ 0 < marker q t := by
    apply isCompact_Icc.eventually_forall_of_forall_eventually
    intro t ht
    obtain ⟨h1,h2,h3⟩ := hstrip t ht
    exact ((hv t ht).eventually (gt_mem_nhds h1)).and
      (((hD t ht).eventually (lt_mem_nhds h2)).and
       ((hm t ht).eventually (lt_mem_nhds h3)))
  have right : ∀ᶠ q in 𝓝 p, A q r < 0 := by
    have hg : ContinuousAt (fun q : Point => (q,r)) p :=
      continuousAt_id.prodMk continuousAt_const
    exact ((hA r ⟨(hl.trans hlr).le,le_rfl⟩).comp (f := fun q : Point => (q,r)) (x := p) hg).eventually (gt_mem_nhds hright)
  filter_upwards [left,right,strip,hkin] with q hlq hrq hsq hdq
  exact bracket hl hlr hlq hrq hdq hsq


/-- A single simple first event supplies the time strip in robustFirst.
The common existence interval and the joint continuity of the trajectory
observables are hypotheses. -/
theorem simplePersists {A rate D marker : Point → ℝ → ℝ} {T t : ℝ} {p : Point}
    (ht : 0 < t) (hT : t < T) (h0 : A p t = 0)
    (hbefore : ∀ s ∈ Ico 0 t, 0 < A p s)
    (hcross : rate p t < 0 ∧ 0 < D p t ∧ 0 < marker p t)
    (hA : ∀ s ∈ Icc 0 T, ContinuousAt (fun z : Point × ℝ => A z.1 z.2) (p,s))
    (hv : ∀ s ∈ Icc 0 T, ContinuousAt (fun z : Point × ℝ => rate z.1 z.2) (p,s))
    (hD : ∀ s ∈ Icc 0 T, ContinuousAt (fun z : Point × ℝ => D z.1 z.2) (p,s))
    (hm : ∀ s ∈ Icc 0 T, ContinuousAt (fun z : Point × ℝ => marker z.1 z.2) (p,s))
    (hkin : ∀ᶠ q in 𝓝 p, ∀ z ∈ Icc 0 T, HasDerivAt (A q) (rate q z) z) :
    ∀ᶠ q in 𝓝 p, First (A q) (rate q) (D q) (marker q) := by
  have ht' : t ∈ Icc 0 T := ⟨ht.le,hT.le⟩
  have hc : ContinuousAt (fun s : ℝ => (p,s)) t :=
    continuousAt_const.prodMk continuousAt_id
  have he : ∀ᶠ s in 𝓝 t, rate p s < 0 ∧ 0 < D p s ∧ 0 < marker p s :=
    (((hv t ht').comp hc).eventually (gt_mem_nhds hcross.1)).and
      ((((hD t ht').comp hc).eventually (lt_mem_nhds hcross.2.1)).and
       (((hm t ht').comp hc).eventually (lt_mem_nhds hcross.2.2)))
  obtain ⟨ε,hε,hnear⟩ := Metric.eventually_nhds_iff.mp he
  let δ := min ε (min t (T-t))/2
  have hδ : 0 < δ := by
    have := sub_pos.mpr hT
    unfold δ
    positivity
  have hbound : δ < ε ∧ δ < t ∧ δ < T-t := by
    have h := min_le_right ε (min t (T-t))
    have h1 := h.trans (min_le_left _ _)
    have h2 := h.trans (min_le_right _ _)
    have h3 := min_le_left ε (min t (T-t))
    unfold δ at *
    exact ⟨by linarith,by linarith,by linarith⟩
  have hl : 0 < t-δ := sub_pos.mpr hbound.2.1
  have hr : t+δ ≤ T := by linarith [hbound.2.2]
  have hsub : Icc (t-δ) (t+δ) ⊆ Icc 0 T := Icc_subset_Icc hl.le hr
  have hs : ∀ s ∈ Icc (t-δ) (t+δ), rate p s < 0 ∧ 0 < D p s ∧ 0 < marker p s := by
    intro s h
    apply hnear
    rw [Real.dist_eq, abs_lt]
    constructor <;> linarith [h.1,h.2,hbound.1]
  have hright : A p (t+δ) < 0 := by
    have hk := hkin.self_of_nhds
    have ha : StrictAntiOn (A p) (Icc (t-δ) (t+δ)) := by
      apply strictAntiOn_of_deriv_neg (convex_Icc _ _)
        (fun z hz => (hk z (hsub hz)).continuousAt.continuousWithinAt)
      intro z hz
      rw [(hk z (hsub (interior_subset hz))).deriv]
      exact (hs z (interior_subset hz)).1
    rw [← h0]
    exact ha ⟨by linarith,by linarith⟩ ⟨by linarith,le_rfl⟩ (by linarith)
  exact robustFirst hl (by linarith : t-δ < t+δ)
    (fun s h => hbefore s ⟨h.1,by linarith [h.2]⟩) hright hs
    (fun s h => hA s ⟨h.1,h.2.trans hr⟩)
    (fun s h => hv s (hsub h)) (fun s h => hD s (hsub h)) (fun s h => hm s (hsub h))
    (hkin.mono fun _ h s h' => h s (hsub h'))


def d₁sq (p : Point) := (p.1+1/2)^2 + p.2^2
def d₂sq (p : Point) := (p.1-1/2)^2 + p.2^2

/-- If the reference event persists, the left-hand perturbations give an
open set of scalene releases. Here K is a prescribed lower bound for the
longest side divided by the unit base. -/
theorem scaleneOpen {H K : ℝ} (hK : 1 ≤ K) (hH : K < H)
    {A rate D marker : Point → ℝ → ℝ}
    (hinit : ∀ q, D q 0 = d₁sq q - d₂sq q)
    (hc : ∀ᶠ q in 𝓝 ((0,H) : Point), ∀ t > 0,
       A q t = 0 → (∀ s ∈ Ico 0 t, 0 < A q s) → ContinuousOn (D q) (Icc 0 t))
    (hfirst : ∀ᶠ q in 𝓝 ((0,H) : Point), First (A q) (rate q) (D q) (marker q)) :
    ∃ U : Set Point, IsOpen U ∧ U.Nonempty ∧ ∀ q ∈ U,
      K < q.2 ∧ 1 < d₁sq q ∧ d₁sq q < d₂sq q ∧ K^2 < d₂sq q ∧
      ∃ t > 0, A q t = 0 ∧ HasDerivAt (A q) (rate q t) t ∧ rate q t < 0 ∧
        0 < marker q t ∧ (∀ s ∈ Ico 0 t, 0 < A q s) ∧
        D q 0 < 0 ∧ 0 < D q t ∧ ∃ s ∈ Ioo 0 t, D q s = 0 := by
  obtain ⟨r,hr,hclose⟩ := Metric.eventually_nhds_iff.mp (hc.and hfirst)
  let U : Set Point := Metric.ball ((0,H) : Point) r ∩
    {q : Point | q.1 < 0} ∩ {q : Point | K < q.2}
  have hu : IsOpen U :=
    (Metric.isOpen_ball.inter (isOpen_lt continuous_fst continuous_const)).inter
      (isOpen_lt continuous_const continuous_snd)
  have hn : U.Nonempty := by
    refine ⟨(-r/2,H),⟨?_,show -r/2 < 0 by linarith⟩,hH⟩
    rw [Metric.mem_ball, Prod.dist_eq]
    simp only [Real.dist_eq, sub_zero, sub_self, abs_zero, max_lt_iff]
    rw [abs_of_neg (show -r/2 < 0 by linarith)]
    exact ⟨by linarith,hr⟩
  refine ⟨U,hu,hn,?_⟩
  rintro q ⟨⟨hball,hx⟩,hy⟩
  change q.1 < 0 at hx
  change K < q.2 at hy
  obtain ⟨hcont,t,ht,hzero,hder,hneg,hd,hmark,hpre⟩ :=
    hclose (Metric.mem_ball.mp hball)
  have horder : d₁sq q < d₂sq q := by
    unfold d₁sq d₂sq
    linarith
  have hlarge : K^2 < d₁sq q := by
    unfold d₁sq
    nlinarith [sq_nonneg (q.1+1/2)]
  have hstart : D q 0 < 0 := by rw [hinit]; exact sub_neg.mpr horder
  have hbase : 1 < d₁sq q := by nlinarith
  refine ⟨hy,hbase,horder,hlarge.trans horder,t,ht,hzero,hder,hneg,hmark,hpre,hstart,hd,?_⟩
  obtain ⟨s,hs,hroot⟩ := intermediate_value_Icc ht.le (hcont t ht hzero hpre)
    (show (0:ℝ) ∈ Icc (D q 0) (D q t) from ⟨hstart.le,hd.le⟩)
  have hne : s ≠ 0 := by intro eq; rw [eq] at hroot; linarith
  have hne' : s ≠ t := by intro eq; rw [eq] at hroot; linarith
  exact ⟨s,⟨lt_of_le_of_ne hs.1 (Ne.symm hne),lt_of_le_of_ne hs.2 hne'⟩,hroot⟩


#print axioms SideOrder.launchGap
#print axioms SideOrder.openingAcceleration
#print axioms SideOrder.Rest.opens
#print axioms SideOrder.noThree
#print axioms SideOrder.comparison
#print axioms SideOrder.positiveGap
#print axioms SideOrder.inverseCube
#print axioms SideOrder.tideBound
#print axioms SideOrder.innerForce
#print axioms SideOrder.clearance
#print axioms SideOrder.crossing
#print axioms SideOrder.bracket
#print axioms SideOrder.robustFirst
#print axioms SideOrder.scaleneOpen
#print axioms SideOrder.outerForce
#print axioms SideOrder.Motion.radial
#print axioms SideOrder.spinPositive
#print axioms SideOrder.middleAtAlignment
#print axioms SideOrder.simplePersists

end
end SideOrder
