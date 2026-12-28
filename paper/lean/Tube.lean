import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Push
import Mathlib.Tactic.LinearCombination

/- A normalized error polynomial with coefficient mass < 1.
   No assumed Lipschitz bound on its Jacobian is needed. -/
noncomputable section
open Filter Topology
namespace CHT

/-- A pair x, y is close relative to the slack of x in a disc of radius b.
    The relation is asymmetric. The crucial estimate is stable under products. -/
structure Pair (a b : ℝ) (x y : ℂ) : Prop where
  left : ‖x‖ ≤ b
  right : ‖y‖ ≤ b
  diff : ‖y - x‖ ≤ a * (b - ‖x‖)

namespace Pair
variable {a b c : ℝ} {x y u v : ℂ}

theorem const (ha : 0 ≤ a) (hx : ‖x‖ ≤ b) : Pair a b x x :=
  ⟨hx, hx, by simpa using mul_nonneg ha (sub_nonneg.mpr hx)⟩

theorem add (ha : 0 ≤ a) (p : Pair a b x y) (s : Pair a c u v) :
    Pair a (b+c) (x+u) (y+v) := by
  refine ⟨(norm_add_le _ _).trans (add_le_add p.left s.left),
    (norm_add_le _ _).trans (add_le_add p.right s.right), ?_⟩
  rw [show y + v - (x + u) = y - x + (v - u) by ring]
  calc
    _ ≤ a*(b-‖x‖) + a*(c-‖u‖) := (norm_add_le _ _).trans (add_le_add p.diff s.diff)
    _ = a*((b+c) - (‖x‖+‖u‖)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (sub_le_sub_left (norm_add_le _ _) _) ha

theorem mul (p : Pair a b x y) (s : Pair a c u v) :
    Pair a (b*c) (x*u) (y*v) := by
  have hb := (norm_nonneg x).trans p.left
  refine ⟨by rw [norm_mul]; exact mul_le_mul p.left s.left (norm_nonneg _) hb,
    by rw [norm_mul]; exact mul_le_mul p.right s.right (norm_nonneg _) hb, ?_⟩
  rw [show y*v-x*u = (y-x)*v+x*(v-u) by ring, norm_mul x u]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, norm_mul]
  calc
    _ ≤ a*(b-‖x‖)*c + ‖x‖*(a*(c-‖u‖)) :=
      add_le_add (mul_le_mul p.diff s.right (norm_nonneg _)
        ((norm_nonneg _).trans p.diff)) (mul_le_mul_of_nonneg_left s.diff (norm_nonneg _))
    _ = _ := by ring

theorem shrink (ha : 0 ≤ a) (p : Pair a b x y) (h : b ≤ c) (hc : c ≤ 1) :
    Pair (a*c) 1 x y := by
  refine ⟨p.left.trans (h.trans hc),p.right.trans (h.trans hc),p.diff.trans ?_⟩
  rw [mul_assoc]
  apply mul_le_mul_of_nonneg_left _ ha
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) (norm_nonneg x)]

end Pair

variable {ι : Type} [Fintype ι] {T : Type} [TopologicalSpace T]

/-- An expression supplies the same coefficient budget for every parameter.
    Here and below all polydiscs have been normalized to radius one. -/
def Budget (F : T → (ι → ℂ) → ι → ℂ) (q : ℝ) : Prop :=
  ∀ (t : T) (a : ℝ) (_ : 0 ≤ a) (x y : ι → ℂ),
    (∀ i, Pair a 1 (x i) (y i)) → ∀ i, Pair a q (F t x i) (F t y i)

def iter (F : T → (ι → ℂ) → ι → ℂ) : ℕ → T → ι → ℂ
  | 0, _ => 0
  | n+1, t => F t (iter F n t)

variable {F : T → (ι → ℂ) → ι → ℂ} {q : ℝ}

omit [Fintype ι] [TopologicalSpace T] in
theorem comparison (hq : 0 ≤ q) (hlt : q < 1) (h : Budget F q)
    (t : T) (y : ι → ℂ) (hy : ∀ i, ‖y i‖ ≤ 1) (n : ℕ) :
    ∀ i, Pair (q^n) 1 (iter F n t i) (((F t)^[n] y) i) := by
  induction n with
  | zero =>
    intro i
    constructor <;> simp [iter, hy i]
  | succ n ih =>
    intro i
    rw [Function.iterate_succ_apply', iter, pow_succ]
    exact (h t _ (pow_nonneg hq n) _ _ ih i).shrink (pow_nonneg hq n) le_rfl hlt.le

omit [TopologicalSpace T] in
theorem iter_dist (hq : 0 ≤ q) (hlt : q < 1) (h : Budget F q)
    (t : T) (y : ι → ℂ) (hy : ∀ i, ‖y i‖ ≤ 1) (n : ℕ) :
    dist (iter F n t) ((F t)^[n] y) ≤ q^n := by
  rw [dist_comm]
  apply (dist_pi_le_iff (pow_nonneg hq n)).mpr
  intro i
  rw [Complex.dist_eq]
  exact (comparison hq hlt h t y hy n i).diff.trans
    (mul_le_of_le_one_right (pow_nonneg hq n) (sub_le_self _ (norm_nonneg _)))

/-- Continuous unique fixed point in each closed unit polydisc. The input
    is a coefficient majorant, not a bound on the Jacobian. -/
theorem tube_fixed (hq : 0 ≤ q) (hlt : q < 1) (h : Budget F q)
    (hc : Continuous (fun u : T × (ι → ℂ) => F u.1 u.2)) :
    ∃ w : T → ι → ℂ, Continuous w ∧ ∀ t, (∀ i, ‖w t i‖ ≤ q) ∧ F t (w t) = w t ∧
      ∀ y, (∀ i, ‖y i‖ ≤ 1) → F t y = y → y = w t := by
  have hzero (i : ι) : Pair 0 1 ((0 : ι → ℂ) i) ((0 : ι → ℂ) i) := by constructor <;> simp
  have step (t : T) (n : ℕ) : dist (iter F n t) (iter F (n+1) t) ≤ 1 * q^n := by
    have e (k : ℕ) : iter F (k+1) t = (F t)^[k] (F t 0) := by
      induction k with
      | zero => rfl
      | succ k ih => rw [iter, ih, Function.iterate_succ_apply']
    rw [one_mul, e]
    exact iter_dist hq hlt h t _ (fun i => (h t 0 le_rfl 0 0 hzero i).left.trans hlt.le) n
  choose w hw using fun t => cauchySeq_tendsto_of_complete
    (cauchySeq_of_le_geometric q 1 (f := fun n => iter F n t) hlt (step t))
  have hpow := tendsto_pow_atTop_nhds_zero_of_lt_one hq hlt
  have hu : TendstoUniformly (iter F) w atTop := by
    apply Metric.tendstoUniformly_iff.mpr
    intro ε hε
    have hlim : Tendsto (fun n : ℕ => 1 * q^n / (1-q)) atTop (𝓝 0) := by
      simpa using (hpow.const_mul 1).div_const (1-q)
    filter_upwards [hlim.eventually (gt_mem_nhds hε)] with n hn t
    rw [dist_comm]
    exact lt_of_le_of_lt (dist_le_of_le_geometric_of_tendsto q 1 hlt (step t) (hw t) n) hn
  have hi (n : ℕ) : Continuous (iter F n) := by
    induction n with
    | zero => exact continuous_const
    | succ n ih => exact hc.comp (continuous_id.prodMk ih)
  refine ⟨w, hu.continuous (Eventually.of_forall hi).frequently, ?_⟩
  intro t
  have c : Continuous (F t) := hc.comp (continuous_const.prodMk continuous_id)
  have fp : F t (w t) = w t := tendsto_nhds_unique
    ((c.tendsto _).comp (hw t)) ((hw t).comp (tendsto_add_atTop_nat 1))
  have hw1 (i : ι) : ‖w t i‖ ≤ 1 := by
    refine le_of_tendsto ((continuous_apply i).continuousAt.tendsto.comp (hw t)).norm ?_
    exact Eventually.of_forall (fun n => (comparison hq hlt h t 0 (by simp) n i).left)
  refine ⟨fun i => ?_, fp, ?_⟩
  · rw [← fp]
    exact (h t 0 le_rfl _ _ (fun j => Pair.const le_rfl (hw1 j)) i).left
  · intro y hy fy
    have lim : Tendsto (fun n => iter F n t) atTop (𝓝 y) := by
      apply tendsto_iff_dist_tendsto_zero.mpr
      refine squeeze_zero (fun _ => dist_nonneg) (fun n => ?_) hpow
      have eqn : (F t)^[n] y = y := Function.IsFixedPt.iterate fy n
      simpa only [eqn] using iter_dist hq hlt h t y hy n
    exact tendsto_nhds_unique lim (hw t)

/-- Every small perturbation of the residual has a zero, so a square
    left multiplier must be invertible. No inverse witness is needed. -/
theorem tube_root (hq : 0 ≤ q) (hlt : q < 1) (h : Budget F q)
    (hc : Continuous (fun u : T × (ι → ℂ) => F u.1 u.2))
    (G : T → (ι → ℂ) → ι → ℂ) (A : T → (ι → ℂ) →ₗ[ℂ] (ι → ℂ))
    (hFG : ∀ t x, F t x = x - A t (G t x)) :
    ∃ w : T → ι → ℂ, Continuous w ∧ ∀ t, (∀ i, ‖w t i‖ ≤ q) ∧ G t (w t) = 0 ∧
      ∀ y, (∀ i, ‖y i‖ ≤ 1) → G t y = 0 → y = w t := by
  obtain ⟨w, hw, sol⟩ := tube_fixed hq hlt h hc
  refine ⟨w, hw, fun t => ?_⟩
  have surj : Function.Surjective (A t) := by
    intro b
    let δ := (1-q)/2
    have pos : 0 < δ := by unfold δ; linarith
    let c := δ / (1+‖b‖)
    have cp : 0 < c := by unfold c; positivity
    let d := (c : ℂ) • b
    have small : ‖d‖ ≤ δ := by
      unfold d
      rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos cp]
      calc
        _ ≤ c * (1+‖b‖) := mul_le_mul_of_nonneg_left (by linarith) cp.le
        _ = δ := div_mul_cancel₀ δ (by positivity)
    let J := fun s x => F s x + d
    have hb : Budget J (q+δ) := by
      intro s a ha x y rel i
      exact (h s a ha x y rel i).add ha
        (Pair.const ha ((norm_le_pi_norm d i).trans small))
    have cont : Continuous (fun u : T × (ι → ℂ) => J u.1 u.2) := hc.add continuous_const
    obtain ⟨v, _, sv⟩ := tube_fixed (add_nonneg hq pos.le) (by unfold δ; linarith) hb cont
    have e : v t - A t (G t (v t)) + d = v t := by
      rw [← hFG]
      exact (sv t).2.1
    have hd : A t (G t (v t)) = d := by
      have e' : v t + (d - A t (G t (v t))) = v t + 0 := by
        calc
          _ = v t - A t (G t (v t)) + d := by abel
          _ = v t + 0 := by rw [add_zero]; exact e
      exact (sub_eq_zero.mp (add_left_cancel e')).symm
    refine ⟨(c : ℂ)⁻¹ • G t (v t), ?_⟩
    rw [map_smul, hd]
    exact inv_smul_smul₀ (Complex.ofReal_ne_zero.mpr cp.ne') _
  have inj := LinearMap.injective_iff_surjective.mpr surj
  obtain ⟨bnd, fix, uniq⟩ := sol t
  refine ⟨bnd, inj ?_, fun y hy gy => uniq y hy ?_⟩
  · rw [map_zero]
    rw [hFG] at fix
    exact sub_eq_self.mp fix
  · rw [hFG, gy, map_zero, sub_zero]

/-- A certificate compiler can combine Bernstein terms using these lemmas.
    The majorant polynomial is checked separately to be constant. -/
theorem addBound {x y b c : ℝ} (h : |x| ≤ b) (k : |y| ≤ c) : |x+y| ≤ b+c :=
  (abs_add_le _ _).trans (add_le_add h k)

theorem termBound {x b : ℝ} (h : |x| ≤ b) {w : ℝ} (hw : 0 ≤ w) :
    |x*w| ≤ b*w := by
  rw [abs_mul, abs_of_nonneg hw]
  exact mul_le_mul_of_nonneg_right h hw

theorem castBound {x b : ℝ} (h : |x| ≤ b) : ‖(x : ℂ)‖ ≤ b := by
  rwa [Complex.norm_real, Real.norm_eq_abs]

#print axioms tube_root
end CHT
