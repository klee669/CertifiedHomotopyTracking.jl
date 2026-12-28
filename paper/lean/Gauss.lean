import Tube
import Link
noncomputable section
namespace Two
-- Gaussian integers and polynomials in the local coordinate. All calculations
-- that depend on the actual witness are exact integer computations.
structure Gauss where
  x : ℤ
  y : ℤ
namespace Gauss
def add (a b : Gauss) := Gauss.mk (a.x+b.x) (a.y+b.y)
def neg (a : Gauss) := Gauss.mk (-a.x) (-a.y)
def mul (a b : Gauss) := Gauss.mk (a.x*b.x-a.y*b.y) (a.x*b.y+a.y*b.x)
def mag (a : Gauss) : ℤ := |a.x| + |a.y|
def val (a : Gauss) : ℂ := a.x + a.y * Complex.I
@[simp] theorem val_add (a b : Gauss) : (a.add b).val = a.val + b.val := by
  unfold add val; push_cast; ring
@[simp] theorem val_neg (a : Gauss) : a.neg.val = -a.val := by
  unfold neg val; push_cast; ring
@[simp] theorem val_mul (a b : Gauss) : (a.mul b).val = a.val * b.val := by
  unfold mul val
  push_cast
  linear_combination -(a.y : ℂ)*b.y * Complex.I_sq
theorem bound (a : Gauss) : ‖a.val‖ ≤ (a.mag : ℝ) := by
  unfold val mag
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, Complex.norm_I, mul_one]
  simp [Complex.norm_intCast]
end Gauss
abbrev P := List Gauss
namespace P
def add : P → P → P
  | [], v => v
  | a::u, [] => a::u
  | a::u, b::v => a.add b :: add u v
def neg (f : P) := f.map Gauss.neg
def sub (f g : P) := add f (neg g)
def scale (a : Gauss) (f : P) := f.map (Gauss.mul a)
def shift (f : P) : P := ⟨0,0⟩ :: f
def mul : P → P → P
  | [], _ => []
  | a::u, v => add (scale a v) (shift (mul u v))
def val (z : ℂ) : P → ℂ
  | [] => 0
  | a::u => a.val + z * val z u
def cost : P → ℤ
  | [] => 0
  | a::u => a.mag + cost u
variable (z : ℂ) (f g : P)
@[simp] theorem val_add : val z (add f g) = val z f + val z g := by
  induction f generalizing g with
  | nil => simp [val,add]
  | cons a u ih => cases g <;> simp [add,val,ih] <;> ring
@[simp] theorem val_neg : val z (neg f) = - val z f := by
  unfold neg
  induction f <;> simp_all [val] <;> ring
@[simp] theorem val_sub : val z (sub f g) = val z f - val z g := by
  simp [sub,sub_eq_add_neg]
@[simp] theorem val_scale (a : Gauss) : val z (scale a f) = a.val * val z f := by
  unfold scale
  induction f <;> simp_all [val] <;> ring
@[simp] theorem val_shift : val z (shift f) = z * val z f := by
  simp [shift, val, Gauss.val]
@[simp] theorem val_mul : val z (mul f g) = val z f * val z g := by
  induction f <;> simp_all [mul,val] <;> ring
@[simp] theorem val_const (a : Gauss) : val z [a] = a.val := by simp [val]
theorem bound (hz : ‖z‖ ≤ 1) : ‖val z f‖ ≤ (cost f : ℝ) := by
  induction f with
  | nil => simp [val,cost]
  | cons a f ih =>
    rw [val,cost,Int.cast_add]
    refine (norm_add_le _ _).trans (add_le_add a.bound ?_)
    rw [norm_mul]
    exact (mul_le_of_le_one_left (norm_nonneg _) hz).trans ih

-- Extract v²(1-v)² times a linear polynomial, retaining the exact remainder.
def lead (f : P) : P :=
  let a : Gauss := (f[2]?).getD (Gauss.mk 0 0)
  [a, ((f[3]?).getD (Gauss.mk 0 0)).add (a.add a)]
def bump (f : P) : P := shift (shift (sub (sub f (shift f)) (shift (sub f (shift f)))))
def tight (f : P) : ℤ := cost (lead f) + 16 * cost (sub f (bump (lead f)))
theorem tight_bound (v : ℝ) (hv : v ∈ Set.Icc (0:ℝ) 1) :
    ‖val v f‖ ≤ (tight f : ℝ)/16 := by
  have hz : ‖(v:ℂ)‖ ≤ 1 := by simpa [Complex.norm_real, Real.norm_eq_abs,abs_of_nonneg hv.1] using hv.2
  have h : ‖(v:ℂ)*(1-v)‖ ≤ 1/4 := by
    rw [← Complex.ofReal_one, ← Complex.ofReal_sub, ← Complex.ofReal_mul,
      Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (mul_nonneg hv.1 (sub_nonneg.mpr hv.2))]
    nlinarith [sq_nonneg (v-1/2)]
  have hb : ‖val v (bump (lead f))‖ ≤ (cost (lead f) : ℝ)/16 := by
    rw [show val v (bump (lead f)) = ((v:ℂ)*(1-v))^2 * val v (lead f) by
          simp only [bump,val_shift,val_sub]; ring, norm_mul, norm_pow]
    have l := mul_le_mul (pow_le_pow_left₀ (norm_nonneg _) h 2)
      (bound v (lead f) hz) (norm_nonneg _) (by norm_num)
    linarith
  have hs := bound v (sub f (bump (lead f))) hz
  rw [val_sub] at hs
  unfold tight
  push_cast
  linarith [norm_sub_norm_le (val v f) (val v (bump (lead f)))]
end P
end Two
