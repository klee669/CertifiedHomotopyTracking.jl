import System
noncomputable section
namespace Two
open P
def D : ℤ := 2^272
def d : ℝ := D
theorem dp : 0 < d := by norm_num [d,D]
theorem dc : (D:ℂ) = (d:ℂ) := by simp [d]
theorem dn : (d:ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr dp.ne'
def ev (p : P) (s : Time) := val s.val p / d
def tau (j k : ℤ) (s : Time) := (j + k * s.val)/2
def size (r : ℤ) : ℝ := r/d
def unit : P := [⟨D,0⟩]
def sc (m : ℤ) (p : P) := scale ⟨m,0⟩ p
def im (p : P) := scale ⟨0,1⟩ p
def tt (j k : ℤ) : P := [⟨j,0⟩,⟨k,0⟩]
def ex (j k : ℤ) (x y : P) :=
  sub (add (sc 32 (sub (mul x x) (mul unit unit))) (sc (16*D) (im (sub y unit))))
      (sc (D*D) (tt j k))
def ey (j k : ℤ) (x y : P) :=
  sub (add (sc 32 (sub (mul y y) (mul unit unit))) (sc (16*D) (sub x unit)))
      (sc (D*D) (im (tt j k)))
def l (i : Bool) (a b : P) := sub (if i then [] else sc 2 unit) (add (sc 4 a) b)
def u (i : Bool) (a b : P) := sub (if i then sc 2 unit else []) (add (im a) (sc 4 b))

structure Cert where
  x : P
  y : P
  a : P
  b : P
  c : P
  e : P
  r : ℤ

namespace Cert
def center (f : Cert) (s : Time) := pair (ev f.x s) (ev f.y s)
def col1 (f : Cert) (s : Time) := pair (ev f.a s) (ev f.b s)
def col2 (f : Cert) (s : Time) := pair (ev f.c s) (ev f.e s)
def row (i : Bool) (a b : P) : Prop :=
  4*(cost a + cost b) ≤ 3*D ∧ 8*cost (l i a b) ≤ D ∧ 8*cost (u i a b) ≤ D
def checks (f : Cert) (j k : ℤ) : Prop :=
  (0 < f.r ∧ 1000*f.r ≤ D) ∧
  (20*cost (sub f.x unit) ≤ D ∧ 20*cost (sub f.y unit) ≤ D) ∧
  (5*tight (ex j k f.x f.y) ≤ 1536*f.r*D ∧ 5*tight (ey j k f.x f.y) ≤ 1536*f.r*D) ∧
  row false f.a f.c ∧ row true f.b f.e
instance (i : Bool) (a b : P) : Decidable (row i a b) := by unfold row; infer_instance
instance (f : Cert) (j k : ℤ) : Decidable (checks f j k) := by unfold checks; infer_instance

theorem vc (s : Time) : val s.val unit = d := by simp [unit,Gauss.val,dc]
theorem norm_le (p : P) (s : Time) : ‖val s.val p‖ ≤ (cost p:ℝ) := by
  apply bound
  rw [Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg s.property.1]
  exact s.property.2
theorem small (p : P) (s : Time) (h : 20*cost (sub p unit) ≤ D) :
    ‖ev p s - 1‖ ≤ 1/20 := by
  have eq : ev p s - 1 = val s.val (sub p unit) / d := by
    rw [val_sub,vc]; unfold ev; generalize heq : (d:ℂ) = w; have hw : w ≠ 0 := heq ▸ dn; field_simp
  have ht : 20*(cost (sub p unit) : ℝ) ≤ d := by unfold d; exact_mod_cast h
  rw [eq,norm_div,Complex.norm_real,Real.norm_eq_abs,abs_of_pos dp,div_le_iff₀ dp]
  linarith [norm_le (sub p unit) s]
theorem big (s : Time) (p : P) (z : ℂ) (r : ℤ)
    (h : 5*tight p ≤ 1536*r*D) (he : val s.val p = 32*(d:ℂ)^2*z) :
    ‖z‖ ≤ 3*size r/5 := by
  have ht : 5*(tight p:ℝ) ≤ 1536*(r:ℝ)*d := by unfold d; exact_mod_cast h
  have g := tight_bound p s.val s.property
  rw [he,norm_mul,norm_mul,norm_pow,Complex.norm_real,Real.norm_eq_abs,abs_of_pos dp] at g
  norm_num at g
  unfold size
  have hd := dp
  rw [show 3*((r:ℝ)/d)/5 = 3*r/(5*d) by ring, le_div_iff₀ (by positivity)]
  apply le_of_mul_le_mul_left _ hd
  linarith

theorem hr (f : Cert) {j k : ℤ} (h : f.checks j k) :
    0 < size f.r ∧ size f.r ≤ 1/1000 := by
  have h1 : 0 < (f.r:ℝ) := by exact_mod_cast h.1.1
  have h2 : 1000*(f.r:ℝ) ≤ d := by unfold d; exact_mod_cast h.1.2
  exact ⟨div_pos h1 dp, (div_le_iff₀ dp).mpr (by linarith)⟩

theorem rowOk (s : Time) (i : Bool) (a b : P) (h : row i a b) :
    ‖ev a s‖ + ‖ev b s‖ ≤ 3/4 ∧ ‖sl i (ev a s) (ev b s)‖ ≤ 1/16 ∧
    ‖sr i (ev a s) (ev b s)‖ ≤ 1/16 := by
  have hl : sl i (ev a s) (ev b s) = val s.val (l i a b) / (2*d) := by
    have nn := dn
    cases i <;> simp [sl,ev,l,sc,Gauss.val,unit,dc,P.val] <;> field_simp [nn] <;> ring
  have hu : sr i (ev a s) (ev b s) = val s.val (u i a b) / (2*d) := by
    have nn := dn
    cases i <;> simp [sr,ev,u,sc,im,Gauss.val,unit,dc,P.val] <;> field_simp [nn] <;> ring
  have h1 : 4*((cost a:ℝ)+cost b) ≤ 3*d := by unfold d; exact_mod_cast h.1
  have h2 : 8*(cost (l i a b):ℝ) ≤ d := by unfold d; exact_mod_cast h.2.1
  have h3 : 8*(cost (u i a b):ℝ) ≤ d := by unfold d; exact_mod_cast h.2.2
  rw [hl,hu]
  simp only [ev,norm_div,norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos dp]
  norm_num
  refine ⟨?_,?_,?_⟩
  · rw [← add_div,div_le_iff₀ dp]; linarith [norm_le a s,norm_le b s]
  · rw [div_le_iff₀ (by have := dp; positivity)]; linarith [norm_le (l i a b) s]
  · rw [div_le_iff₀ (by have := dp; positivity)]; linarith [norm_le (u i a b) s]

set_option maxHeartbeats 800000 in
theorem good (f : Cert) (j k : ℤ) (h : f.checks j k) (s : Time) :
    Good (tau j k s) (center f s) (size f.r) (col1 f s) (col2 f s) := by
  refine ⟨?_,?_,?_⟩
  · rintro (_|_)
    · exact small f.x s h.2.1.1
    · exact small f.y s h.2.1.2
  · rintro (_|_)
    · apply big s _ _ _ h.2.2.1.1
      simp [ex,H,center,pair,sc,im,tt,P.val,Gauss.val,unit,dc,ev,tau]
      generalize heq : (d:ℂ) = w; have hw : w ≠ 0 := heq ▸ dn; field_simp; ring
    · apply big s _ _ _ h.2.2.1.2
      simp [ey,H,center,pair,sc,im,tt,P.val,Gauss.val,unit,dc,ev,tau]
      generalize heq : (d:ℂ) = w; have hw : w ≠ 0 := heq ▸ dn; field_simp; ring
  · rintro (_|_)
    · exact rowOk s false _ _ h.2.2.2.1
    · exact rowOk s true _ _ h.2.2.2.2

theorem cev (p : P) : Continuous (ev p) := by
  suffices hc : Continuous (fun s : Time => val s.val p) from hc.div_const _
  induction p with
  | nil => exact continuous_const
  | cons x p ih =>
    simp only [val]
    fun_prop
theorem segment (f : Cert) (j k : ℤ) (h : f.checks j k) :
    ∃ z : Time → V, Continuous z ∧ ∀ s, Isolated (tau j k s) (center f s) (size f.r) (z s) := by
  apply solve _ _ (col1 f) (col2 f) _ (hr f h).1 (hr f h).2 _ _ _ _ (good f j k h)
  · unfold tau; fun_prop
  all_goals
    apply continuous_pi
    rintro (_|_) <;> exact cev _
end Cert
end Two
