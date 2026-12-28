import Gauss
noncomputable section
open CHT
namespace Two

abbrev V := Bool → ℂ
def pair (x y : ℂ) : V := fun i => if i then y else x
def H (t : ℝ) (z : V) : V :=
  pair (z false ^ 2 - 1 + Complex.I * (z true - 1) / 2 - t / 16)
       (z true ^ 2 - 1 + (z false - 1) / 2 - Complex.I * t / 16)

def Inside (z p : V) (r : ℝ) : Prop := ∀ i, ‖z i - p i‖ ≤ r
def sl (i : Bool) (u v : ℂ) := (if i then 0 else 1) - (2*u + v/2)
def sr (i : Bool) (u v : ℂ) := (if i then 1 else 0) - (Complex.I*u/2 + 2*v)
def Good (t : ℝ) (p : V) (r : ℝ) (a b : V) : Prop :=
  (∀ i, ‖p i - 1‖ ≤ 1/20) ∧ (∀ i, ‖H t p i‖ ≤ 3*r/5) ∧
  (∀ i, ‖a i‖ + ‖b i‖ ≤ 3/4 ∧ ‖sl i (a i) (b i)‖ ≤ 1/16 ∧ ‖sr i (a i) (b i)‖ ≤ 1/16)
def lift (p : V) (r : ℝ) (w : V) : V := fun i => p i + (r:ℂ)*w i
def op (a b : V) (r : ℝ) : V →ₗ[ℂ] V where
  toFun z i := (a i * z false + b i * z true) / r
  map_add' := by intros; funext; simp; ring
  map_smul' := by intros; funext; simp; ring
def err (p : V) (t r : ℝ) (a b : V) (w : V) : V := w - op a b r (H t (lift p r w))
def remn (r : ℝ) (s e w : ℂ) := e / r + (2*(s-1))*w + (r:ℂ)*(w*w)

set_option maxHeartbeats 600000 in
theorem expand (t r : ℝ) (hr : 0 < r) (p a b w : V) (i : Bool) :
    err p t r a b w i =
      (-a i) * remn r (p false) (H t p false) (w false) +
      (-b i) * remn r (p true) (H t p true) (w true) +
      sl i (a i) (b i) * w false + sr i (a i) (b i) * w true := by
  have hn := Complex.ofReal_ne_zero.mpr hr.ne'
  cases i <;> simp [H, pair, sl, sr, remn, err, lift, op] <;> field_simp <;> ring

theorem weaken {α u v : ℝ} {x y : ℂ} (ha : 0 ≤ α) (p : Pair α u x y)
    (h : u ≤ v) : Pair α v x y :=
  ⟨p.left.trans h, p.right.trans h, p.diff.trans
     (mul_le_mul_of_nonneg_left (sub_le_sub h le_rfl) ha)⟩

theorem rowBudget (t r : ℝ) (hr : 0 < r) (hr' : r ≤ 1/1000)
    (p a b : V) (hg : Good t p r a b) (α : ℝ) (ha : 0 ≤ α)
    (x y : V) (h : ∀ i, Pair α 1 (x i) (y i)) (i : Bool) :
    Pair α (3/4) (err p t r a b x i) (err p t r a b y i) := by
  have rem (j : Bool) :
      Pair α (3/4) (remn r (p j) (H t p j) (x j)) (remn r (p j) (H t p j) (y j)) := by
    have e : ‖H t p j / (r:ℂ)‖ ≤ 3/5 := by
      rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hr, div_le_iff₀ hr]
      linarith [hg.2.1 j]
    have l : ‖(2:ℂ)*(p j - 1)‖ ≤ 1/10 := by
      rw [norm_mul]; norm_num; linarith [hg.1 j]
    have z : ‖(r:ℂ)‖ ≤ 1/1000 := by rwa [Complex.norm_real, Real.norm_eq_abs, abs_of_pos hr]
    exact weaken ha (((Pair.const ha e).add ha ((Pair.const ha l).mul (h j))).add ha
      ((Pair.const ha z).mul ((h j).mul (h j)))) (by norm_num)
  rw [expand t r hr, expand t r hr]
  obtain ⟨s,d,f⟩ := hg.2.2 i
  have c := (Pair.const ha (le_refl ‖-a i‖)).mul (rem false)
  have e := (Pair.const ha (le_refl ‖-b i‖)).mul (rem true)
  exact weaken ha ((((c.add ha e).add ha ((Pair.const ha d).mul (h false))).add ha
    ((Pair.const ha f).mul (h true)))) (by rw [norm_neg,norm_neg]; linarith)

abbrev Time := Set.Icc (0:ℝ) 1
def Isolated (t : ℝ) (p : V) (r : ℝ) (z : V) :=
  Inside z p r ∧ H t z = 0 ∧ ∀ y, Inside y p r → H t y = 0 → y = z

set_option maxHeartbeats 800000 in
theorem solve (t : Time → ℝ) (p a b : Time → V) (r : ℝ) (hr : 0 < r)
    (hr' : r ≤ 1/1000) (ht : Continuous t) (hp : Continuous p) (ha : Continuous a)
    (hb : Continuous b) (good : ∀ s, Good (t s) (p s) r (a s) (b s)) :
    ∃ z : Time → V, Continuous z ∧ ∀ s, Isolated (t s) (p s) r (z s) := by
  let F := fun s => err (p s) (t s) r (a s) (b s)
  have bd : Budget F (3/4) := fun s => rowBudget _ _ hr hr' _ _ _ (good s)
  have hc : Continuous (fun u : Time × V => F u.1 u.2) := by
    apply continuous_pi
    intro i
    change Continuous (fun u : Time × V => u.2 i -
      (a u.1 i * H (t u.1) (lift (p u.1) r u.2) false +
       b u.1 i * H (t u.1) (lift (p u.1) r u.2) true) / (r:ℂ))
    simp only [H, lift, pair, if_false, if_true, Bool.false_eq_true]
    fun_prop
  obtain ⟨w, hw, sol⟩ := tube_root (by norm_num) (by norm_num) bd hc
    (fun s x => H (t s) (lift (p s) r x)) (fun s => op (a s) (b s) r) (fun _ _ => rfl)
  refine ⟨fun s => lift (p s) r (w s), ?_, fun s => ⟨?_, (sol s).2.1, ?_⟩⟩
  · unfold lift; fun_prop
  · intro i
    simp only [lift, add_sub_cancel_left, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hr]
    exact mul_le_of_le_one_right hr.le ((sol s).1 i |>.trans (by norm_num))
  · intro y hy eq
    let u : V := fun i => (y i - p s i) / (r : ℂ)
    have inside (i : Bool) : ‖u i‖ ≤ 1 := by
      simp only [u, norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hr]
      exact (div_le_iff₀ hr).mpr (by simpa using hy i)
    have e : lift (p s) r u = y := by
      funext i
      simp [lift, u, mul_div_cancel₀ _ (Complex.ofReal_ne_zero.mpr hr.ne')]
    have uniq := (sol s).2.2 u inside (by rw [e, eq])
    exact e.symm.trans (congrArg (lift (p s) r) uniq)
end Two
