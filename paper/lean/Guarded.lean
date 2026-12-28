import Check
namespace Two
def zero : Time := ⟨0,by simp⟩
def one : Time := ⟨1,by simp⟩
def endVal (q : Bool) : P → Gauss
  | [] => ⟨0,0⟩
  | a::v => if q then a.add (endVal q v) else a
def endpoint (f : Cert) (q : Bool) (i : Bool) := endVal q (if i then f.y else f.x)
def enclosed (f : Cert) (q : Bool) (g : Cert) :=
  ∀ i, ((endpoint g false i).add (endpoint f q i).neg).mag + g.r ≤ f.r
instance (f : Cert) (q : Bool) (g : Cert) : Decidable (enclosed f q g) := by
  unfold enclosed; infer_instance
noncomputable section
def edge (q : Bool) := if q then one else zero
theorem point_eval (p : P) (q : Bool) : P.val (edge q).val p = (endVal q p).val := by
  induction p with
  | nil => simp [P.val,endVal,Gauss.val]
  | cons a v ih =>
    rw [P.val, ih]
    cases q <;> simp [endVal,edge,zero,one]

theorem center_eval (f : Cert) (q i : Bool) :
    f.center (edge q) i = (endpoint f q i).val / d := by
  cases i <;> simp [Cert.center, pair,ev,point_eval,endpoint]

theorem contained {f g : Cert} {q : Bool} (h : enclosed f q g)
    {z : V} (hz : Inside z (g.center zero) (size g.r)) :
    Inside z (f.center (edge q)) (size f.r) := by
  intro i
  have he := h i
  let a := (endpoint g false i).add (endpoint f q i).neg
  have hh : (a.mag:ℝ) + g.r ≤ f.r := by exact_mod_cast he
  have ec : g.center zero i - f.center (edge q) i = a.val / d := by
    rw [show zero = edge false from rfl,center_eval,center_eval]
    simp [a, sub_eq_add_neg, add_div,neg_div]
  calc
    _ ≤ ‖z i - g.center zero i‖ + ‖g.center zero i - f.center (edge q) i‖ := by simpa only [dist_eq_norm] using dist_triangle (z i) (g.center zero i) (f.center (edge q) i)
    _ ≤ size g.r + ‖a.val / (d:ℂ)‖ := by rw [ec]; exact add_le_add (hz i) le_rfl
    _ ≤ _ := by
      rw [norm_div,Complex.norm_real,Real.norm_eq_abs,abs_of_pos dp]
      unfold size
      rw [← add_div]
      exact div_le_div_of_nonneg_right (by linarith [a.bound]) dp.le

def clip (v : ℝ) : Time :=
  ⟨max 0 (min 1 v), le_max_left _ _, max_le zero_le_one (min_le_left _ _)⟩
theorem contClip : Continuous clip := by unfold clip; fun_prop
theorem clipped (s : ℝ) (h : s ∈ Set.Icc (0:ℝ) 1) : (clip s).val = s :=
  by simp [clip, min_eq_right h.2, max_eq_right h.1]

def det (z : V) := 4 * z false * z true - Complex.I/4
theorem regular {p z : V} {t r : ℝ} {a b : V} (g : Good t p r a b)
    (hr : r ≤ 1/1000) (hz : Inside z p r) : det z ≠ 0 := by
  have hl (i : Bool) : (9:ℝ)/10 ≤ ‖z i‖ := by
    have tri := dist_triangle (z i) (p i) 1
    simp only [dist_eq_norm] at tri
    have e := tri.trans (add_le_add ((hz i).trans hr) (g.1 i))
    have bnd := norm_sub_norm_le (1:ℂ) (z i)
    rw [norm_one,norm_sub_rev] at bnd
    linarith
  intro h
  have e := congrArg norm (sub_eq_zero.mp h)
  rw [norm_mul,norm_mul,norm_div,Complex.norm_I] at e
  norm_num at e
  nlinarith [mul_le_mul (hl false) (hl true) (by norm_num) (norm_nonneg _)]

def Local (f : Cert) (j : ℤ) (z : Time → V) := Continuous z ∧ ∀ s,
  Isolated (tau j 1 s) (f.center s) (size f.r) (z s) ∧ det (z s) ≠ 0

theorem localPath (f : Cert) (j : ℤ) (h : f.checks j 1) :
    ∃ z : Time → V, Local f j z := by
  obtain ⟨z,hc,hs⟩ := f.segment j 1 h
  exact ⟨z,hc,fun s => ⟨hs s,regular (f.good _ _ h s) (f.hr h).2 (hs s).1⟩⟩

def Spec (f g m n : Cert) :=
  ∃ z : ℝ → V, ContinuousOn z (Set.Icc 0 1) ∧ z 0 = pair 1 1 ∧
    (∀ t ∈ Set.Icc (0:ℝ) 1, H t (z t) = 0 ∧ det (z t) ≠ 0) ∧
    (∀ t ∈ Set.Icc (0:ℝ) (1/2), Isolated t (f.center (clip (2*t))) (size f.r) (z t)) ∧
    (∀ t ∈ Set.Icc (1/2:ℝ) 1, Isolated t (g.center (clip (2*t-1))) (size g.r) (z t)) ∧
    Isolated (1/2) (m.center zero) (size m.r) (z (1/2)) ∧
    Isolated 1 (n.center zero) (size n.r) (z 1)

set_option maxHeartbeats 1000000 in
theorem combine (f g m n : Cert) (hf : f.checks 0 1) (hg : g.checks 1 1)
    (hm : m.checks 1 0) (hn : n.checks 2 0) (hl : enclosed f true m)
    (hr : enclosed g false m) (he : enclosed g true n)
    (hi : f.center zero = pair 1 1) : Spec f g m n := by
  obtain ⟨x,cx,sx⟩ := localPath f 0 hf
  obtain ⟨y,cy,sy⟩ := localPath g 1 hg
  obtain ⟨u,_,su⟩ := m.segment _ _ hm
  obtain ⟨v,_,sv⟩ := n.segment _ _ hn
  have mid : Isolated (1/2) (m.center zero) (size m.r) (u zero) := by
    simpa [tau] using su zero
  have last : Isolated 1 (n.center zero) (size n.r) (v zero) := by
    simpa [tau] using sv zero
  have x0 : x zero = pair 1 1 := by
    have h0 : Isolated 0 (pair 1 1) (size f.r) (x zero) := by
      have tmp := (sx zero).1
      rw [hi] at tmp
      simpa [tau,zero] using tmp
    exact (h0.2.2 _ (by intro i; simpa using (f.hr hf).1.le)
      (by funext i; cases i <;> norm_num [H,pair])).symm
  have x1 : x one = u zero := by
    apply Eq.symm
    apply (sx one).1.2.2 _ (contained hl mid.1)
    simpa [tau,one] using mid.2.1
  have y0 : y zero = u zero := by
    apply Eq.symm
    apply (sy zero).1.2.2 _ (contained hr mid.1)
    simpa [tau,zero] using mid.2.1
  have y1 : y one = v zero := by
    apply Eq.symm
    apply (sy one).1.2.2 _ (contained he last.1)
    convert last.2.1 using 2
    norm_num [tau,one]
  let L := fun t : ℝ => x (clip (2*t))
  let R := fun t : ℝ => y (clip (2*t-1))
  have c0 : clip 0 = zero := by ext; simp [clip, zero]
  have c1 : clip 1 = one := by ext; simp [clip, one]
  have eq : L (1/2) = R (1/2) := by
    unfold L R
    rw [show (2:ℝ)*(1/2) = 1 by norm_num, sub_self,c1,c0,x1,y0]
  let z := fun t : ℝ => if t ≤ 1/2 then L t else R t
  have ll : Set.EqOn z L (Set.Icc 0 (1/2)) := fun t ht => if_pos ht.2
  have rr : Set.EqOn z R (Set.Icc (1/2) 1) := by
    intro t ht
    by_cases h : t ≤ 1/2
    · rw [le_antisymm h ht.1]; exact (if_pos le_rfl).trans eq
    · exact if_neg h
  have a (t : ℝ) (h : t ∈ Set.Icc (0:ℝ) (1/2)) :
      Isolated t (f.center (clip (2*t))) (size f.r) (z t) ∧ det (z t) ≠ 0 := by
    rw [ll h]
    have e : tau 0 1 (clip (2*t)) = t := by
      unfold tau
      rw [clipped _ ⟨by linarith [h.1], by linarith [h.2]⟩]
      push_cast; ring
    have tmp := sx (clip (2*t))
    rw [e] at tmp
    exact tmp
  have b (t : ℝ) (h : t ∈ Set.Icc (1/2:ℝ) 1) :
      Isolated t (g.center (clip (2*t-1))) (size g.r) (z t) ∧ det (z t) ≠ 0 := by
    rw [rr h]
    have e : tau 1 1 (clip (2*t-1)) = t := by
      unfold tau
      rw [clipped _ ⟨by linarith [h.1], by linarith [h.2]⟩]
      push_cast; ring
    have tmp := sy (clip (2*t-1))
    rw [e] at tmp
    exact tmp
  refine ⟨z,?_,?_,?_,fun t h => (a t h).1,fun t h => (b t h).1,?_,?_⟩
  · have cl : Continuous L := cx.comp (contClip.comp (by fun_prop : Continuous (fun t : ℝ => 2*t)))
    have cr : Continuous R := cy.comp (contClip.comp (by fun_prop : Continuous (fun t : ℝ => 2*t-1)))
    apply ((cl.continuousOn.congr ll).union_of_isClosed (cr.continuousOn.congr rr)
      isClosed_Icc isClosed_Icc).mono
    intro t ht
    rcases le_total t (1/2) with h|h
    · exact Or.inl ⟨ht.1,h⟩
    · exact Or.inr ⟨h,ht.2⟩
  · simp [z,L,c0,x0]
  · intro t ht
    rcases le_total t (1/2) with h|h
    · exact ⟨(a t ⟨ht.1,h⟩).1.2.1,(a t ⟨ht.1,h⟩).2⟩
    · exact ⟨(b t ⟨h,ht.2⟩).1.2.1,(b t ⟨h,ht.2⟩).2⟩
  · rw [ll (show (1/2:ℝ) ∈ Set.Icc 0 (1/2) from ⟨by norm_num,le_rfl⟩)]
    unfold L
    rw [show (2:ℝ)*(1/2) = 1 by norm_num,c1,x1]
    exact mid
  · rw [rr (show (1:ℝ) ∈ Set.Icc (1/2) 1 from ⟨by norm_num,le_rfl⟩)]
    unfold R
    rw [show (2:ℝ)*1-1 = 1 by norm_num,c1,y1]
    exact last
-- A nonzero real numerator in the first residual rules out an exact node.
theorem approximate (f : Cert) (j : ℤ)
    (h : ((endVal false (ex j 0 f.x f.y)).x) ≠ 0) :
    H ((j:ℝ)/2) (f.center zero) ≠ 0 := by
  intro eq
  have e : P.val (zero.val : ℂ) (ex j 0 f.x f.y) =
      32*(d:ℂ)^2*H ((j:ℝ)/2) (f.center zero) false := by
    simp [ex,H,Cert.center,pair,sc,im,tt,P.val,Gauss.val,unit,dc,ev]
    generalize heq : (d:ℂ) = w
    have hw : w ≠ 0 := heq ▸ dn
    field_simp
    ring
  rw [eq,Pi.zero_apply,mul_zero,show zero = edge false from rfl,point_eval] at e
  have a := congrArg Complex.re e
  simp [Gauss.val] at a
  exact h a

#print axioms combine
end
end Two
