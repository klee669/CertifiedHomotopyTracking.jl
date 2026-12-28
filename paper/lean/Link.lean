import Tube

namespace CHT

variable {E : Type} [TopologicalSpace E]

/-- Membership of a *root*, not merely a point of the geometric intersection,
    transfers a path across a join. A point certificate inside both slices
    is one way to supply the existential hypothesis. -/
theorem link {H : ℝ → E → Prop} {a b c : ℝ} (hab : a ≤ b) (hbc : b ≤ c)
    {f g : ℝ → E} (cf : ContinuousOn f (Set.Icc a b))
    (cg : ContinuousOn g (Set.Icc b c))
    (hf : ∀ t ∈ Set.Icc a b, H t (f t)) (hg : ∀ t ∈ Set.Icc b c, H t (g t))
    {L R : E → Prop} (ul : ∀ x, L x → H b x → x = f b)
    (ur : ∀ x, R x → H b x → x = g b)
    (shared : ∃ x, L x ∧ R x ∧ H b x) :
    ∃ p : ℝ → E, ContinuousOn p (Set.Icc a c) ∧ p a = f a ∧ p c = g c ∧
      ∀ t ∈ Set.Icc a c, H t (p t) := by
  obtain ⟨x, hx, hy, h⟩ := shared
  have same : f b = g b := (ul x hx h).symm.trans (ur x hy h)
  let p := fun t => if t ≤ b then f t else g t
  have pl : Set.EqOn p f (Set.Icc a b) := fun t ht => if_pos ht.2
  have pr : Set.EqOn p g (Set.Icc b c) := by
    intro t ht
    by_cases hl : t ≤ b
    · have e := le_antisymm hl ht.1
      subst t
      simp [p, same]
    · exact if_neg hl
  refine ⟨p, ?_, pl ⟨le_rfl,hab⟩, pr ⟨hbc,le_rfl⟩, ?_⟩
  · apply ((cf.congr pl).union_of_isClosed (cg.congr pr) isClosed_Icc isClosed_Icc).mono
    intro t ht
    rcases le_total t b with lt|gt
    · exact Or.inl ⟨ht.1,lt⟩
    · exact Or.inr ⟨gt,ht.2⟩
  · intro t ht
    rcases le_total t b with lt|gt
    · rw [pl (show t ∈ Set.Icc a b from ⟨ht.1,lt⟩)]
      exact hf t ⟨ht.1,lt⟩
    · rw [pr (show t ∈ Set.Icc b c from ⟨gt,ht.2⟩)]
      exact hg t ⟨gt,ht.2⟩

#print axioms link
end CHT
