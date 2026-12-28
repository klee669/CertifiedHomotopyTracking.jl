import Reconstruct

namespace Two

-- H(t,x,y) = (x^2 - 1 + i(y-1)/2 - t/16, y^2 - 1 + (x-1)/2 - it/16).
-- Time = [0,1] in R, V = Bool -> C. Both sections apply at t = 1/2.
def inTube (t : Time) (u : V) : Prop :=
  (t.val ≤ 1/2 → Inside u (left.center (clip (2*t.val))) (size left.r)) ∧
  (1/2 ≤ t.val → Inside u (right.center (clip (2*t.val-1))) (size right.r))

set_option maxRecDepth 8192
set_option maxHeartbeats 8000000
set_option exponentiation.threshold 300

-- Check the initial node and the inclusion of its box in the first tube.
theorem start_checked : (Rebuild.point Rebuild.node0).checks 0 0 ∧
    enclosed left false (Rebuild.point Rebuild.node0) := by decide +kernel

-- Check both tubes, the other two node boxes and the remaining inclusions.
theorem checked : Spec left right mid last := by
  apply combine <;> try decide +kernel
  have h (i : Bool) : endpoint left false i = ⟨D,0⟩ := by cases i <;> rfl
  funext i
  rw [show zero = edge false from rfl, center_eval, h]
  simp [Gauss.val, dc, dp.ne', pair]

theorem unique_path :
    ∃! z : Time → V, Continuous z ∧ z zero = pair 1 1 ∧
      ∀ t, H t.val (z t) = 0 ∧ inTube t (z t) := by
  obtain ⟨z, hc, h0, root, L, R, _, _⟩ := checked
  refine ⟨fun t => z t.val, ⟨continuousOn_iff_continuous_restrict.mp hc, h0, ?_⟩, ?_⟩
  · intro t
    exact ⟨(root _ t.property).1, fun h => (L _ ⟨t.property.1,h⟩).1,
      fun h => (R _ ⟨h,t.property.2⟩).1⟩
  · rintro y ⟨_, _, hy⟩
    funext t
    obtain ⟨eqn, hl, hr⟩ := hy t
    rcases le_total t.val (1/2) with h | h
    · exact (L _ ⟨t.property.1,h⟩).2.2 _ (hl h) eqn
    · exact (R _ ⟨h,t.property.2⟩).2.2 _ (hr h) eqn

#check unique_path
#print axioms start_checked
#print axioms unique_path
end Two
