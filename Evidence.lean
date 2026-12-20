import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/- PC-13055. Exact identities for marginalization and overlapping spectral laws. -/
namespace Evidence

/-- Integrating the Gaussian on the positive half line uses this translation. -/
theorem square (a d g : ℝ) (hg : 0 < g) :
    a*d - g*a^2/2 = d^2/(2*g) - g*(a-d/g)^2/2 := by
  field_simp
  ring

/-- A component of a positive sum cannot exceed that sum. -/
theorem component {ι : Type} (I : Finset ι) (z : ι → ℝ) (j : ι)
    (hj : j ∈ I) (hz : ∀ i ∈ I, 0 ≤ z i) : z j ≤ ∑ i ∈ I, z i :=
  Finset.single_le_sum hz hj

/-- If one alternative prior component shares the same predictive law,
a size-independent pointwise upper bound on the Bayes factor follows. -/
theorem shared (z alt w : ℝ) (hw : 0 < w) (ha : 0 < alt) (h : w*z ≤ alt) :
    z / alt ≤ 1 / w := by
  apply (div_le_div_iff₀ ha hw).mpr
  linarith

/-- Exact contamination budget for a strict Bayes threshold. -/
theorem critical (z alt b e : ℝ) (hz : alt < z) (hb : 0 < b)
    (hm : 0 < (1-e)*alt + e*z) :
    b < z/((1-e)*alt+e*z) ↔ e < (z/b-alt)/(z-alt) := by
  rw [lt_div_iff₀ hm, lt_div_iff₀ (sub_pos.mpr hz), lt_sub_iff_add_lt, lt_div_iff₀ hb]
  constructor <;> intro h <;> linarith only [h]

/-- If the PT evidence averages two equally weighted mechanisms and
the collision contribution is dominated by an overlap component,
the fluid branch alone must carry the remaining evidence. -/
theorem necessary (fluid collision alt : ℝ)
    (h : collision ≤ 17*alt) (decision : 100*alt < (fluid+collision)/2) :
    183*alt < fluid := by
  linarith

#print axioms square
#print axioms component
#print axioms shared
#print axioms critical
#print axioms necessary
end Evidence
