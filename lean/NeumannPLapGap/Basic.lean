/-!
Zero-Mathlib ordered-field prelude for the 1D Neumann p-Laplacian fundamental gap
formalization (`NeumannPLapGap`). Uses only built-in `Lean.Grind` ordered-field
typeclasses so every theorem signature matches `lean/Challenge.lean` verbatim.
-/
namespace NeumannPLapGap
open Lean.Grind

section
variable {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]

theorem mul_nonneg {a b : R} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a * b :=
  Lean.Grind.OrderedRing.mul_nonneg ha hb

theorem mul_pos {a b : R} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  have h0 : 0 ≤ a * b := mul_nonneg (by grind) (by grind)
  by_cases hz : a * b = 0
  · have : a = 0 ∨ b = 0 := by grind
    grind
  · grind

theorem inv_pos {a : R} (ha : 0 < a) : 0 < a⁻¹ := by
  have hne : a ≠ 0 := by grind
  have h1 : a * a⁻¹ = 1 := Field.mul_inv_cancel hne
  by_cases hi : a⁻¹ ≤ 0
  · have hneg : 0 ≤ -a⁻¹ := by grind
    have hm : 0 ≤ a * (-a⁻¹) := mul_nonneg (by grind) hneg
    have : a * (-a⁻¹) = -(a * a⁻¹) := by grind
    grind
  · grind

theorem div_pos {a b : R} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  have hinv : 0 < b⁻¹ := inv_pos hb
  have hmul : 0 < a * b⁻¹ := mul_pos ha hinv
  have hdef : a / b = a * b⁻¹ := by grind
  grind

theorem mul_le_mul_of_nonneg_left {a b c : R} (hc : 0 ≤ c) (hab : a ≤ b) : c * a ≤ c * b := by
  have hdiff : 0 ≤ c * (b - a) := mul_nonneg hc (by grind)
  grind

theorem mul_le_mul_of_nonneg_right {a b c : R} (hc : 0 ≤ c) (hab : a ≤ b) : a * c ≤ b * c := by
  have hdiff : 0 ≤ (b - a) * c := mul_nonneg (by grind) hc
  grind

theorem mul_lt_mul_of_pos_left {a b c : R} (hc : 0 < c) (hab : a < b) : c * a < c * b := by
  have hdiff : 0 < c * (b - a) := mul_pos hc (by grind)
  grind

theorem mul_lt_mul_of_pos_right {a b c : R} (hc : 0 < c) (hab : a < b) : a * c < b * c := by
  have hdiff : 0 < (b - a) * c := mul_pos (by grind) hc
  grind

theorem inv_lt_inv_of_pos {a b : R} (ha : 0 < a) (hab : a < b) : b⁻¹ < a⁻¹ := by
  have hb : 0 < b := by grind
  have hia : 0 < a⁻¹ := inv_pos ha
  have hib : 0 < b⁻¹ := inv_pos hb
  have hprod : 0 < a⁻¹ * b⁻¹ := mul_pos hia hib
  have hlt : a * (a⁻¹ * b⁻¹) < b * (a⁻¹ * b⁻¹) := mul_lt_mul_of_pos_right hprod hab
  have ha1 : a * a⁻¹ = 1 := Field.mul_inv_cancel (by grind)
  have hb1 : b * b⁻¹ = 1 := Field.mul_inv_cancel (by grind)
  grind

theorem div_lt_div_of_pos_left {a b c : R} (hc : 0 < c) (ha : 0 < a) (hab : a < b) :
    c / b < c / a := by
  have hinv : b⁻¹ < a⁻¹ := inv_lt_inv_of_pos ha hab
  have hm : c * b⁻¹ < c * a⁻¹ := mul_lt_mul_of_pos_left hc hinv
  have h1 : c / b = c * b⁻¹ := by grind
  have h2 : c / a = c * a⁻¹ := by grind
  grind

end
end NeumannPLapGap
