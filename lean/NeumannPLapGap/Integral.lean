import NeumannPLapGap.Basic

/-!
Step 5 (Paired-Integral Positivity):
Once `X(s)^2 > X(P - s)^2` and `F'(s) < 0` on `(0, P/2)`, the paired integrand
`-(1/2)(X(s)^2 - X(P - s)^2) F'(s)` is strictly positive everywhere on `(0, P/2)`,
forcing `I > 0`.
-/
namespace NeumannPLapGap
open Lean.Grind

theorem paired_integrand_pos
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {X_L X_R Fp : R} (hsq : X_R * X_R < X_L * X_L) (hFp : Fp < 0) :
    0 < (-(1 : R) / (2 : R)) * ((X_L * X_L - X_R * X_R) * Fp) := by
  have hdiff_pos : 0 < X_L * X_L - X_R * X_R := by grind
  have hprod_pos : 0 < (X_L * X_L - X_R * X_R) * (-Fp) := mul_pos hdiff_pos (by grind)
  have htwo_pos : (0 : R) < (2 : R) := by grind
  have hhalf_pos : (0 : R) < (1 : R) / (2 : R) := div_pos (by grind) htwo_pos
  have hres : 0 < ((1 : R) / (2 : R)) * ((X_L * X_L - X_R * X_R) * (-Fp)) :=
    mul_pos hhalf_pos hprod_pos
  have heq : (-(1 : R) / (2 : R)) * ((X_L * X_L - X_R * X_R) * Fp) =
      ((1 : R) / (2 : R)) * ((X_L * X_L - X_R * X_R) * (-Fp)) := by
    have hneg : -(1 : R) / (2 : R) = -((1 : R) / (2 : R)) := by grind
    grind
  grind

def finSum {R : Type} [Add R] (f : Nat → R) : Nat → R
  | 0 => f 0
  | n + 1 => finSum f n + f (n + 1)

theorem paired_riemann_sum_pos
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    (f : Nat → R) (n : Nat)
    (hf : ∀ i : Nat, i ≤ n → 0 < f i) :
    0 < finSum f n := by
  induction n with
  | zero =>
    simpa [finSum] using hf 0 (by omega)
  | succ k ih =>
    have hih : 0 < finSum f k := ih (fun i hi => hf i (by omega))
    have hlast : 0 < f (k + 1) := hf (k + 1) (by omega)
    change 0 < finSum f k + f (k + 1)
    grind

theorem paired_integral_pos
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {I J : R} (hIJ : I = (-(1 : R) / (2 : R)) * J) (hJ : J < 0) :
    0 < I := by
  have htwo_pos : (0 : R) < (2 : R) := by grind
  have hhalf_pos : (0 : R) < (1 : R) / (2 : R) := div_pos (by grind) htwo_pos
  have hprod : 0 < ((1 : R) / (2 : R)) * (-J) := mul_pos hhalf_pos (by grind)
  have hneg : -(1 : R) / (2 : R) = -((1 : R) / (2 : R)) := by grind
  grind

end NeumannPLapGap
