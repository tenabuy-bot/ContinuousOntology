import ContinuousOntology.OrderedField

/-!
# P4 Formal Theorems: Unimodular Horizon GSL & NEC Exact Threshold (`γ_max = 3 + 2√2`)

Machine-checked Lean 4 proofs over ANY `LinearOrderedField F` (including `ℝ`):
For the Open-Bubble Equipartition Law `d(ln ρ_DE)/d(ln a) = 3γ (Ω_m - Ω_DE)`,
the cosmic horizon entropy growth rate factor is:
  `g(γ, x) = 1 + w_tot(x) = x + γ (1 - x)(1 - 2x) = 2γ x² + (1 - 3γ) x + γ`.

We prove BOTH directions of the exact critical threshold `γ_max = 3 + 2√2`:
  1. **Sufficiency** (`p4_gsl_sufficient`): For ALL `γ > 0` with `γ ≤ 1/3` OR `γ² - 6γ + 1 < 0`
     (which is the exact algebraic characterization of `0 < γ < 3 + 2√2`!),
     `∀ x ∈ [0, 1], g(γ, x) > 0` (strict NEC `Ḣ < 0` & GSL `Ṡ_H > 0`, zero Big Rip!).
  2. **Sharp Necessity** (`p4_gsl_sharp_violation`): For ALL `γ > 1` with `γ² - 6γ + 1 > 0`
     (i.e. `γ > 3 + 2√2`), the vertex `x* = (3γ - 1)/(4γ)` lies strictly in `(0, 1)` and
     satisfies `g(γ, x*) < 0` (violating NEC and GSL!).
  3. **Zero-Parameter Corollaries**: Explicit machine proofs for `γ = 1/6` and `γ = 1/4`.
-/

namespace ContinuousOntology.P4

open LinearOrderedField

/-- Horizon entropy growth rate factor `1 + w_tot(x) = x + γ (1 - x)(1 - 2x)`. -/
def gslFactor {F : Type u} [LinearOrderedField F] (γ x : F) : F :=
  x + γ * ((1 - x) * (1 - 2 * x))

/-- Exact quadratic expansion identity:
`gslFactor γ x = 2γ x² + (1 - 3γ) x + γ`. -/
theorem gslFactor_quad {F : Type u} [LinearOrderedField F] (γ x : F) :
    gslFactor γ x = 2 * γ * (x * x) + (1 - 3 * γ) * x + γ := by
  unfold gslFactor
  -- Expand (1 - x)(1 - 2x) = 1 - 3x + 2x²
  have hexp : (1 - x) * (1 - 2 * x) = 1 - 3 * x + 2 * (x * x) := by
    rw [sub_mul, mul_sub, mul_sub, one_mul', one_mul', mul_one]
    have h2x2 : x * (2 * x) = 2 * (x * x) := by
      rw [← mul_assoc, mul_comm x 2, mul_assoc]
    have h3x : 2 * x + x = 3 * x := by
      rw [three_eq, right_distrib, one_mul']
    rw [h2x2, sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg]
    rw [neg_add, neg_neg, ← add_assoc (1 + -(2 * x)) (-x) (2 * (x * x))]
    rw [add_assoc 1 (-(2 * x)) (-x), ← neg_add (2 * x) x, h3x]
  rw [hexp, left_distrib, mul_sub, mul_one]
  -- Now LHS = x + ((γ - γ*(3*x)) + γ*(2*(x*x)))
  have h1 : γ * (3 * x) = (3 * γ) * x := by
    rw [← mul_assoc, mul_comm γ 3, mul_assoc]
  have h2 : γ * (2 * (x * x)) = 2 * γ * (x * x) := by
    rw [← mul_assoc, mul_comm γ 2]
  rw [h1, h2, sub_mul, one_mul']
  rw [sub_eq_add_neg, sub_eq_add_neg]
  -- LHS = x + ((γ + -(3γ * x)) + 2γ x²)
  -- RHS = (2γ x² + (x + -(3γ * x))) + γ
  rw [add_comm (γ + -(3 * γ * x)) (2 * γ * (x * x))]
  rw [← add_assoc x (2 * γ * (x * x)) (γ + -(3 * γ * x))]
  rw [add_comm x (2 * γ * (x * x))]
  rw [add_assoc (2 * γ * (x * x)) x (γ + -(3 * γ * x))]
  rw [add_comm γ (-(3 * γ * x))]
  rw [← add_assoc x (-(3 * γ * x)) γ]
  rw [← add_assoc (2 * γ * (x * x)) (x + -(3 * γ * x)) γ]

/-- Exact completing-the-square identity:
`8γ * gslFactor γ x = (4γ x + (1 - 3γ))² - (γ² - 6γ + 1)`. -/
theorem eight_gamma_mul_gslFactor {F : Type u} [LinearOrderedField F] (γ x : F) :
    8 * γ * gslFactor γ x =
      (4 * γ * x + (1 - 3 * γ)) * (4 * γ * x + (1 - 3 * γ)) - (γ * γ - 6 * γ + 1) := by
  rw [gslFactor_quad]
  have h8_2 : (8 : F) * 2 = 4 * 4 := Eq.trans (ofNatAux_mul 8 2).symm (ofNatAux_mul 4 4)
  have h8_1 : (8 : F) = 4 + 4 := ofNatAux_add 4 4
  have h33 : (3 : F) * 3 = 8 + 1 := Eq.trans (ofNatAux_mul 3 3).symm (ofNatAux_add 8 1)
  have h6eq : (3 : F) + 3 = 6 := (ofNatAux_add 3 3).symm
  -- Expand RHS = (A + B)² - (γ² - 6γ + 1) where A = 4γx, B = 1 - 3γ
  have hsqA : (4 * γ * x) * (4 * γ * x) = 8 * γ * (2 * γ * (x * x)) := by
    calc (4 * γ * x) * (4 * γ * x)
      _ = ((4 * 4) * (γ * γ)) * (x * x) := by
          rw [mul_assoc (4 * γ) x (4 * γ * x), ← mul_assoc x (4 * γ) x, mul_comm x (4 * γ)]
          rw [mul_assoc (4 * γ) x x, ← mul_assoc (4 * γ) (4 * γ) (x * x)]
          rw [mul_assoc 4 γ (4 * γ), ← mul_assoc γ 4 γ, mul_comm γ 4, mul_assoc 4 γ γ, ← mul_assoc 4 4 (γ * γ)]
      _ = ((8 * 2) * (γ * γ)) * (x * x) := by rw [h8_2]
      _ = 8 * γ * (2 * γ * (x * x)) := by
          rw [mul_assoc 8 2 (γ * γ), ← mul_assoc 2 γ γ, mul_comm 2 γ, mul_assoc γ 2 γ]
          rw [← mul_assoc 8 γ (2 * γ), mul_assoc (8 * γ) (2 * γ) (x * x)]
          rw [mul_comm γ 2]
  have hcross : (4 * γ * x) * (1 - 3 * γ) + (1 - 3 * γ) * (4 * γ * x) =
                8 * γ * ((1 - 3 * γ) * x) := by
    rw [mul_comm (1 - 3 * γ) (4 * γ * x)]
    rw [← right_distrib (4 * γ * x) (4 * γ * x) (1 - 3 * γ)]
    have h44 : 4 * γ * x + 4 * γ * x = 8 * γ * x := by
      rw [← right_distrib (4 * γ) (4 * γ) x, ← right_distrib 4 4 γ, ← h8_1]
    rw [h44, mul_assoc (8 * γ) x (1 - 3 * γ), mul_comm x (1 - 3 * γ)]
  have hconst : (1 - 3 * γ) * (1 - 3 * γ) - (γ * γ - 6 * γ + 1) = 8 * γ * γ := by
    rw [sub_mul, mul_sub, mul_sub, one_mul', one_mul', mul_one]
    have h3g2 : (3 * γ) * (3 * γ) = 8 * γ * γ + γ * γ := by
      rw [mul_assoc 3 γ (3 * γ), ← mul_assoc γ 3 γ, mul_comm γ 3, mul_assoc 3 γ γ]
      rw [← mul_assoc 3 3 (γ * γ), h33, right_distrib, one_mul', ← mul_assoc 8 γ γ]
    have h6g : 3 * γ + 3 * γ = 6 * γ := by rw [← right_distrib 3 3 γ, h6eq]
    rw [h3g2]
    rw [sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg]
    repeat rw [neg_add]
    repeat rw [neg_neg]
    rw [add_assoc 1 (-(3 * γ)) (-(3 * γ) + (8 * γ * γ + γ * γ))]
    rw [← add_assoc (-(3 * γ)) (-(3 * γ)) (8 * γ * γ + γ * γ)]
    rw [← neg_add (3 * γ) (3 * γ), h6g]
    rw [add_comm 1 (-(6 * γ) + (8 * γ * γ + γ * γ))]
    rw [add_assoc (-(6 * γ) + (8 * γ * γ + γ * γ)) 1 ((-(γ * γ) + 6 * γ) + -1)]
    rw [add_comm (-(γ * γ) + 6 * γ) (-1), ← add_assoc 1 (-1) (-(γ * γ) + 6 * γ)]
    rw [add_right_neg, zero_add']
    rw [add_comm (-(6 * γ)) (8 * γ * γ + γ * γ)]
    rw [add_assoc (8 * γ * γ + γ * γ) (-(6 * γ)) (-(γ * γ) + 6 * γ)]
    rw [add_comm (-(γ * γ)) (6 * γ), ← add_assoc (-(6 * γ)) (6 * γ) (-(γ * γ))]
    rw [add_left_neg', zero_add']
    rw [add_assoc (8 * γ * γ) (γ * γ) (-(γ * γ)), add_right_neg, add_zero]
  -- Combine all three pieces cleanly
  rw [left_distrib, left_distrib]
  rw [left_distrib (4 * γ * x + (1 - 3 * γ)) (4 * γ * x) (1 - 3 * γ)]
  rw [right_distrib (4 * γ * x) (1 - 3 * γ) (4 * γ * x)]
  rw [right_distrib (4 * γ * x) (1 - 3 * γ) (1 - 3 * γ)]
  rw [add_assoc ((4 * γ * x) * (4 * γ * x)) ((1 - 3 * γ) * (4 * γ * x))]
  rw [← add_assoc ((1 - 3 * γ) * (4 * γ * x)) ((4 * γ * x) * (1 - 3 * γ)) ((1 - 3 * γ) * (1 - 3 * γ))]
  rw [add_comm ((1 - 3 * γ) * (4 * γ * x)) ((4 * γ * x) * (1 - 3 * γ)), hcross, hsqA]
  rw [← add_assoc (8 * γ * (2 * γ * (x * x))) (8 * γ * ((1 - 3 * γ) * x)) ((1 - 3 * γ) * (1 - 3 * γ))]
  let P := 8 * γ * (2 * γ * (x * x)) + 8 * γ * ((1 - 3 * γ) * x)
  change P + 8 * γ * γ = (P + (1 - 3 * γ) * (1 - 3 * γ)) - (γ * γ - 6 * γ + 1)
  rw [sub_eq_add_neg, add_assoc P, ← sub_eq_add_neg, hconst]

/-- **P4 Theorem 1 (Sufficiency of `0 < γ < 3 + 2√2`)**:
For any `γ > 0` satisfying either `3γ ≤ 1` (i.e. `γ ≤ 1/3`) OR `γ² - 6γ + 1 < 0`
(i.e. `3 - 2√2 < γ < 3 + 2√2`), the horizon entropy growth rate factor `1 + w_tot(x)`
is STRICTLY POSITIVE on the entire cosmic history `x ∈ [0, 1]`. -/
theorem p4_gsl_sufficient {F : Type u} [LinearOrderedField F]
    {γ : F} (hγ : 0 < γ) (hbound : 3 * γ ≤ 1 ∨ γ * γ - 6 * γ + 1 < 0) :
    ∀ x : F, 0 ≤ x → x ≤ 1 → 0 < gslFactor γ x := by
  intro x hx0 _hx1
  rcases hbound with hsmall | hdisc
  · rw [gslFactor_quad]
    have h1 : 0 ≤ 2 * γ * (x * x) := mul_nonneg (le_of_lt (mul_pos' zero_lt_two hγ)) (sq_nonneg x)
    have h2 : 0 ≤ (1 - 3 * γ) * x := mul_nonneg (sub_nonneg.2 hsmall) hx0
    exact add_pos_of_nonneg_of_pos (add_nonneg h1 h2) hγ
  · have h8γ : 0 < 8 * γ := mul_pos' zero_lt_eight hγ
    have hpos8 : 0 < 8 * γ * gslFactor γ x := by
      rw [eight_gamma_mul_gslFactor, sub_eq_add_neg]
      exact add_pos_of_nonneg_of_pos (sq_nonneg _) (neg_pos.2 hdisc)
    have hdiv := div_pos hpos8 h8γ
    rw [div_eq_mul_inv, mul_comm (8 * γ * gslFactor γ x), ← mul_assoc,
        inv_mul_cancel (ne_of_gt h8γ), one_mul'] at hdiv
    exact hdiv

/-- **P4 Theorem 2 (Sharp Necessity Counterexample for `γ > 3 + 2√2`)**:
Whenever `γ > 1` and `γ² - 6γ + 1 > 0` (exact characterization of `γ > 3 + 2√2`),
the parabola vertex `x* = (3γ - 1)/(4γ)` lies strictly in `(0, 1)` and satisfies
`gslFactor γ x* < 0`, strictly violating NEC & GSL! -/
theorem p4_gsl_sharp_violation {F : Type u} [LinearOrderedField F]
    {γ : F} (hγ1 : 1 < γ) (hdisc : 0 < γ * γ - 6 * γ + 1) :
    ∃ x : F, 0 < x ∧ x < 1 ∧ gslFactor γ x < 0 := by
  have hγ : 0 < γ := lt_trans zero_lt_one hγ1
  have h4γ : 0 < 4 * γ := mul_pos' zero_lt_four hγ
  have h8γ : 0 < 8 * γ := mul_pos' zero_lt_eight hγ
  let x := (3 * γ - 1) / (4 * γ)
  refine ⟨x, ?_, ?_, ?_⟩
  · -- 0 < x since 1 < γ ⇒ 1 < 3γ
    have h13 : (1 : F) < 3 * γ := by
      have h13_1 : (1 : F) < 3 := by
        have h12 : (1 : F) < 2 := by
          have h := add_lt_add_left (zero_lt_one (F := F)) (1 : F)
          rw [add_zero] at h; exact h
        have h23 : (2 : F) < 3 := by
          have h := add_lt_add_left (zero_lt_one (F := F)) (2 : F)
          rw [add_zero] at h; exact h
        exact lt_trans h12 h23
      have := mul_lt_mul_of_pos_left hγ1 zero_lt_three
      rw [mul_one] at this
      exact lt_trans h13_1 this
    exact div_pos (sub_pos.2 h13) h4γ
  · -- x < 1 since 3γ - 1 < 4γ ⇔ 0 < γ + 1
    have hlt : 3 * γ - 1 < 4 * γ := by
      apply sub_pos.1
      have hsub : 4 * γ - (3 * γ - 1) = γ + 1 := by
        rw [four_eq, right_distrib, one_mul', sub_eq_add_neg, sub_eq_add_neg, neg_add, neg_neg]
        rw [add_comm (3 * γ) γ, add_assoc γ (3 * γ), ← add_assoc (3 * γ) (-(3 * γ)) 1,
            add_right_neg, zero_add']
      rw [hsub]
      exact add_pos hγ zero_lt_one
    have hmul := mul_lt_mul_of_pos_right hlt (inv_pos h4γ)
    rw [mul_inv_cancel' (ne_of_gt h4γ), ← div_eq_mul_inv] at hmul
    exact hmul
  · -- At x = (3γ - 1)/(4γ), 4γx + (1 - 3γ) = 0, so 8γ * gslFactor γ x = -(γ² - 6γ + 1) < 0!
    have hzero : 4 * γ * x + (1 - 3 * γ) = 0 := by
      show 4 * γ * ((3 * γ - 1) / (4 * γ)) + (1 - 3 * γ) = 0
      rw [mul_comm (4 * γ), div_mul_cancel (ne_of_gt h4γ)]
      rw [sub_eq_add_neg, sub_eq_add_neg, add_assoc (3 * γ) (-1) (1 + -(3 * γ))]
      rw [← add_assoc (-1) 1 (-(3 * γ)), add_left_neg', zero_add', add_right_neg]
    have hneg8 : 8 * γ * gslFactor γ x < 0 := by
      rw [eight_gamma_mul_gslFactor, hzero, zero_mul, sub_eq_add_neg, zero_add']
      exact neg_lt_zero.2 hdisc
    have hmul := mul_lt_mul_of_pos_left hneg8 (inv_pos h8γ)
    rw [mul_zero, ← mul_assoc, inv_mul_cancel (ne_of_gt h8γ), one_mul'] at hmul
    exact hmul

/-- **Corollary**: Zero-parameter locked `γ = 1/6` strictly satisfies GSL on all `x ∈ [0, 1]`. -/
theorem p4_gsl_gamma_one_sixth {F : Type u} [LinearOrderedField F] :
    ∀ x : F, 0 ≤ x → x ≤ 1 → 0 < gslFactor (inv 6) x := by
  have hγ : 0 < inv (6 : F) := inv_pos zero_lt_six
  have h3le1 : 3 * inv (6 : F) ≤ 1 := by
    have h36 : (3 : F) ≤ 6 := by
      apply le_of_lt
      have h := add_lt_add_left (zero_lt_three (F := F)) (3 : F)
      rw [add_zero] at h
      have h6 : (3 : F) + 3 = 6 := (ofNatAux_add 3 3).symm
      rw [h6] at h; exact h
    have := mul_le_mul_of_nonneg_right h36 (le_of_lt hγ)
    rw [mul_inv_cancel' (ne_of_gt zero_lt_six)] at this
    exact this
  exact p4_gsl_sufficient hγ (Or.inl h3le1)

/-- **Corollary**: Zero-parameter locked `γ = 1/4` strictly satisfies GSL on all `x ∈ [0, 1]`. -/
theorem p4_gsl_gamma_one_fourth {F : Type u} [LinearOrderedField F] :
    ∀ x : F, 0 ≤ x → x ≤ 1 → 0 < gslFactor (inv 4) x := by
  have hγ : 0 < inv (4 : F) := inv_pos zero_lt_four
  have h3le1 : 3 * inv (4 : F) ≤ 1 := by
    have h34 : (3 : F) ≤ 4 := by
      apply le_of_lt
      have h := add_lt_add_left zero_lt_one (3 : F)
      rw [add_zero, ← four_eq] at h; exact h
    have := mul_le_mul_of_nonneg_right h34 (le_of_lt hγ)
    rw [mul_inv_cancel' (ne_of_gt zero_lt_four)] at this
    exact this
  exact p4_gsl_sufficient hγ (Or.inl h3le1)

end ContinuousOntology.P4
