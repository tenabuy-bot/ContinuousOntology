/-!
# P20 Formalization: Unique Selection of Complex Hilbert Space via GPT Local Tomography

Zero-dependency, zero-`sorry`, zero-custom-axiom Lean 4.36.0 machine proofs of the
P20 Local Tomography Master Theorem over division-algebra state spaces (Real `β = 1`,
Complex `β = 2`, Quaternion `β = 4`, and Classical `β = 0`).

For an `n`-level system over a real division algebra of real dimension `β`, the real
dimension of the unnormalized state space is `K_β(n) = n + (β/2) * n * (n - 1)`.
To remain strictly inside exact integer arithmetic `ℤ` with zero floating-point error,
we define `K2 β n := 2 * n + β * n * (n - 1) = 2 * K_β(n)`.
Then `4 * (K_β(nA * nB) - K_β(nA) * K_β(nB)) = 2 * K2 β (nA * nB) - K2 β nA * K2 β nB`.
-/

namespace ContinuousOntology.P20

/-- Twice the real state-space dimension `2 * K_β(n) = 2n + β n (n - 1)`. -/
def K2 (β n : Int) : Int :=
  2 * n + β * n * (n - 1)

/-- Four times the bipartite local-tomography defect `4 * (K_β(nA*nB) - K_β(nA)*K_β(nB))`. -/
def tomographyDefect4 (β nA nB : Int) : Int :=
  2 * K2 β (nA * nB) - K2 β nA * K2 β nB

/-- Exact algebraic factorization of the GPT bipartite local-tomography defect:
    `2 * K2 β (nA * nB) - K2 β nA * K2 β nB = β * (2 - β) * nA * nB * (nA - 1) * (nB - 1)`. -/
theorem p20_local_tomography_factorization (β nA nB : Int) :
    tomographyDefect4 β nA nB = β * (2 - β) * nA * nB * (nA - 1) * (nB - 1) := by
  unfold tomographyDefect4 K2
  have expand_lhs :
      2 * (2 * (nA * nB) + β * (nA * nB) * (nA * nB - 1)) -
        (2 * nA + β * nA * (nA - 1)) * (2 * nB + β * nB * (nB - 1)) =
      β * (2 - β) * nA * nB * (nA - 1) * (nB - 1) := by
    grind
  exact expand_lhs

/-- Helper: strict positivity of `nA * nB * (nA - 1) * (nB - 1)` for `nA ≥ 2, nB ≥ 2`. -/
private theorem pos_factor (nA nB : Int) (hA : 2 ≤ nA) (hB : 2 ≤ nB) :
    0 < nA * nB * (nA - 1) * (nB - 1) := by
  have h1 : (0 : Int) < nA := by omega
  have h2 : (0 : Int) < nB := by omega
  have h3 : (0 : Int) < nA - 1 := by omega
  have h4 : (0 : Int) < nB - 1 := by omega
  exact Int.mul_pos (Int.mul_pos (Int.mul_pos h1 h2) h3) h4

/-- Uniqueness Theorem: for any non-trivial bipartite systems (`nA ≥ 2, nB ≥ 2`),
    local tomography `K_β(nA * nB) = K_β(nA) * K_β(nB)` holds IF AND ONLY IF
    `β = 0` (classical discrete probability) or `β = 2` (Complex Quantum Mechanics `ℂ^N`). -/
theorem p20_local_tomography_iff_zero_or_two (β nA nB : Int) (hA : 2 ≤ nA) (hB : 2 ≤ nB) :
    tomographyDefect4 β nA nB = 0 ↔ β = 0 ∨ β = 2 := by
  rw [p20_local_tomography_factorization]
  have hpos : 0 < nA * nB * (nA - 1) * (nB - 1) := pos_factor nA nB hA hB
  have hne : nA * nB * (nA - 1) * (nB - 1) ≠ 0 := by omega
  have hrew : β * (2 - β) * nA * nB * (nA - 1) * (nB - 1) =
      (β * (2 - β)) * (nA * nB * (nA - 1) * (nB - 1)) := by grind
  rw [hrew]
  constructor
  · intro hzero
    rcases Int.mul_eq_zero.mp hzero with hβ | hf
    · rcases Int.mul_eq_zero.mp hβ with h0 | h2
      · exact Or.inl h0
      · exact Or.inr (by omega)
    · exact absurd hf hne
  · intro h
    rcases h with rfl | rfl <;> simp

/-- Real Quantum Mechanics (`β = 1`) strictly FAILS local tomography (`ΔK > 0`: hidden global parameters). -/
theorem p20_real_qm_fails_tomography (nA nB : Int) (hA : 2 ≤ nA) (hB : 2 ≤ nB) :
    0 < tomographyDefect4 1 nA nB := by
  rw [p20_local_tomography_factorization]
  have hpos := pos_factor nA nB hA hB
  have hrew : (1 : Int) * (2 - 1) * nA * nB * (nA - 1) * (nB - 1) =
      nA * nB * (nA - 1) * (nB - 1) := by grind
  omega

/-- Quaternionic Quantum Mechanics (`β = 4`) strictly FAILS local tomography (`ΔK < 0`: overconstrained). -/
theorem p20_quaternion_qm_fails_tomography (nA nB : Int) (hA : 2 ≤ nA) (hB : 2 ≤ nB) :
    tomographyDefect4 4 nA nB < 0 := by
  rw [p20_local_tomography_factorization]
  have hpos := pos_factor nA nB hA hB
  have hrew : (4 : Int) * (2 - 4) * nA * nB * (nA - 1) * (nB - 1) =
      (-8 : Int) * (nA * nB * (nA - 1) * (nB - 1)) := by grind
  omega

/-- Bloch-Ball 3D Spatial Lock: for the unique non-classical local-tomographic algebra `β = 2` (`ℂ`),
    the normalized single-qubit state space has dimension `K_2(2) - 1 = 3`, matching 3D spatial `SO(3)`. -/
theorem p20_complex_qubit_bloch_dim_three :
    K2 2 2 - 2 = 2 * 3 := by
  decide

end ContinuousOntology.P20
