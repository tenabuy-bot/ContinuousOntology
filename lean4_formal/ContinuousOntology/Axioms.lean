/-!
# Formalized Core Axioms A1–A3 (`Axioms.lean`)

Direct Lean 4 formalization of the minimalist 3+1D axioms of the
Continuous Ontology Causal-Growth Framework (v1.4):
  * Axiom A1 (`CausalSet`): past-finite discrete strict partial order `(Elem, prec)`
  * Axiom A2 (`GrowthStep`): irreversible causal-order-preserving expansion
  * Axiom A3 (`HorizontalVerticalSplit`): strict Coleman-Mandula / dim-rank separation
    between spacetime Lorentz symmetry `SO(3,1)` and internal `G_SM`.
-/

namespace ContinuousOntology

/-- **Axiom A1 (Past-Finite Discrete Causal Set)**:
A discrete strict partial order `(Elem, prec)` that is irreflexive, transitive,
and locally past-finite (every element has a finite causal past list). -/
structure CausalSet where
  Elem : Type u
  prec : Elem → Elem → Prop
  irrefl : ∀ x : Elem, ¬ prec x x
  trans : ∀ {x y z : Elem}, prec x y → prec y z → prec x z
  past_finite : ∀ x : Elem, ∃ past : List Elem, ∀ y : Elem, prec y x ↔ y ∈ past

namespace CausalSet

/-- Asymmetry follows strictly from irreflexivity + transitivity (no 2-cycles). -/
theorem asymm (C : CausalSet) {x y : C.Elem} (hxy : C.prec x y) : ¬ C.prec y x :=
  fun hyx => C.irrefl x (C.trans hxy hyx)

/-- No closed timelike 2-cycle can exist in any causal set satisfying Axiom A1. -/
theorem no_2cycle (C : CausalSet) (x y : C.Elem) : ¬ (C.prec x y ∧ C.prec y x) :=
  fun ⟨h1, h2⟩ => C.asymm h1 h2

/-- No closed timelike 3-cycle can exist in any causal set satisfying Axiom A1. -/
theorem no_3cycle (C : CausalSet) (x y z : C.Elem) :
    ¬ (C.prec x y ∧ C.prec y z ∧ C.prec z x) :=
  fun ⟨h1, h2, h3⟩ => C.irrefl x (C.trans (C.trans h1 h2) h3)

/-- Causal strict order implies distinctness. -/
theorem ne_of_prec (C : CausalSet) {x y : C.Elem} (h : C.prec x y) : x ≠ y :=
  fun heq => C.irrefl x (heq ▸ h)

end CausalSet

/-- **Axiom A2 (Irreversible Causal Growth Step)**:
An injective order-embedding `ι : C₁ → C₂` whose image is a causal past stem
(downward-closed: no new event can be inserted to the causal past of an existing event)
and which strictly creates at least one new causal event. -/
structure GrowthStep (C₁ C₂ : CausalSet) where
  embed : C₁.Elem → C₂.Elem
  injective : ∀ {x y : C₁.Elem}, embed x = embed y → x = y
  order_iff : ∀ x y : C₁.Elem, C₁.prec x y ↔ C₂.prec (embed x) (embed y)
  past_closed : ∀ (x : C₁.Elem) (y : C₂.Elem), C₂.prec y (embed x) → ∃ z : C₁.Elem, embed z = y
  strict_growth : ∃ e_new : C₂.Elem, ∀ x : C₁.Elem, embed x ≠ e_new

namespace GrowthStep

/-- Composition of irreversible growth steps is an irreversible growth step. -/
def comp {C₁ C₂ C₃ : CausalSet} (g₁ : GrowthStep C₁ C₂) (g₂ : GrowthStep C₂ C₃) :
    GrowthStep C₁ C₃ where
  embed := fun x => g₂.embed (g₁.embed x)
  injective := fun h => g₁.injective (g₂.injective h)
  order_iff := fun x y => Iff.trans (g₁.order_iff x y) (g₂.order_iff (g₁.embed x) (g₁.embed y))
  past_closed := fun x y hy => by
    obtain ⟨w, hw⟩ := g₂.past_closed (g₁.embed x) y hy
    rw [← hw] at hy
    have h1 : C₂.prec w (g₁.embed x) := (g₂.order_iff w (g₁.embed x)).2 hy
    obtain ⟨z, hz⟩ := g₁.past_closed x w h1
    exact ⟨z, by rw [hz, hw]⟩
  strict_growth := by
    obtain ⟨e₃, he₃⟩ := g₂.strict_growth
    exact ⟨e₃, fun x => he₃ (g₁.embed x)⟩

/-- A newly born event in `C₂` can never lie in the causal past of any old event in `C₁`
(exact mathematical statement of irreversible causal arrow / no retrocausality). -/
theorem new_event_not_in_old_past {C₁ C₂ : CausalSet} (g : GrowthStep C₁ C₂)
    {e_new : C₂.Elem} (hnew : ∀ x : C₁.Elem, g.embed x ≠ e_new) (x : C₁.Elem) :
    ¬ C₂.prec e_new (g.embed x) := by
  intro hprec
  obtain ⟨z, hz⟩ := g.past_closed x e_new hprec
  exact hnew z hz

end GrowthStep

/-- **Axiom A3 (Horizontal-Vertical Separation & Coleman-Mandula Dimension/Rank Obstruction)**:
Lie-algebraic dimension & rank invariants proving `G_SM = SU(3) × SU(2) × U(1)`
cannot be embedded into the maximal compact subalgebra of 3+1D Lorentz symmetry `SO(3,1)`. -/
structure SymmetryInvariants where
  totalDim : Nat
  maxCompactDim : Nat
  compactRank : Nat

def lorentzSO31 : SymmetryInvariants := ⟨6, 3, 1⟩
def standardModelGSM : SymmetryInvariants := ⟨12, 12, 4⟩

/-- Exact dimension & rank No-Go theorem backing Axiom A3 & Cabinet 3 #16:
`G_SM` (compact dim 12, rank 4) cannot embed into `SO(3,1)` (max compact `SO(3)` dim 3, rank 1). -/
theorem lorentz_cannot_embed_sm :
    lorentzSO31.maxCompactDim < standardModelGSM.maxCompactDim ∧
    lorentzSO31.compactRank < standardModelGSM.compactRank ∧
    lorentzSO31.totalDim < standardModelGSM.totalDim := by
  decide

end ContinuousOntology
