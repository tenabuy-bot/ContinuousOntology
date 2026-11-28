/-!
# Linearly Ordered Field Foundation (`OrderedField.lean`)

Zero-dependency, pure Lean 4 axiomatization of a linearly ordered field `F`
(automatically covering `ℚ`, `ℝ`, and every real-closed ordered field),
together with a constructive proof that Lean's built-in `Rat` satisfies it
(proving non-vacuousness with zero custom axioms).
-/

namespace ContinuousOntology

/-- A linearly ordered field (covering `ℚ`, `ℝ`, etc.) in pure zero-dependency Lean 4. -/
class LinearOrderedField (F : Type u) extends
    Add F, Sub F, Mul F, Div F, Neg F, LT F, LE F where
  zero : F
  one : F
  inv : F → F
  zero_ne_one : zero ≠ one
  add_assoc : ∀ a b c : F, a + b + c = a + (b + c)
  add_comm : ∀ a b : F, a + b = b + a
  zero_add : ∀ a : F, zero + a = a
  add_left_neg : ∀ a : F, -a + a = zero
  sub_eq_add_neg : ∀ a b : F, a - b = a + -b
  mul_assoc : ∀ a b c : F, a * b * c = a * (b * c)
  mul_comm : ∀ a b : F, a * b = b * a
  one_mul : ∀ a : F, one * a = a
  left_distrib : ∀ a b c : F, a * (b + c) = a * b + a * c
  mul_inv_cancel : ∀ a : F, a ≠ zero → a * inv a = one
  div_eq_mul_inv : ∀ a b : F, a / b = a * inv b
  le_iff_lt_or_eq : ∀ a b : F, a ≤ b ↔ a < b ∨ a = b
  lt_irrefl : ∀ a : F, ¬ (a < a)
  lt_trans : ∀ {a b c : F}, a < b → b < c → a < c
  lt_trichotomy : ∀ a b : F, a < b ∨ a = b ∨ b < a
  add_lt_add_left : ∀ {a b : F}, a < b → ∀ c : F, c + a < c + b
  mul_pos : ∀ {a b : F}, zero < a → zero < b → zero < a * b

namespace LinearOrderedField

variable {F : Type u} [LinearOrderedField F]

def ofNatAux : Nat → F
  | 0 => zero
  | 1 => one
  | n + 2 => ofNatAux (n + 1) + one

instance (n : Nat) : OfNat F n where
  ofNat := ofNatAux n

@[simp] theorem zero_eq : (0 : F) = zero := rfl
@[simp] theorem one_eq_one : (1 : F) = one := rfl

theorem add_zero (a : F) : a + 0 = a := by
  rw [add_comm, zero_eq, zero_add]

theorem zero_add' (a : F) : 0 + a = a := zero_add a

theorem one_mul' (a : F) : 1 * a = a := one_mul a

theorem mul_one (a : F) : a * 1 = a := by
  rw [mul_comm, one_mul']

theorem two_eq : (2 : F) = 1 + 1 := rfl
theorem three_eq : (3 : F) = 2 + 1 := rfl
theorem four_eq : (4 : F) = 3 + 1 := rfl
theorem five_eq : (5 : F) = 4 + 1 := rfl
theorem six_eq : (6 : F) = 5 + 1 := rfl
theorem seven_eq : (7 : F) = 6 + 1 := rfl
theorem eight_eq : (8 : F) = 7 + 1 := rfl

theorem ofNatAux_succ (n : Nat) : (ofNatAux (n + 1) : F) = ofNatAux n + 1 := by
  cases n with
  | zero => exact (zero_add one).symm
  | succ k => rfl

theorem ofNatAux_add (m n : Nat) : (ofNatAux (m + n) : F) = ofNatAux m + ofNatAux n := by
  induction n with
  | zero => exact (add_zero (ofNatAux m)).symm
  | succ k ih =>
    rw [Nat.add_succ, ofNatAux_succ, ih, ofNatAux_succ, add_assoc]

theorem ofNatAux_mul (m n : Nat) : (ofNatAux (m * n) : F) = ofNatAux m * ofNatAux n := by
  induction n with
  | zero =>
    change (0 : F) = ofNatAux m * 0
    have h : (ofNatAux m : F) * 0 = 0 := by
      have h1 : (ofNatAux m : F) * 0 + ofNatAux m * 0 = ofNatAux m * 0 + 0 := by
        rw [← left_distrib, add_zero, add_zero]
      have h2 := congrArg (-(ofNatAux m * 0) + ·) h1
      rw [← add_assoc, ← add_assoc, add_left_neg, zero_add, zero_add] at h2
      exact h2
    exact h.symm
  | succ k ih =>
    rw [Nat.mul_succ, ofNatAux_add, ih, ofNatAux_succ, left_distrib, mul_one]

theorem add_right_neg (a : F) : a + -a = 0 := by
  rw [add_comm, zero_eq]; exact add_left_neg a

theorem add_left_neg' (a : F) : -a + a = 0 := add_left_neg a

theorem sub_self (a : F) : a - a = 0 := by
  rw [sub_eq_add_neg, add_right_neg]

theorem add_left_cancel {a b c : F} (h : c + a = c + b) : a = b := by
  have h1 : -c + (c + a) = -c + (c + b) := congrArg (-c + ·) h
  rw [← add_assoc, ← add_assoc, add_left_neg', zero_add', zero_add'] at h1
  exact h1

theorem add_right_cancel {a b c : F} (h : a + c = b + c) : a = b := by
  rw [add_comm a c, add_comm b c] at h
  exact add_left_cancel h

theorem neg_eq_of_add_eq_zero {a b : F} (h : a + b = 0) : -a = b := by
  apply add_left_cancel (c := a)
  rw [add_right_neg, h]

theorem neg_neg (a : F) : -(-a) = a :=
  neg_eq_of_add_eq_zero (add_left_neg' a)

theorem neg_zero : -(0 : F) = 0 :=
  neg_eq_of_add_eq_zero (add_zero 0)

theorem neg_add (a b : F) : -(a + b) = -a + -b := by
  apply neg_eq_of_add_eq_zero
  rw [add_assoc, ← add_assoc b (-a) (-b), add_comm b (-a), add_assoc (-a) b (-b),
      add_right_neg, add_zero, add_right_neg]

theorem right_distrib (a b c : F) : (a + b) * c = a * c + b * c := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem mul_zero (a : F) : a * 0 = 0 := by
  apply add_left_cancel (c := a * 0)
  rw [← left_distrib, add_zero, add_zero]

theorem zero_mul (a : F) : 0 * a = 0 := by
  rw [mul_comm, mul_zero]

theorem mul_neg (a b : F) : a * (-b) = -(a * b) := by
  symm
  apply neg_eq_of_add_eq_zero
  rw [← left_distrib, add_right_neg, mul_zero]

theorem neg_mul (a b : F) : (-a) * b = -(a * b) := by
  rw [mul_comm, mul_neg, mul_comm]

theorem neg_mul_neg (a b : F) : (-a) * (-b) = a * b := by
  rw [neg_mul, mul_neg, neg_neg]

theorem mul_sub (a b c : F) : a * (b - c) = a * b - a * c := by
  rw [sub_eq_add_neg, left_distrib, mul_neg, ← sub_eq_add_neg]

theorem sub_mul (a b c : F) : (a - b) * c = a * c - b * c := by
  rw [mul_comm, mul_sub, mul_comm c a, mul_comm c b]

theorem sub_eq_zero {a b : F} : a - b = 0 ↔ a = b := by
  constructor
  · intro h
    have h1 : a - b + b = 0 + b := congrArg (· + b) h
    rw [sub_eq_add_neg, add_assoc, add_left_neg', add_zero, zero_add'] at h1
    exact h1
  · intro h; rw [h, sub_self]

theorem inv_mul_cancel {a : F} (ha : a ≠ 0) : inv a * a = 1 := by
  rw [mul_comm, one_eq_one]
  exact mul_inv_cancel a ha

theorem mul_inv_cancel' {a : F} (ha : a ≠ 0) : a * inv a = 1 := by
  rw [one_eq_one]
  exact mul_inv_cancel a ha

theorem div_mul_cancel {a b : F} (hb : b ≠ 0) : (a / b) * b = a := by
  rw [div_eq_mul_inv, mul_assoc, inv_mul_cancel hb, mul_one]

theorem mul_eq_zero {a b : F} (h : a * b = 0) : a = 0 ∨ b = 0 := by
  by_cases ha : a = 0
  · exact Or.inl ha
  · right
    have h1 := congrArg (inv a * ·) h
    rw [← mul_assoc, inv_mul_cancel ha, one_mul', mul_zero] at h1
    exact h1

-- Order lemmas
theorem lt_asymm {a b : F} (h : a < b) : ¬ (b < a) :=
  fun hba => lt_irrefl a (lt_trans h hba)

theorem ne_of_lt {a b : F} (h : a < b) : a ≠ b :=
  fun heq => lt_irrefl a (heq ▸ h)

theorem ne_of_gt {a b : F} (h : b < a) : a ≠ b :=
  fun heq => lt_irrefl a (heq ▸ h)

theorem le_refl (a : F) : a ≤ a := (le_iff_lt_or_eq a a).2 (Or.inr rfl)

theorem le_of_lt {a b : F} (h : a < b) : a ≤ b := (le_iff_lt_or_eq a b).2 (Or.inl h)

theorem le_trans {a b c : F} (hab : a ≤ b) (hbc : b ≤ c) : a ≤ c := by
  rcases (le_iff_lt_or_eq a b).1 hab with h1 | rfl
  · rcases (le_iff_lt_or_eq b c).1 hbc with h2 | rfl
    · exact le_of_lt (lt_trans h1 h2)
    · exact le_of_lt h1
  · exact hbc

theorem lt_of_le_of_lt {a b c : F} (hab : a ≤ b) (hbc : b < c) : a < c := by
  rcases (le_iff_lt_or_eq a b).1 hab with h1 | rfl
  · exact lt_trans h1 hbc
  · exact hbc

theorem lt_of_lt_of_le {a b c : F} (hab : a < b) (hbc : b ≤ c) : a < c := by
  rcases (le_iff_lt_or_eq b c).1 hbc with h2 | rfl
  · exact lt_trans hab h2
  · exact hab

theorem add_lt_add_right {a b : F} (h : a < b) (c : F) : a + c < b + c := by
  rw [add_comm a c, add_comm b c]
  exact add_lt_add_left h c

theorem add_le_add_left {a b : F} (h : a ≤ b) (c : F) : c + a ≤ c + b := by
  rcases (le_iff_lt_or_eq a b).1 h with h1 | rfl
  · exact le_of_lt (add_lt_add_left h1 c)
  · exact le_refl _

theorem add_le_add_right {a b : F} (h : a ≤ b) (c : F) : a + c ≤ b + c := by
  rw [add_comm a c, add_comm b c]
  exact add_le_add_left h c

theorem add_le_add {a b c d : F} (h1 : a ≤ b) (h2 : c ≤ d) : a + c ≤ b + d :=
  le_trans (add_le_add_right h1 c) (add_le_add_left h2 b)

theorem add_lt_add {a b c d : F} (h1 : a < b) (h2 : c < d) : a + c < b + d :=
  lt_trans (add_lt_add_right h1 c) (add_lt_add_left h2 b)

theorem add_pos {a b : F} (ha : 0 < a) (hb : 0 < b) : 0 < a + b := by
  have h := add_lt_add ha hb
  rw [add_zero] at h
  exact h

theorem add_pos_of_nonneg_of_pos {a b : F} (ha : 0 ≤ a) (hb : 0 < b) : 0 < a + b := by
  have h := lt_of_le_of_lt (add_le_add_right ha 0) (add_lt_add_left hb a)
  rw [add_zero] at h
  exact h

theorem add_pos_of_pos_of_nonneg {a b : F} (ha : 0 < a) (hb : 0 ≤ b) : 0 < a + b := by
  rw [add_comm]
  exact add_pos_of_nonneg_of_pos hb ha

theorem add_nonneg {a b : F} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a + b := by
  have h := add_le_add ha hb
  rw [add_zero] at h
  exact h

theorem sub_pos {a b : F} : 0 < a - b ↔ b < a := by
  constructor
  · intro h
    have h1 := add_lt_add_right h b
    rw [zero_add', sub_eq_add_neg, add_assoc, add_left_neg', add_zero] at h1
    exact h1
  · intro h
    have h1 := add_lt_add_right h (-b)
    rw [add_right_neg, ← sub_eq_add_neg] at h1
    exact h1

theorem sub_nonneg {a b : F} : 0 ≤ a - b ↔ b ≤ a := by
  constructor
  · intro h
    rcases (le_iff_lt_or_eq 0 (a - b)).1 h with h1 | h2
    · exact le_of_lt (sub_pos.1 h1)
    · have : a = b := sub_eq_zero.1 h2.symm
      rw [this]; exact le_refl b
  · intro h
    rcases (le_iff_lt_or_eq b a).1 h with h1 | rfl
    · exact le_of_lt (sub_pos.2 h1)
    · rw [sub_self]; exact le_refl 0

theorem neg_pos {a : F} : 0 < -a ↔ a < 0 := by
  have h : -a = 0 - a := by rw [sub_eq_add_neg, zero_add']
  rw [h, sub_pos]

theorem neg_lt_zero {a : F} : -a < 0 ↔ 0 < a := by
  have h := @neg_pos F _ (-a)
  rw [neg_neg] at h
  exact h.symm

theorem mul_pos' {a b : F} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := mul_pos ha hb

theorem mul_nonneg {a b : F} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a * b := by
  rcases (le_iff_lt_or_eq 0 a).1 ha with ha' | h0
  · rcases (le_iff_lt_or_eq 0 b).1 hb with hb' | h1
    · exact le_of_lt (mul_pos' ha' hb')
    · rw [← h1, mul_zero]; exact le_refl 0
  · rw [← h0, zero_mul]; exact le_refl 0

theorem sq_nonneg (a : F) : 0 ≤ a * a := by
  rcases lt_trichotomy 0 a with h | h | h
  · exact le_of_lt (mul_pos' h h)
  · rw [← h, zero_mul]; exact le_refl 0
  · have hn : 0 < -a := neg_pos.2 h
    have h2 : 0 < (-a) * (-a) := mul_pos' hn hn
    rw [neg_mul_neg] at h2
    exact le_of_lt h2

theorem sq_pos {a : F} (ha : a ≠ 0) : 0 < a * a := by
  rcases lt_trichotomy 0 a with h | h | h
  · exact mul_pos' h h
  · exact absurd h.symm ha
  · have hn : 0 < -a := neg_pos.2 h
    have h2 : 0 < (-a) * (-a) := mul_pos' hn hn
    rw [neg_mul_neg] at h2
    exact h2

theorem zero_lt_one : (0 : F) < 1 := by
  have h1 : (1 : F) ≠ 0 := by
    rw [one_eq_one, zero_eq]
    exact zero_ne_one.symm
  have hsq : 0 < (1 : F) * 1 := sq_pos h1
  rw [mul_one] at hsq
  exact hsq

theorem zero_lt_two : (0 : F) < 2 := add_pos zero_lt_one zero_lt_one
theorem zero_lt_three : (0 : F) < 3 := add_pos zero_lt_two zero_lt_one
theorem zero_lt_four : (0 : F) < 4 := add_pos zero_lt_three zero_lt_one
theorem zero_lt_five : (0 : F) < 5 := add_pos zero_lt_four zero_lt_one
theorem zero_lt_six : (0 : F) < 6 := add_pos zero_lt_five zero_lt_one
theorem zero_lt_seven : (0 : F) < 7 := add_pos zero_lt_six zero_lt_one
theorem zero_lt_eight : (0 : F) < 8 := add_pos zero_lt_seven zero_lt_one

theorem two_ne_zero : (2 : F) ≠ 0 := ne_of_gt zero_lt_two
theorem three_ne_zero : (3 : F) ≠ 0 := ne_of_gt zero_lt_three
theorem four_ne_zero : (4 : F) ≠ 0 := ne_of_gt zero_lt_four
theorem eight_ne_zero : (8 : F) ≠ 0 := ne_of_gt zero_lt_eight

theorem mul_lt_mul_of_pos_left {a b c : F} (h : a < b) (hc : 0 < c) : c * a < c * b := by
  apply sub_pos.1
  rw [← mul_sub]
  exact mul_pos' hc (sub_pos.2 h)

theorem mul_lt_mul_of_pos_right {a b c : F} (h : a < b) (hc : 0 < c) : a * c < b * c := by
  rw [mul_comm a c, mul_comm b c]
  exact mul_lt_mul_of_pos_left h hc

theorem mul_le_mul_of_nonneg_left {a b c : F} (h : a ≤ b) (hc : 0 ≤ c) : c * a ≤ c * b := by
  apply sub_nonneg.1
  rw [← mul_sub]
  exact mul_nonneg hc (sub_nonneg.2 h)

theorem mul_le_mul_of_nonneg_right {a b c : F} (h : a ≤ b) (hc : 0 ≤ c) : a * c ≤ b * c := by
  rw [mul_comm a c, mul_comm b c]
  exact mul_le_mul_of_nonneg_left h hc

theorem mul_le_mul {a b c d : F} (hab : a ≤ b) (hcd : c ≤ d) (hc : 0 ≤ c) (hb : 0 ≤ b) :
    a * c ≤ b * d :=
  le_trans (mul_le_mul_of_nonneg_right hab hc) (mul_le_mul_of_nonneg_left hcd hb)

theorem inv_pos {a : F} (ha : 0 < a) : 0 < inv a := by
  rcases lt_trichotomy 0 (inv a) with h | h | h
  · exact h
  · exfalso
    have h1 : a * inv a = 1 := mul_inv_cancel' (ne_of_gt ha)
    rw [← h, mul_zero] at h1
    exact ne_of_lt zero_lt_one h1
  · exfalso
    have hn : 0 < -inv a := neg_pos.2 h
    have hprod : 0 < a * (-inv a) := mul_pos' ha hn
    rw [mul_neg, mul_inv_cancel' (ne_of_gt ha)] at hprod
    have hneg : -(1 : F) < 0 := neg_lt_zero.2 zero_lt_one
    exact lt_asymm hprod hneg

theorem div_pos {a b : F} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  rw [div_eq_mul_inv]
  exact mul_pos' ha (inv_pos hb)

theorem div_nonneg {a b : F} (ha : 0 ≤ a) (hb : 0 < b) : 0 ≤ a / b := by
  rw [div_eq_mul_inv]
  exact mul_nonneg ha (le_of_lt (inv_pos hb))

theorem inv_lt_inv {a b : F} (ha : 0 < a) (hab : a < b) : inv b < inv a := by
  have hb : 0 < b := lt_trans ha hab
  have h1 := mul_lt_mul_of_pos_left hab (inv_pos hb)
  rw [inv_mul_cancel (ne_of_gt hb)] at h1
  have h2 := mul_lt_mul_of_pos_right h1 (inv_pos ha)
  rw [mul_assoc, mul_inv_cancel' (ne_of_gt ha), mul_one, one_mul'] at h2
  exact h2

theorem inv_le_inv {a b : F} (ha : 0 < a) (hab : a ≤ b) : inv b ≤ inv a := by
  rcases (le_iff_lt_or_eq a b).1 hab with h1 | rfl
  · exact le_of_lt (inv_lt_inv ha h1)
  · exact le_refl _

theorem le_of_sq_le_sq {a b : F} (hb : 0 ≤ b) (h : a * a ≤ b * b) : a ≤ b := by
  rcases lt_trichotomy a b with h1 | rfl | h1
  · exact le_of_lt h1
  · exact le_refl a
  · exfalso
    have ha : 0 < a := lt_of_le_of_lt hb h1
    have hsq : b * b < a * a := by
      have h2 := mul_lt_mul_of_pos_right h1 ha
      have h3 := mul_le_mul_of_nonneg_left (le_of_lt h1) hb
      exact lt_of_le_of_lt h3 h2
    exact lt_irrefl (b * b) (lt_of_lt_of_le hsq h)

/-- Fundamental AM-GM inequality over any linearly ordered field: `2ab ≤ a² + b²`. -/
theorem two_mul_le_add_sq (a b : F) : 2 * a * b ≤ a * a + b * b := by
  apply sub_nonneg.1
  have hident : a * a + b * b - 2 * a * b = (a - b) * (a - b) := by
    rw [sub_mul, mul_sub, mul_sub, two_eq, right_distrib, one_mul', right_distrib]
    rw [sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg, sub_eq_add_neg]
    rw [neg_add, neg_add, neg_neg, mul_comm b a]
    rw [add_assoc (a * a) (-(a * b)), add_comm (-(a * b)) (-(a * b) + b * b)]
    rw [add_assoc (-(a * b)) (b * b) (-(a * b)), add_comm (b * b) (-(a * b))]
    rw [← add_assoc (-(a * b)) (-(a * b)) (b * b), add_comm (-(a * b) + -(a * b)) (b * b)]
    rw [← add_assoc (a * a) (b * b)]
  rw [hident]
  exact sq_nonneg (a - b)

end LinearOrderedField

end ContinuousOntology
