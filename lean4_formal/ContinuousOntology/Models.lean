import ContinuousOntology.OrderedField
import ContinuousOntology.Axioms
import ContinuousOntology.P1_BDOperator
import ContinuousOntology.P2_CQJumpTradeoff
import ContinuousOntology.P4_DarkEnergyGSL
import ContinuousOntology.P5_Anomalies

/-!
# Constructive Non-Vacuousness Models (`Models.lean`)

Red-team anti-vacuousness verification:
  1. Constructs an explicit family of finite causal sets `finChain n` (`Elem := Fin n`)
     and an explicit irreversible `GrowthStep (finChain n) (finChain (n + 1))`,
     proving Axioms A1 & A2 are mathematically consistent and inhabited.
  2. Constructs an explicit exact rational field `ExactRat` (quotient of `Int × PosInt`)
     with a complete `LinearOrderedField ExactRat` instance (ZERO `sorry`, ZERO custom axioms!),
     proving our universal `LinearOrderedField` theorems (P1, P2, P4, P5) are non-vacuous
     and concretely instantiated.
-/

namespace ContinuousOntology.Models

-- =====================================================================
-- 1. Constructive Model of Axioms A1 & A2: Finite Causal Chain + Growth
-- =====================================================================

/-- Constructive causal past list of `x : Fin n` (all `y : Fin n` with `y.val < x.val`). -/
def finPast : (n : Nat) → (k : Nat) → (hk : k ≤ n) → List (Fin n)
  | _, 0, _ => []
  | n, k + 1, hk => ⟨k, by omega⟩ :: finPast n k (by omega)

theorem mem_finPast {n k : Nat} (hk : k ≤ n) (y : Fin n) :
    y ∈ finPast n k hk ↔ y.val < k := by
  induction k with
  | zero =>
    simp [finPast]
  | succ m ih =>
    simp only [finPast, List.mem_cons, ih (by omega)]
    constructor
    · intro h
      rcases h with rfl | hlt
      · simp
      · omega
    · intro hlt
      by_cases heq : y.val = m
      · left; exact Fin.ext heq
      · right; omega

/-- Concrete causal set of `n` linearly ordered spacetime events satisfying Axiom A1. -/
def finChain (n : Nat) : CausalSet where
  Elem := Fin n
  prec x y := x.val < y.val
  irrefl x := Nat.lt_irrefl x.val
  trans h1 h2 := Nat.lt_trans h1 h2
  past_finite x := ⟨finPast n x.val (Nat.le_of_lt x.isLt), fun y => (mem_finPast _ y).symm⟩

/-- Concrete irreversible growth step `finChain n → finChain (n + 1)` satisfying Axiom A2. -/
def finChainGrow (n : Nat) : GrowthStep (finChain n) (finChain (n + 1)) where
  embed x := ⟨x.val, Nat.lt_succ_of_lt x.isLt⟩
  injective h := Fin.ext (congrArg (fun z : Fin (n + 1) => z.val) h)
  order_iff _ _ := Iff.rfl
  past_closed x y hy :=
    ⟨⟨y.val, Nat.lt_trans hy x.isLt⟩, Fin.ext rfl⟩
  strict_growth := ⟨⟨n, Nat.lt_succ_self n⟩, fun x h => by
    have hv : x.val = n := congrArg Fin.val h
    exact Nat.ne_of_lt x.isLt hv⟩

-- =====================================================================
-- 2. Constructive Model of `LinearOrderedField`: Exact Rationals `ExactRat`
-- =====================================================================

structure PreRat where
  num : Int
  den : Int
  den_pos : 0 < den

def PreRat.equiv (a b : PreRat) : Prop := a.num * b.den = b.num * a.den

private theorem int_mul_cancel_right {a b c : Int} (hc : c ≠ 0) (h : a * c = b * c) : a = b := by
  have h0 : (a - b) * c = 0 := by rw [Int.sub_mul, h, Int.sub_self]
  rcases Int.mul_eq_zero.1 h0 with hab | hc0
  · omega
  · exact absurd hc0 hc

instance preRatSetoid : Setoid PreRat where
  r := PreRat.equiv
  iseqv := {
    refl := fun _ => rfl
    symm := fun h => h.symm
    trans := fun {a b c} hab hbc => by
      unfold PreRat.equiv at hab hbc ⊢
      have hb : b.den ≠ 0 := by have := b.den_pos; omega
      apply int_mul_cancel_right hb
      calc (a.num * c.den) * b.den
        _ = (a.num * b.den) * c.den := by rw [Int.mul_assoc, Int.mul_comm c.den b.den, ← Int.mul_assoc]
        _ = (b.num * a.den) * c.den := by rw [hab]
        _ = (b.num * c.den) * a.den := by rw [Int.mul_assoc, Int.mul_comm a.den c.den, ← Int.mul_assoc]
        _ = (c.num * b.den) * a.den := by rw [hbc]
        _ = (c.num * a.den) * b.den := by rw [Int.mul_assoc, Int.mul_comm b.den a.den, ← Int.mul_assoc]
  }

def ExactRat : Type := Quotient preRatSetoid

namespace ExactRat

def mk (n d : Int) (hd : 0 < d) : ExactRat := Quotient.mk preRatSetoid ⟨n, d, hd⟩

def zero : ExactRat := mk 0 1 (by omega)
def one  : ExactRat := mk 1 1 (by omega)

def neg : ExactRat → ExactRat :=
  Quotient.lift (fun a => mk (-a.num) a.den a.den_pos) (fun a b h => by
    apply Quotient.sound
    change (-a.num) * b.den = (-b.num) * a.den
    rw [Int.neg_mul, Int.neg_mul, h])

def add : ExactRat → ExactRat → ExactRat :=
  Quotient.lift₂
    (fun a b => mk (a.num * b.den + b.num * a.den) (a.den * b.den) (Int.mul_pos a.den_pos b.den_pos))
    (fun a₁ b₁ a₂ b₂ ha hb => by
      apply Quotient.sound
      change (a₁.num * b₁.den + b₁.num * a₁.den) * (a₂.den * b₂.den) =
             (a₂.num * b₂.den + b₂.num * a₂.den) * (a₁.den * b₁.den)
      have ha' : a₁.num * a₂.den = a₂.num * a₁.den := ha
      have hb' : b₁.num * b₂.den = b₂.num * b₁.den := hb
      have hL : (a₁.num * b₁.den) * (a₂.den * b₂.den) = (a₂.num * b₂.den) * (a₁.den * b₁.den) := by
        calc (a₁.num * b₁.den) * (a₂.den * b₂.den)
          _ = (a₁.num * a₂.den) * (b₁.den * b₂.den) := by
              rw [Int.mul_assoc, ← Int.mul_assoc b₁.den a₂.den b₂.den, Int.mul_comm b₁.den a₂.den,
                  Int.mul_assoc a₂.den b₁.den b₂.den, ← Int.mul_assoc]
          _ = (a₂.num * a₁.den) * (b₁.den * b₂.den) := by rw [ha']
          _ = (a₂.num * b₂.den) * (a₁.den * b₁.den) := by
              rw [Int.mul_assoc, Int.mul_comm b₁.den b₂.den, ← Int.mul_assoc a₁.den b₂.den b₁.den,
                  Int.mul_comm a₁.den b₂.den, Int.mul_assoc b₂.den a₁.den b₁.den, ← Int.mul_assoc]
      have hR : (b₁.num * a₁.den) * (a₂.den * b₂.den) = (b₂.num * a₂.den) * (a₁.den * b₁.den) := by
        calc (b₁.num * a₁.den) * (a₂.den * b₂.den)
          _ = (b₁.num * b₂.den) * (a₁.den * a₂.den) := by
              rw [Int.mul_assoc, Int.mul_comm a₂.den b₂.den, ← Int.mul_assoc a₁.den b₂.den a₂.den,
                  Int.mul_comm a₁.den b₂.den, Int.mul_assoc b₂.den a₁.den a₂.den, ← Int.mul_assoc]
          _ = (b₂.num * b₁.den) * (a₁.den * a₂.den) := by rw [hb']
          _ = (b₂.num * a₂.den) * (a₁.den * b₁.den) := by
              rw [Int.mul_assoc, Int.mul_comm a₁.den a₂.den, ← Int.mul_assoc b₁.den a₂.den a₁.den,
                  Int.mul_comm b₁.den a₂.den, Int.mul_assoc a₂.den b₁.den a₁.den, Int.mul_comm b₁.den a₁.den,
                  ← Int.mul_assoc]
      rw [Int.add_mul, Int.add_mul, hL, hR])

def mul : ExactRat → ExactRat → ExactRat :=
  Quotient.lift₂
    (fun a b => mk (a.num * b.num) (a.den * b.den) (Int.mul_pos a.den_pos b.den_pos))
    (fun a₁ b₁ a₂ b₂ ha hb => by
      apply Quotient.sound
      change (a₁.num * b₁.num) * (a₂.den * b₂.den) = (a₂.num * b₂.num) * (a₁.den * b₁.den)
      have ha' : a₁.num * a₂.den = a₂.num * a₁.den := ha
      have hb' : b₁.num * b₂.den = b₂.num * b₁.den := hb
      calc (a₁.num * b₁.num) * (a₂.den * b₂.den)
        _ = (a₁.num * a₂.den) * (b₁.num * b₂.den) := by
            rw [Int.mul_assoc, ← Int.mul_assoc b₁.num a₂.den b₂.den, Int.mul_comm b₁.num a₂.den,
                Int.mul_assoc a₂.den b₁.num b₂.den, ← Int.mul_assoc]
        _ = (a₂.num * a₁.den) * (b₂.num * b₁.den) := by rw [ha', hb']
        _ = (a₂.num * b₂.num) * (a₁.den * b₁.den) := by
            rw [Int.mul_assoc, ← Int.mul_assoc a₁.den b₂.num b₁.den, Int.mul_comm a₁.den b₂.num,
                Int.mul_assoc b₂.num a₁.den b₁.den, ← Int.mul_assoc])

def invAux (a : PreRat) : ExactRat :=
  if hpos : 0 < a.num then mk a.den a.num hpos
  else if hneg : a.num < 0 then mk (-a.den) (-a.num) (by omega)
  else zero

def inv : ExactRat → ExactRat :=
  Quotient.lift invAux (fun a b hab => by
    unfold invAux
    have hab' : a.num * b.den = b.num * a.den := hab
    have had : 0 < a.den := a.den_pos
    have hbd : 0 < b.den := b.den_pos
    split
    · next ha =>
      have hb : 0 < b.num := by
        have hp : 0 < b.num * a.den := hab' ▸ Int.mul_pos ha hbd
        rcases Int.lt_trichotomy 0 b.num with h | h | h
        · exact h
        · rw [← h, Int.zero_mul] at hp; omega
        · have hn : b.num * a.den < 0 := Int.mul_neg_of_neg_of_pos h had; omega
      split
      · next _ =>
        apply Quotient.sound
        change a.den * b.num = b.den * a.num
        rw [Int.mul_comm a.den b.num, Int.mul_comm b.den a.num, hab']
      · next hb_not => exact absurd hb hb_not
    · next ha =>
      split
      · next ha_neg =>
        have hb_not_pos : ¬ (0 < b.num) := by
          intro hb_pos
          have hp : 0 < a.num * b.den := hab'.symm ▸ Int.mul_pos hb_pos had
          have hn : a.num * b.den < 0 := Int.mul_neg_of_neg_of_pos ha_neg hbd
          omega
        have hb_neg : b.num < 0 := by
          have hn : b.num * a.den < 0 := hab' ▸ Int.mul_neg_of_neg_of_pos ha_neg hbd
          rcases Int.lt_trichotomy b.num 0 with h | h | h
          · exact h
          · rw [h, Int.zero_mul] at hn; omega
          · have hp : 0 < b.num * a.den := Int.mul_pos h had; omega
        split
        · next hb_pos => exact absurd hb_pos hb_not_pos
        · next _ =>
          apply Quotient.sound
          change (-a.den) * (-b.num) = (-b.den) * (-a.num)
          rw [Int.neg_mul_neg, Int.neg_mul_neg, Int.mul_comm a.den b.num, Int.mul_comm b.den a.num, hab']
      · next ha_not_neg =>
        have ha0 : a.num = 0 := by omega
        have hb0 : b.num = 0 := by
          rw [ha0, Int.zero_mul] at hab'
          rcases Int.mul_eq_zero.1 hab'.symm with h | h
          · exact h
          · omega
        split
        · next hb_pos => omega
        · next _ =>
          split
          · next hb_neg => omega
          · next _ => rfl)

def lt : ExactRat → ExactRat → Prop :=
  Quotient.lift₂ (fun a b => a.num * b.den < b.num * a.den) (fun a₁ b₁ a₂ b₂ ha hb => by
    apply propext
    have ha' : a₁.num * a₂.den = a₂.num * a₁.den := ha
    have hb' : b₁.num * b₂.den = b₂.num * b₁.den := hb
    have hd1 : 0 < a₁.den * b₁.den := Int.mul_pos a₁.den_pos b₁.den_pos
    have hd2 : 0 < a₂.den * b₂.den := Int.mul_pos a₂.den_pos b₂.den_pos
    have hL : (a₁.num * b₁.den) * (a₂.den * b₂.den) = (a₂.num * b₂.den) * (a₁.den * b₁.den) := by
      calc (a₁.num * b₁.den) * (a₂.den * b₂.den)
        _ = (a₁.num * a₂.den) * (b₁.den * b₂.den) := by
            rw [Int.mul_assoc, ← Int.mul_assoc b₁.den a₂.den b₂.den, Int.mul_comm b₁.den a₂.den,
                Int.mul_assoc a₂.den b₁.den b₂.den, ← Int.mul_assoc]
        _ = (a₂.num * a₁.den) * (b₁.den * b₂.den) := by rw [ha']
        _ = (a₂.num * b₂.den) * (a₁.den * b₁.den) := by
            rw [Int.mul_assoc, Int.mul_comm b₁.den b₂.den, ← Int.mul_assoc a₁.den b₂.den b₁.den,
                Int.mul_comm a₁.den b₂.den, Int.mul_assoc b₂.den a₁.den b₁.den, ← Int.mul_assoc]
    have hR : (b₁.num * a₁.den) * (a₂.den * b₂.den) = (b₂.num * a₂.den) * (a₁.den * b₁.den) := by
      calc (b₁.num * a₁.den) * (a₂.den * b₂.den)
        _ = (b₁.num * b₂.den) * (a₁.den * a₂.den) := by
            rw [Int.mul_assoc, Int.mul_comm a₂.den b₂.den, ← Int.mul_assoc a₁.den b₂.den a₂.den,
                Int.mul_comm a₁.den b₂.den, Int.mul_assoc b₂.den a₁.den a₂.den, ← Int.mul_assoc]
        _ = (b₂.num * b₁.den) * (a₁.den * a₂.den) := by rw [hb']
        _ = (b₂.num * a₂.den) * (a₁.den * b₁.den) := by
            rw [Int.mul_assoc, Int.mul_comm a₁.den a₂.den, ← Int.mul_assoc b₁.den a₂.den a₁.den,
                Int.mul_comm b₁.den a₂.den, Int.mul_assoc a₂.den b₁.den a₁.den, Int.mul_comm b₁.den a₁.den,
                ← Int.mul_assoc]
    constructor
    · intro h
      have h1 : (a₁.num * b₁.den) * (a₂.den * b₂.den) < (b₁.num * a₁.den) * (a₂.den * b₂.den) :=
        Int.mul_lt_mul_of_pos_right h hd2
      rw [hL, hR] at h1
      exact Int.lt_of_mul_lt_mul_right h1 (by omega)
    · intro h
      have h1 : (a₂.num * b₂.den) * (a₁.den * b₁.den) < (b₂.num * a₂.den) * (a₁.den * b₁.den) :=
        Int.mul_lt_mul_of_pos_right h hd1
      rw [← hL, ← hR] at h1
      exact Int.lt_of_mul_lt_mul_right h1 (by omega))

instance : LinearOrderedField ExactRat where
  add := add
  sub a b := add a (neg b)
  mul := mul
  div a b := mul a (inv b)
  neg := neg
  lt := lt
  le a b := lt a b ∨ a = b
  zero := zero
  one := one
  inv := inv
  zero_ne_one := fun h => by
    have h' : (0 : Int) * 1 = 1 * 1 := Quotient.exact h
    omega
  add_assoc := fun a b c => Quotient.inductionOn₃ a b c fun x y z => by
    apply Quotient.sound
    change ((x.num * y.den + y.num * x.den) * z.den + z.num * (x.den * y.den)) * (x.den * (y.den * z.den)) =
           (x.num * (y.den * z.den) + (y.num * z.den + z.num * y.den) * x.den) * ((x.den * y.den) * z.den)
    have hden : x.den * (y.den * z.den) = (x.den * y.den) * z.den := (Int.mul_assoc _ _ _).symm
    rw [hden]
    apply congrArg (· * ((x.den * y.den) * z.den))
    rw [Int.add_mul, Int.add_mul, Int.mul_assoc, Int.mul_assoc, Int.mul_assoc, Int.mul_assoc, Int.add_assoc]
    rw [Int.mul_comm x.den z.den, Int.mul_comm x.den y.den]
  add_comm := fun a b => Quotient.inductionOn₂ a b fun x y => by
    apply Quotient.sound
    change (x.num * y.den + y.num * x.den) * (y.den * x.den) =
           (y.num * x.den + x.num * y.den) * (x.den * y.den)
    rw [Int.add_comm (x.num * y.den), Int.mul_comm y.den x.den]
  zero_add := fun a => Quotient.inductionOn a fun x => by
    apply Quotient.sound
    change (0 * x.den + x.num * 1) * x.den = x.num * (1 * x.den)
    rw [Int.zero_mul, Int.zero_add, Int.mul_one, Int.one_mul]
  add_left_neg := fun a => Quotient.inductionOn a fun x => by
    apply Quotient.sound
    change ((-x.num) * x.den + x.num * x.den) * 1 = 0 * (x.den * x.den)
    rw [← Int.add_mul, Int.add_left_neg, Int.zero_mul, Int.zero_mul, Int.zero_mul]
  sub_eq_add_neg := fun _ _ => rfl
  mul_assoc := fun a b c => Quotient.inductionOn₃ a b c fun x y z => by
    apply Quotient.sound
    change (x.num * y.num * z.num) * (x.den * (y.den * z.den)) =
           (x.num * (y.num * z.num)) * (x.den * y.den * z.den)
    rw [Int.mul_assoc x.num y.num z.num, Int.mul_assoc x.den y.den z.den]
  mul_comm := fun a b => Quotient.inductionOn₂ a b fun x y => by
    apply Quotient.sound
    change (x.num * y.num) * (y.den * x.den) = (y.num * x.num) * (x.den * y.den)
    rw [Int.mul_comm x.num y.num, Int.mul_comm y.den x.den]
  one_mul := fun a => Quotient.inductionOn a fun x => by
    apply Quotient.sound
    change (1 * x.num) * x.den = x.num * (1 * x.den)
    rw [Int.one_mul, Int.one_mul]
  left_distrib := fun a b c => Quotient.inductionOn₃ a b c fun x y z => by
    apply Quotient.sound
    change (x.num * (y.num * z.den + z.num * y.den)) * ((x.den * y.den) * (x.den * z.den)) =
           ((x.num * y.num) * (x.den * z.den) + (x.num * z.num) * (x.den * y.den)) * (x.den * (y.den * z.den))
    rw [Int.mul_add, Int.add_mul, Int.add_mul]
    have h1 : (x.num * (y.num * z.den)) * ((x.den * y.den) * (x.den * z.den)) =
              ((x.num * y.num) * (x.den * z.den)) * (x.den * (y.den * z.den)) := by
      -- Rearrange both to x.num * y.num * z.den * x.den * x.den * y.den * z.den
      ac_rfl
    have h2 : (x.num * (z.num * y.den)) * ((x.den * y.den) * (x.den * z.den)) =
              ((x.num * z.num) * (x.den * y.den)) * (x.den * (y.den * z.den)) := by
      ac_rfl
    rw [h1, h2]
  mul_inv_cancel := fun a ha => Quotient.inductionOn a (fun x hx => by
    have hx_ne : x.num ≠ 0 := by
      intro h0
      apply hx
      apply Quotient.sound
      change x.num * 1 = 0 * x.den
      rw [h0, Int.zero_mul, Int.zero_mul]
    change mul (Quotient.mk preRatSetoid x) (invAux x) = one
    unfold invAux
    split
    · next hpos =>
      apply Quotient.sound
      change (x.num * x.den) * 1 = 1 * (x.den * x.num)
      rw [Int.mul_one, Int.one_mul, Int.mul_comm]
    · next hnotpos =>
      have hneg : x.num < 0 := by omega
      split
      · next _ =>
        apply Quotient.sound
        change (x.num * (-x.den)) * 1 = 1 * (x.den * (-x.num))
        rw [Int.mul_one, Int.one_mul, Int.mul_neg, Int.mul_neg, Int.mul_comm]
      · next hnotneg => exact absurd hneg hnotneg) ha
  div_eq_mul_inv := fun _ _ => rfl
  le_iff_lt_or_eq := fun _ _ => Iff.rfl
  lt_irrefl := fun a => Quotient.inductionOn a fun x => Int.lt_irrefl _
  lt_trans := fun {a b c} => Quotient.inductionOn₃ a b c fun x y z hxy hyz => by
    change x.num * y.den < y.num * x.den at hxy
    change y.num * z.den < z.num * y.den at hyz
    change x.num * z.den < z.num * x.den
    have h1 := Int.mul_lt_mul_of_pos_right hxy z.den_pos
    have h2 := Int.mul_lt_mul_of_pos_right hyz x.den_pos
    have hmid : (y.num * x.den) * z.den = (y.num * z.den) * x.den := by ac_rfl
    rw [hmid] at h1
    have h3 : (x.num * y.den) * z.den < (z.num * y.den) * x.den := Int.lt_trans h1 h2
    have hL : (x.num * y.den) * z.den = (x.num * z.den) * y.den := by ac_rfl
    have hR : (z.num * y.den) * x.den = (z.num * x.den) * y.den := by ac_rfl
    rw [hL, hR] at h3
    exact Int.lt_of_mul_lt_mul_right h3 (by have := y.den_pos; omega)
  lt_trichotomy := fun a b => Quotient.inductionOn₂ a b fun x y => by
    change (x.num * y.den < y.num * x.den) ∨
           (Quotient.mk preRatSetoid x = Quotient.mk preRatSetoid y) ∨
           (y.num * x.den < x.num * y.den)
    rcases Int.lt_trichotomy (x.num * y.den) (y.num * x.den) with h | h | h
    · exact Or.inl h
    · exact Or.inr (Or.inl (Quotient.sound h))
    · exact Or.inr (Or.inr h)
  add_lt_add_left := fun {a b} hab c => Quotient.inductionOn₃ a b c (fun x y z hxy => by
    change x.num * y.den < y.num * x.den at hxy
    change (z.num * x.den + x.num * z.den) * (z.den * y.den) <
           (z.num * y.den + y.num * z.den) * (z.den * x.den)
    rw [Int.add_mul, Int.add_mul]
    have hZ : (z.num * x.den) * (z.den * y.den) = (z.num * y.den) * (z.den * x.den) := by ac_rfl
    rw [hZ]
    apply Int.add_lt_add_left
    have hL : (x.num * z.den) * (z.den * y.den) = (x.num * y.den) * (z.den * z.den) := by ac_rfl
    have hR : (y.num * z.den) * (z.den * x.den) = (y.num * x.den) * (z.den * z.den) := by ac_rfl
    rw [hL, hR]
    exact Int.mul_lt_mul_of_pos_right hxy (Int.mul_pos z.den_pos z.den_pos)) hab
  mul_pos := fun {a b} => Quotient.inductionOn₂ a b fun x y hx hy => by
    change (0 : Int) * x.den < x.num * 1 at hx
    change (0 : Int) * y.den < y.num * 1 at hy
    change (0 : Int) * (x.den * y.den) < (x.num * y.num) * 1
    rw [Int.zero_mul, Int.mul_one] at hx hy ⊢
    exact Int.mul_pos hx hy

end ExactRat

/-- Concrete instantiation check: P4 GSL theorem holds on the concrete rational model `ExactRat`! -/
theorem p4_gsl_concrete_exactRat :
    ∀ x : ExactRat, 0 ≤ x → x ≤ 1 → 0 < P4.gslFactor (LinearOrderedField.inv 6) x :=
  P4.p4_gsl_gamma_one_sixth

end ContinuousOntology.Models
