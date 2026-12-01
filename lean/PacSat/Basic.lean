/-
Support library for AMulet's Lean certificate output (`-certify ... -lean`).

Circuit signals are Boolean.  Every polynomial variable in an LPAC certificate
is therefore `β s` for some Boolean signal `s`, and the single reduction
`β s ^ 2 = β s` is all the Boolean reasoning a replayed proof step needs:
AMulet's steps are sums of products of two multilinear polynomials, so no atom
can ever reach exponent 3.
-/
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.ReduceModChar

namespace PacSat

/-- Embedding of a Boolean circuit signal into the coefficient ring. -/
def β {S : Type} [CommRing S] (b : Bool) : S := if b then 1 else 0

@[simp] theorem beta_false {S} [CommRing S] : (β false : S) = 0 := by simp [β]
@[simp] theorem beta_true  {S} [CommRing S] : (β true  : S) = 1 := by simp [β]

@[simp] theorem beta_and {S} [CommRing S] (x y : Bool) :
    (β (x && y) : S) = β x * β y := by cases x <;> cases y <;> simp [β]

@[simp] theorem beta_not {S} [CommRing S] (x : Bool) :
    (β (!x) : S) = 1 - β x := by cases x <;> simp [β]

/-- Idempotence of Boolean signals -- the only Boolean fact a replayed step needs. -/
@[simp] theorem beta_sq {S} [CommRing S] (x : Bool) : (β x : S) ^ 2 = β x := by
  cases x <;> simp [β]

/-- The modulus generator of an AMulet certificate: `2^n = 0` in `ZMod (2^n)`. -/
theorem two_pow_eq_zero (n : Nat) : ((2 : ZMod (2 ^ n)) ^ n) = 0 := by
  have h : ((2 ^ n : Nat) : ZMod (2 ^ n)) = 0 := ZMod.natCast_self _
  rw [Nat.cast_pow] at h
  simpa using h

/-- Normaliser for a replayed LPAC step: ring-normalise, collapse Boolean
    squares, ring-normalise again. -/
macro "bool_ring" : tactic =>
  `(tactic| (ring_nf; all_goals (try simp only [beta_sq]); all_goals (try ring1)))

/-- Try the plain ring normaliser first: a step whose expansion happens not to
    square any signal needs no Boolean reduction, and pays one pass instead of
    three.  Measured as **no gain** (see FINDINGS.md 7) -- only 100 of 607 steps
    in an 8-bit proof need the Boolean pass, but normalisation is not where the
    time goes.  Kept so the negative result is not re-derived. -/
macro "bool_ring_fast" : tactic =>
  `(tactic| first
      | ring1
      | (ring_nf; all_goals (try simp only [beta_sq]); all_goals (try ring1)))

end PacSat
