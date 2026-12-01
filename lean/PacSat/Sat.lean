/-
What the SAT halves of both certificates share: splitting a literal, the
alignment of a rewritten AIG with the AIG it was derived from (`alignOk`, made
semantic by `align_denote`), and DIMACS literals.

`AmuletSat` builds AMulet2's composed CNF of the original and the rewritten
circuit on top of this.
-/
import PacSat.Spec
import Std.Tactic.BVDecide.Reflect

namespace PacSat

open Std.Sat

/-! ### Splitting a literal -/

/-- A literal is its variable, negated when the low bit is set. -/
theorem Aig.denote_split (c : Aig) (i : Nat → Bool) (l : Nat) :
    c.denote i l =
      (if l % 2 = 1 then !(c.denote i (2 * (l / 2))) else c.denote i (2 * (l / 2))) := by
  by_cases h : l % 2 = 1
  · rw [if_pos h, Aig.denote_odd c i h, show 2 * (l / 2) = l - 1 by omega]
  · rw [if_neg h, show 2 * (l / 2) = l by omega]

/-! ### The alignment

`alignment[k]` is the variable of the original AIG that AND node `k` of the
rewritten AIG reproduces, or `0` for "none" -- unambiguous, because an aligned
node is an AND node of the original and so has a variable above `ninputs`. -/

/-- The original-circuit variable that variable `v` of the rewritten circuit
    denotes.  The constant and the primary inputs denote themselves. -/
def alignVar (b : Aig) (al : Array Nat) (v : Nat) : Option Nat :=
  if v ≤ b.ninputs then some v
  else if al.getD (v - b.ninputs - 1) 0 = 0 then none
  else some (al.getD (v - b.ninputs - 1) 0)

/-- The same, on literals: the polarity rides along. -/
def alignLit (b : Aig) (al : Array Nat) (l : Nat) : Option Nat :=
  match alignVar b al (l / 2) with
  | none => none
  | some w => some (2 * w + l % 2)

/-- An aligned node really has the aligned definition of the node it claims to
    reproduce.  Checked rather than assumed -- the emitter's alignment is data,
    and this is what turns it into `align_denote`. -/
def alignOk (a b : Aig) (al : Array Nat) : Bool :=
  (a.ninputs == b.ninputs) && (al.size == b.ands.size) &&
  (List.range b.ands.size).all fun k =>
    match alignVar b al (b.ninputs + 1 + k) with
    | none => true
    | some w =>
      match alignLit b al (b.ands.getD k (0, 0)).1,
            alignLit b al (b.ands.getD k (0, 0)).2 with
      | some m0, some m1 =>
        (b.ninputs < w) && (w < a.M) &&
          (let p := a.ands.getD (w - a.ninputs - 1) (0, 0)
           (p == (m0, m1)) || (p == (m1, m0)))
      | _, _ => false

theorem getD_ne_zero_lt {al : Array Nat} {k : Nat} (h : al.getD k 0 ≠ 0) : k < al.size := by
  by_contra hc
  simp [Array.getD, hc] at h

theorem alignOk_ninputs {a b : Aig} {al : Array Nat} (h : alignOk a b al = true) :
    a.ninputs = b.ninputs := by
  simp only [alignOk, Bool.and_eq_true, beq_iff_eq] at h; exact h.1.1

theorem alignOk_size {a b : Aig} {al : Array Nat} (h : alignOk a b al = true) :
    al.size = b.ands.size := by
  simp only [alignOk, Bool.and_eq_true, beq_iff_eq] at h; exact h.1.2

/-- What `alignOk` says about one aligned AND node, unpacked. -/
theorem alignVar_spec {a b : Aig} {al : Array Nat} (hok : alignOk a b al = true)
    {v w : Nat} (hin : ¬ v ≤ b.ninputs) (hv : alignVar b al v = some w) :
    v - b.ninputs - 1 < b.ands.size ∧ b.ninputs < w ∧ w < a.M ∧
      ∃ m0 m1,
        alignLit b al (b.ands.getD (v - b.ninputs - 1) (0, 0)).1 = some m0 ∧
        alignLit b al (b.ands.getD (v - b.ninputs - 1) (0, 0)).2 = some m1 ∧
        (a.ands.getD (w - a.ninputs - 1) (0, 0) = (m0, m1) ∨
         a.ands.getD (w - a.ninputs - 1) (0, 0) = (m1, m0)) := by
  have hsz := alignOk_size hok
  have hne : al.getD (v - b.ninputs - 1) 0 ≠ 0 := by
    intro h
    rw [alignVar, if_neg hin, if_pos h] at hv
    exact absurd hv (by simp)
  have hks : v - b.ninputs - 1 < b.ands.size := hsz ▸ getD_ne_zero_lt hne
  simp only [alignOk, Bool.and_eq_true, beq_iff_eq, List.all_eq_true] at hok
  have hspec := hok.2 _ (List.mem_range.2 hks)
  rw [show b.ninputs + 1 + (v - b.ninputs - 1) = v by omega] at hspec
  simp only [hv] at hspec
  split at hspec
  · rename_i m0 m1 hm0 hm1
    simp only [Bool.and_eq_true, decide_eq_true_eq, Bool.or_eq_true, beq_iff_eq] at hspec
    exact ⟨hks, hspec.1.1, hspec.1.2, m0, m1, hm0, hm1, hspec.2⟩
  · exact absurd hspec (by simp)

/-- **An aligned node computes what it reproduces.**  The induction the whole
    composition rests on: the rewritten circuit agrees with the original
    wherever the alignment says it does. -/
theorem align_denote (a b : Aig) (al : Array Nat) (ha : a.wf = true) (hb : b.wf = true)
    (hok : alignOk a b al = true) (i : Nat → Bool) :
    ∀ v w, alignVar b al v = some w → b.denote i (2 * v) = a.denote i (2 * w) := by
  have hni := alignOk_ninputs hok
  intro v
  induction v using Nat.strong_induction_on with
  | _ v ih =>
    intro w hv
    by_cases hin : v ≤ b.ninputs
    · -- the constant and the primary inputs denote themselves
      rw [alignVar, if_pos hin] at hv
      cases hv
      rcases Nat.eq_zero_or_pos v with rfl | hpos
      · simp
      · rw [Aig.denote_input b i (by omega) (by omega) (by omega),
            Aig.denote_input a i (by omega) (by omega) (by omega)]
    · -- an AND node: unfold both definitions and match them fanin by fanin
      obtain ⟨hks, hwlo, hwhi, m0, m1, hm0, hm1, hp⟩ := alignVar_spec hok hin hv
      set k := v - b.ninputs - 1 with hk
      have hvk : v = b.ninputs + 1 + k := by omega
      have hbd : b.ands.getD k (0, 0) = b.ands[k] := by simp [Array.getD, hks]
      obtain ⟨hb0, hb1⟩ := Aig.wf_and b hb k hks
      have hbden : b.denote i (2 * v)
          = (b.denote i (b.ands.getD k (0, 0)).1 && b.denote i (b.ands.getD k (0, 0)).2) := by
        rw [hbd, hvk]; exact Aig.denote_and b i k hks hb0 hb1
      -- each fanin, through the induction hypothesis
      have fan : ∀ l m, l < 2 * v → alignLit b al l = some m → b.denote i l = a.denote i m := by
        intro l m hlt hlm
        simp only [alignLit] at hlm
        split at hlm
        · exact absurd hlm (by simp)
        rename_i w' hvw'
        cases hlm
        rw [Aig.denote_split b i l, Aig.denote_split a i (2 * w' + l % 2),
          ih (l / 2) (by omega) w' hvw',
          show (2 * w' + l % 2) % 2 = l % 2 by omega,
          show 2 * ((2 * w' + l % 2) / 2) = 2 * w' by omega]
      have e0 := fan _ _ (by rw [hbd]; omega) hm0
      have e1 := fan _ _ (by rw [hbd]; omega) hm1
      -- the original node
      have hkas : w - a.ninputs - 1 < a.ands.size := by rw [Aig.M] at hwhi; omega
      have had : a.ands.getD (w - a.ninputs - 1) (0, 0) = a.ands[w - a.ninputs - 1] := by
        simp [Array.getD, hkas]
      obtain ⟨ha0, ha1⟩ := Aig.wf_and a ha _ hkas
      have haden : a.denote i (2 * w)
          = (a.denote i (a.ands.getD (w - a.ninputs - 1) (0, 0)).1 &&
             a.denote i (a.ands.getD (w - a.ninputs - 1) (0, 0)).2) := by
        rw [had, show 2 * w = 2 * (a.ninputs + 1 + (w - a.ninputs - 1)) by omega]
        exact Aig.denote_and a i _ hkas ha0 ha1
      rw [hbden, haden, e0, e1]
      rcases hp with hp | hp <;> simp [hp, Bool.and_comm]

/-! ### DIMACS literals and AND nodes

DIMACS variable `v + 1` is variable `v` of the original AIG; the CNF encodings
built on these literals are in `AmuletSat`. -/

/-- A DIMACS literal as a `Std.Sat` one.  DIMACS numbers variables from 1 and
    `Std.Sat.CNF` from 0, the same shift `CNF.dimacs` makes the other way. -/
def dlit (x : Int) : Literal Nat := (x.natAbs - 1, decide (0 < x))

/-- Value of a DIMACS literal under a DIMACS assignment. -/
def evalDlit (a : Nat → Bool) (x : Int) : Bool := a (x.natAbs - 1) == decide (0 < x)

theorem evalDlit_neg (asn : Nat → Bool) {x : Int} (h : x ≠ 0) :
    evalDlit asn (-x) = !(evalDlit asn x) := by
  unfold evalDlit
  rw [Int.natAbs_neg]
  rcases lt_or_gt_of_ne h with hx | hx
  · rw [decide_eq_false (by omega : ¬ (0 : Int) < x),
        decide_eq_true (by omega : (0 : Int) < -x)]
    cases asn (x.natAbs - 1) <;> rfl
  · rw [decide_eq_true (by omega : (0 : Int) < x),
        decide_eq_false (by omega : ¬ (0 : Int) < -x)]
    cases asn (x.natAbs - 1) <;> rfl

/-- DIMACS literal of a literal of the original AIG. -/
def alit (l : Nat) : Int := if l % 2 = 0 then (l / 2 + 1 : Nat) else -((l / 2 + 1 : Nat) : Int)

/-- The fanins of AND node `k`, `(0,0)` outside the array.  A definition of its
    own rather than a `getD` in place: `simp` reduces a `getD` as soon as the
    index is known to be in range, and then the bounds proved below no longer
    match the clauses syntactically. -/
def andAt (c : Aig) (k : Nat) : Nat × Nat := c.ands.getD k (0, 0)

theorem andAt_eq (c : Aig) {k : Nat} (hk : k < c.ands.size) : andAt c k = c.ands[k] := by
  simp [andAt, Array.getD, hk]

end PacSat
