/-
The AIG as data, and its semantics.

Until now the emitter *unrolled* the circuit: one `def n<k> (i : Nat → Bool)`
per AIG node, 194 of them for a 4-bit design, and one encoding lemma per node
to match.  The correspondence between node `k` and its polynomial was an
emitter convention that Lean type-checked but never stated.

Here the AIG is a single piece of data and its semantics is one function.  The
AIGER ordering invariant (every `rhs` literal is smaller than its `lhs`) is what
makes that function well defined; rather than assume it, `denote` *guards* each
child recursion, so it is total for any `Aig` whatsoever and the invariant is
needed only to unfold it — as a decidable `wf` check on the data (see 2.6 of
FINDINGS.md: 929 AND nodes across three designs, zero violations).
-/
import PacSat.Basic
import PacSat.Reflect

namespace PacSat

/-- An AIG in AIGER's literal encoding.

Literal `2*v` denotes variable `v` and `2*v+1` its negation; literals `0` and
`1` are the constants.  Variables `1 … ninputs` are the primary inputs, and
variable `ninputs + 1 + k` is the AND node `ands[k]` — AIGER numbers AND nodes
consecutively after the inputs, and AMulet inherits that layout
(`gate.cpp:94-99`, `gate(lit) = gates[lit/2-1]`). -/
structure Aig where
  /-- AMulet's `NN`: the number of primary inputs, equal to the number of
      outputs. -/
  ninputs : Nat
  /-- `ands[k] = (rhs0, rhs1)`, the two input literals of variable
      `ninputs + 1 + k`. -/
  ands    : Array (Nat × Nat)
  /-- Output literals, in output order. -/
  outputs : Array Nat
  /-- Signal index of operand A's bit `k`, LSB first.

      AIGER does not say which inputs form which operand — AMulet works it out
      (`a0`/`ainc` in `aig.h`) because AOKI benchmarks interleave them. So this
      is genuinely extra information, and `layoutOk` checks it is a sane one. -/
  aBits   : Array Nat
  /-- Signal index of operand B's bit `k`, LSB first. -/
  bBits   : Array Nat
  deriving Repr, Inhabited

namespace Aig

/-- AMulet's `M`: one more than the largest variable index
    (`parser.cpp:81`, `M = maxvar + 1`). -/
def M (c : Aig) : Nat := c.ninputs + c.ands.size + 1

set_option linter.unusedVariables false in
/-- Value of an AIGER literal under an input assignment.

The recursion is on the literal and is well founded outright: the odd branch
steps to `l - 1`, and each child recursion is taken only when that child's
literal is genuinely smaller.  A malformed AIG therefore still *denotes* — its
forward references read as `false` — which is why `denote` needs no
well-formedness argument and `wf` is a separate, decidable check. -/
def denote (c : Aig) (i : Nat → Bool) (l : Nat) : Bool :=
  if h : l % 2 = 1 then
    !(denote c i (l - 1))
  else if l = 0 then
    false
  else if l ≤ 2 * c.ninputs then
    i l
  else
    match c.ands[l / 2 - c.ninputs - 1]? with
    | none => false
    | some rr =>
        (if h0 : rr.1 < l then denote c i rr.1 else false) &&
        (if h1 : rr.2 < l then denote c i rr.2 else false)
termination_by l
decreasing_by
  · omega
  · exact h0
  · exact h1

@[simp] theorem denote_zero (c : Aig) (i : Nat → Bool) : c.denote i 0 = false := by
  rw [denote]; simp

theorem denote_odd (c : Aig) (i : Nat → Bool) {l : Nat} (h : l % 2 = 1) :
    c.denote i l = !(c.denote i (l - 1)) := by
  rw [denote]; simp [h]

@[simp] theorem denote_one (c : Aig) (i : Nat → Bool) : c.denote i 1 = true := by
  rw [denote_odd c i (by norm_num)]; simp

theorem denote_input (c : Aig) (i : Nat → Bool) {l : Nat}
    (heven : l % 2 = 0) (hne : l ≠ 0) (hle : l ≤ 2 * c.ninputs) :
    c.denote i l = i l := by
  rw [denote]; simp [heven, hne, hle]

/-- The defining equation of an AND node, in terms of the literal. -/
theorem denote_and_lit (c : Aig) (i : Nat → Bool) {l : Nat} {rr : Nat × Nat}
    (heven : l % 2 = 0) (hne : l ≠ 0) (hgt : 2 * c.ninputs < l)
    (hlk : c.ands[l / 2 - c.ninputs - 1]? = some rr)
    (h0 : rr.1 < l) (h1 : rr.2 < l) :
    c.denote i l = (c.denote i rr.1 && c.denote i rr.2) := by
  rw [denote]
  simp [heven, hne, Nat.not_le.2 hgt, hlk, h0, h1]

/-- The defining equation of AND node `k`, available exactly when that node
    satisfies the AIGER ordering invariant. -/
theorem denote_and (c : Aig) (i : Nat → Bool) (k : Nat) (hk : k < c.ands.size)
    (h0 : (c.ands[k]).1 < 2 * (c.ninputs + 1 + k))
    (h1 : (c.ands[k]).2 < 2 * (c.ninputs + 1 + k)) :
    c.denote i (2 * (c.ninputs + 1 + k))
      = (c.denote i (c.ands[k]).1 && c.denote i (c.ands[k]).2) := by
  have hdiv : 2 * (c.ninputs + 1 + k) / 2 = c.ninputs + 1 + k :=
    Nat.mul_div_cancel_left _ (by norm_num)
  have hidx : 2 * (c.ninputs + 1 + k) / 2 - c.ninputs - 1 = k := by
    rw [hdiv]; omega
  exact denote_and_lit c i (by omega) (by omega) (by omega)
    (by rw [hidx]; exact Array.getElem?_eq_getElem hk) h0 h1

/-! ### Well-formedness

The AIGER ordering invariant, plus the requirement that output literals refer to
variables the AIG actually has.  Both are decidable, so a generated file
discharges them with `decide` on the emitted data rather than assuming them. -/

/-- Every AND node references only smaller literals, and every output literal
    names an existing variable.

    Both conjuncts go through `List.range … |>.all` rather than `Array.all`:
    `Array.all` does not reduce in the kernel, so a `decide` on it gets stuck
    (the same obstacle as R4).  This form reduces. -/
def wf (c : Aig) : Bool :=
  ((List.range c.ands.size).all fun k =>
      match c.ands[k]? with
      | none => false
      | some rr => decide (rr.1 < 2 * (c.ninputs + 1 + k)) &&
                   decide (rr.2 < 2 * (c.ninputs + 1 + k)))
  && ((List.range c.outputs.size).all fun j =>
      match c.outputs[j]? with
      | none => false
      | some l => decide (l < 2 * c.M))

theorem wf_and (c : Aig) (h : c.wf = true) (k : Nat) (hk : k < c.ands.size) :
    (c.ands[k]).1 < 2 * (c.ninputs + 1 + k) ∧
    (c.ands[k]).2 < 2 * (c.ninputs + 1 + k) := by
  rw [wf, Bool.and_eq_true] at h
  have := List.all_eq_true.1 h.1 k (List.mem_range.2 hk)
  rw [Array.getElem?_eq_getElem hk] at this
  simpa using this

theorem wf_out (c : Aig) (h : c.wf = true) (j : Nat) (hj : j < c.outputs.size) :
    c.outputs[j] < 2 * c.M := by
  rw [wf, Bool.and_eq_true] at h
  have := List.all_eq_true.1 h.2 j (List.mem_range.2 hj)
  rw [Array.getElem?_eq_getElem hj] at this
  simpa using this

/-! ### The valuation seen by the polynomial layer

`lean.cpp:lean_sig_idx` gives every signal one index: the AIGER literal `2*v`
for an input or AND node, and `2*M + j` for output `j`, whose AMulet `num` is
`≤ 0` and therefore unusable as an index.  The two ranges are disjoint because
`2*v ≤ 2*(M-1) < 2*M`. -/

/-- The circuit's signal valuation: index `2*v` reads variable `v`, index
    `2*M + j` reads output `j`. -/
def sig (c : Aig) (i : Nat → Bool) (x : Nat) : Bool :=
  if 2 * c.M ≤ x then c.denote i (c.outputs.getD (x - 2 * c.M) 0)
  else c.denote i x

theorem sig_of_lt (c : Aig) (i : Nat → Bool) {x : Nat} (h : x < 2 * c.M) :
    c.sig i x = c.denote i x := by
  simp [sig, Nat.not_le.2 h]

theorem sig_out (c : Aig) (i : Nat → Bool) (j : Nat) :
    c.sig i (2 * c.M + j) = c.denote i (c.outputs.getD j 0) := by
  simp [sig]

end Aig

/-! ### Reading the AIG from the emitter

The AIG arrives the same way the certificate does: as one string of decimal
integers,
`<ninputs> <nands> [<rhs0> <rhs1>]* <nouts> <literal>* <na> <aBit>* <nb> <bBit>*`.

An `#[...]` array literal would be the obvious alternative and is the wrong
one — 26,881 AND nodes at 48 bits is 26,881 elaborated pairs, which is exactly
the term-level cost the reflective backend exists to avoid. -/

def parsePairs : Nat → List Int → Array (Nat × Nat) → Array (Nat × Nat) × List Int
  | 0, ts, acc => (acc, ts)
  | n+1, a :: b :: ts, acc => parsePairs n ts (acc.push (a.toNat, b.toNat))
  | _+1, ts, acc => (acc, ts)

def parseNats : Nat → List Int → Array Nat → Array Nat × List Int
  | 0, ts, acc => (acc, ts)
  | n+1, a :: ts, acc => parseNats n ts (acc.push a.toNat)
  | _+1, ts, acc => (acc, ts)

private def emptyAig : Aig :=
  { ninputs := 0, ands := #[], outputs := #[], aBits := #[], bBits := #[] }

/-- Parse the emitter's numeric form of the AIG, with a given tokenizer (as
    `parseCertWith`: what is parsed is checked, so soundness does not depend on
    the tokenizer). -/
def parseAigWith (tok : String → List Int) (s : String) : Aig :=
  match tok s with
  | ni :: na :: ts =>
    let r := parsePairs na.toNat ts #[]
    match r.2 with
    | no :: ts1 =>
      let o := parseNats no.toNat ts1 #[]
      match o.2 with
      | nA :: ts2 =>
        let av := parseNats nA.toNat ts2 #[]
        match av.2 with
        | nB :: ts3 =>
          { ninputs := ni.toNat, ands := r.1, outputs := o.1,
            aBits := av.1, bBits := (parseNats nB.toNat ts3 #[]).1 }
        | [] => { emptyAig with ninputs := ni.toNat, ands := r.1, outputs := o.1, aBits := av.1 }
      | [] => { emptyAig with ninputs := ni.toNat, ands := r.1, outputs := o.1 }
    | [] => { emptyAig with ninputs := ni.toNat, ands := r.1 }
  | _ => emptyAig

/-- With the structural `tokenize`, so that `decide +kernel` can reduce it
    (`amulet_kernel`). -/
def parseAig (s : String) : Aig := parseAigWith tokenize s

/-! ### Operand layout

Not needed to *check* a certificate — a wrong layout makes the specification
polynomial fail to match and the proof stop compiling.  It is needed for the
final theorem to be about the right operands, which is a trust question of the
same kind as R6. -/

/-- The operands are two equal halves of the inputs, the outputs are as wide as
    the inputs, and together the operand bits are exactly the input literals,
    each used once. -/
def layoutOk (c : Aig) : Bool :=
  (c.aBits.size == c.bBits.size) &&
  (2 * c.aBits.size == c.ninputs) &&
  (c.outputs.size == c.ninputs) &&
  (((c.aBits.toList ++ c.bBits.toList).mergeSort (fun x y => x ≤ y)) ==
     (List.range c.ninputs).map (fun k => 2 * (k + 1)))

end PacSat
