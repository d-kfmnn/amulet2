/-
The SAT half of the certificate, and the seam between the two halves.

AMulet verifies a multiplier whose final stage adder is not a ripple-carry
adder by *substituting* one: it identifies the adder, replaces it, and verifies
the rewritten circuit.  The algebraic certificate therefore describes a circuit
that is not the one that was read, and two things stand between it and a
statement about the input:

  1. a SAT call, which said the rewrite was sound;
  2. the claim that "sound" means the whole circuit is unchanged.

Both are settled here, by one refutation.  CaDiCaL emits an LRAT proof that the
original and the rewritten AIG cannot differ on any output, and this file
checks it -- the checking being `bv_decide`'s, reused as it stands:

```lean
Std.Tactic.BVDecide.Reflect.verifyCert   : CNF Nat → String → Bool
Std.Tactic.BVDecide.Reflect.verifyCert_correct
  : ∀ cnf cert, verifyCert cnf cert = true → cnf.Unsat
```

Nothing in that path is bv_decide-specific -- it is stated over a plain
`Std.Sat.CNF Nat`.  What this file adds is the bridge from an unsatisfiable CNF
back to the two AIGs it came from.  `bv_decide` gets that from `AIG.toCNF` and
`toCNF_equisat`; here the clauses have to be the ones CaDiCaL was actually
given, because an LRAT proof's hints index clauses by position and its literals
name DIMACS variables.  So `composedCnf` mirrors `encode_composed_cnf`
(`src/compose.cpp`), and does not need to be *proved* to mirror it: a mismatch
makes the hints index the wrong clauses and the check fail.

**The two circuits share a variable space.**  Comparing them naively -- one
copy of each, joined at the primary inputs -- asks a solver to prove two
multipliers equivalent, which is the textbook hard case; measured, it costs 75s
and a 956 MB proof at 64 bits.  But almost every node of the rewritten AIG
*reproduces* a node of the original, and those become the very same CNF
variable, so the partial product network appears once and never enters the
refutation.  What is left is the two adders.  Measured, that is 4.0s and 98 MB
at 64 bits -- less than the adder miter this replaces.

The alignment is emitted as data and rechecked here (`alignOk`): an aligned
node must have, literally, the aligned definition of the node it claims to
reproduce.  So AMulet may compute it however it likes, and `align_denote` turns
it into the semantic fact.

Only one direction of the encoding is ever needed -- the same asymmetry 13
notes for polynomials.  Every clause holds under the assignment an input
valuation induces, hence an unsatisfiable CNF means no valuation makes the two
circuits differ.  `toCNF_equisat` is an iff because `bv_decide` must also read
counter-models back out; nothing here does.
-/
import PacSat.Sat

namespace PacSat

open Std.Sat

/-! ### Literal negation -/

/-- AIGER's `aiger_not`: literal `2v` is variable `v` and `2v+1` its negation,
    so negating flips the low bit. -/
def lnot (l : Nat) : Nat := if l % 2 = 0 then l + 1 else l - 1

theorem Aig.denote_lnot (c : Aig) (i : Nat → Bool) (l : Nat) :
    c.denote i (lnot l) = !(c.denote i l) := by
  unfold lnot
  by_cases h : l % 2 = 0
  · rw [if_pos h, Aig.denote_odd c i (l := l + 1) (by omega)]
    simp
  · rw [if_neg h, Aig.denote_odd c i (l := l) (by omega)]
    simp

/-! ### The alignment, as AMulet emits it (the check is in `Sat`) -/

/-- Read the emitter's numeric form of the alignment. -/
def parseAlign (s : String) : Array Nat :=
  match tokenize s with
  | n :: ts => (parseNats n.toNat ts #[]).1
  | [] => #[]

theorem alignVar_lt {a b : Aig} {al : Array Nat} (hok : alignOk a b al = true)
    {v w : Nat} (hv : alignVar b al v = some w) : w < a.M := by
  by_cases hin : v ≤ b.ninputs
  · rw [alignVar, if_pos hin] at hv
    cases hv
    have := alignOk_ninputs hok
    rw [Aig.M]; omega
  · exact (alignVar_spec hok hin hv).2.2.1

/-! ### The CNF, mirroring `encode_composed_cnf`

DIMACS variable `v + 1` is variable `v` of the original AIG; the rewritten
AIG's AND nodes follow, one variable each, whether or not they are aligned --
an aligned one is simply never named; and one flag per output pair closes it.
Straight formulas, no compaction table, so the assignment below needs no
inverse map and nothing about the numbering has to be checked. -/

/-- DIMACS literal of a literal of the rewritten AIG: an aligned one is the
    original's, an unaligned AND node gets a variable of its own. -/
def blit (a b : Aig) (al : Array Nat) (l : Nat) : Int :=
  match alignLit b al l with
  | some m => alit m
  | none =>
    if l % 2 = 0 then ((a.M + (l / 2 - b.ninputs - 1) + 1 : Nat) : Int)
    else -((a.M + (l / 2 - b.ninputs - 1) + 1 : Nat) : Int)

/-- Which variables of the original AIG the rewritten one reproduces, and whose
    definitions therefore need not be emitted twice. -/
def sharedVars (a b : Aig) (al : Array Nat) : Array Bool := Id.run do
  let mut r : Array Bool := Array.replicate a.M false
  for k in [0 : b.ands.size] do
    match alignVar b al (b.ninputs + 1 + k) with
    | some w => if w < r.size then r := r.set! w true
    | none => pure ()
  return r

/-- The flag saying that output `j` of the two circuits differs. -/
def flagLit (a b : Aig) (j : Nat) : Int := ((a.M + b.ands.size + j + 1 : Nat) : Int)

/-- The three Tseitin clauses of an AND node, given its literal and its two
    fanins as DIMACS literals. -/
def andInts (x r0 r1 : Int) : List (List Int) :=
  [[-x, r0], [-x, r1], [x, -r0, -r1]]

/-- AMulet's clauses, as DIMACS integers, in the order it emits them. -/
def composedInts (a b : Aig) (al : Array Nat) : List (List Int) :=
  let sh := sharedVars a b al
  [[alit 1]]
  ++ (List.range a.ands.size).flatMap (fun k =>
        if sh.getD (a.ninputs + 1 + k) false then [] else
        andInts (alit (2 * (a.ninputs + 1 + k)))
          (alit (andAt a k).1) (alit (andAt a k).2))
  ++ (List.range b.ands.size).flatMap (fun k =>
        match alignVar b al (b.ninputs + 1 + k) with
        | some _ => []
        | none =>
          andInts (blit a b al (2 * (b.ninputs + 1 + k)))
            (blit a b al (andAt b k).1) (blit a b al (andAt b k).2))
  ++ (List.range a.outputs.size).flatMap (fun j =>
        let o := alit (a.outputs.getD j 0)
        let p := blit a b al (b.outputs.getD j 0)
        let d := flagLit a b j
        [[-d, o, p], [-d, -o, -p]])
  ++ [(List.range a.outputs.size).map (flagLit a b)]

/-- Whether a clause contains a literal and its negation.  An AND node with
    complementary fanins has such a third clause. -/
def isTaut (cl : List Int) : Bool := cl.any (fun x => cl.contains (-x))

/-- The CNF AMulet handed to CaDiCaL, without tautologies: `bv_decide`'s
    checker drops them when it numbers the clauses (`CNF.convertLRAT'`), while
    CaDiCaL numbers every clause of the file, so AMulet leaves them out too and
    the clause ids of the refutation agree. -/
def composedCnf (a b : Aig) (al : Array Nat) : CNF Nat :=
  { clauses := (((composedInts a b al).filter (fun cl => !isTaut cl)).map
      (fun cl => cl.map dlit)).toArray }

/-! ### Soundness of the encoding

One assignment, read straight off the two circuits.  Every clause is then a
rearrangement of an AND node's defining equation, of the alignment fact, or of
what the flags mean. -/

/-- The DIMACS assignment an input valuation induces. -/
def casn (a b : Aig) (i : Nat → Bool) (v : Nat) : Bool :=
  if v < a.M then a.denote i (2 * v)
  else if v < a.M + b.ands.size then b.denote i (2 * (b.ninputs + 1 + (v - a.M)))
  else
    a.denote i (a.outputs.getD (v - a.M - b.ands.size) 0) !=
      b.denote i (b.outputs.getD (v - a.M - b.ands.size) 0)

theorem alit_ne_zero (l : Nat) : alit l ≠ 0 := by
  unfold alit; split <;> omega

/-- A positive DIMACS literal reads its variable; DIMACS counts from 1. -/
theorem evalDlit_pos (asn : Nat → Bool) (v : Nat) :
    evalDlit asn ((v + 1 : Nat) : Int) = asn v := by
  unfold evalDlit
  rw [show ((v + 1 : Nat) : Int).natAbs - 1 = v by omega,
      decide_eq_true (by omega : (0 : Int) < ((v + 1 : Nat) : Int))]
  cases asn v <;> rfl

theorem evalDlit_negv (asn : Nat → Bool) (v : Nat) :
    evalDlit asn (-((v + 1 : Nat) : Int)) = !(asn v) := by
  unfold evalDlit
  rw [show (-((v + 1 : Nat) : Int)).natAbs - 1 = v by omega,
      decide_eq_false (by omega : ¬ (0 : Int) < -((v + 1 : Nat) : Int))]
  cases asn v <;> rfl

theorem evalDlit_alit (a b : Aig) (i : Nat → Bool) {l : Nat} (hl : l < 2 * a.M) :
    evalDlit (casn a b i) (alit l) = a.denote i l := by
  have hcas : casn a b i (l / 2) = a.denote i (2 * (l / 2)) := by
    unfold casn; rw [if_pos (by omega : l / 2 < a.M)]
  unfold alit
  by_cases h : l % 2 = 0
  · rw [if_pos h, evalDlit_pos, hcas, show 2 * (l / 2) = l by omega]
  · rw [if_neg h, evalDlit_negv, hcas, Aig.denote_split a i l, if_pos (by omega)]

theorem blit_ne_zero (a b : Aig) (al : Array Nat) (l : Nat) : blit a b al l ≠ 0 := by
  unfold blit
  split
  · exact alit_ne_zero _
  · split
    · omega
    · omega

theorem evalDlit_blit (a b : Aig) (al : Array Nat) (ha : a.wf = true) (hb : b.wf = true)
    (hok : alignOk a b al = true) (i : Nat → Bool) {l : Nat} (hl : l < 2 * b.M) :
    evalDlit (casn a b i) (blit a b al l) = b.denote i l := by
  unfold blit
  split
  · -- aligned: the original's variable already carries the value
    rename_i m hm
    simp only [alignLit] at hm
    split at hm
    · exact absurd hm (by simp)
    rename_i w hw
    cases hm
    have hwlt : w < a.M := alignVar_lt hok hw
    rw [evalDlit_alit a b i (by omega),
      Aig.denote_split b i l, Aig.denote_split a i (2 * w + l % 2),
      align_denote a b al ha hb hok i _ _ hw,
      show (2 * w + l % 2) % 2 = l % 2 by omega,
      show 2 * ((2 * w + l % 2) / 2) = 2 * w by omega]
  · -- unaligned: a variable of its own, after the original's
    rename_i hm
    have hin : ¬ (l / 2 ≤ b.ninputs) := by
      intro h
      simp only [alignLit, alignVar, if_pos h] at hm
      exact absurd hm (by simp)
    have hks : l / 2 - b.ninputs - 1 < b.ands.size := by rw [Aig.M] at hl; omega
    have hcas : casn a b i (a.M + (l / 2 - b.ninputs - 1)) = b.denote i (2 * (l / 2)) := by
      unfold casn
      rw [if_neg (by omega), if_pos (by omega)]
      congr 2
      omega
    by_cases h : l % 2 = 0
    · rw [if_pos h, evalDlit_pos, hcas, show 2 * (l / 2) = l by omega]
    · rw [if_neg h, evalDlit_negv, hcas, Aig.denote_split b i l, if_pos (by omega)]

theorem Aig.getD_out_lt (c : Aig) (h : c.wf = true) (j : Nat) :
    c.outputs.getD j 0 < 2 * c.M := by
  by_cases hj : j < c.outputs.size
  · rw [show c.outputs.getD j 0 = c.outputs[j] by simp [Array.getD, hj]]
    exact Aig.wf_out c h j hj
  · rw [show c.outputs.getD j 0 = 0 by simp [Array.getD, hj], Aig.M]
    omega

theorem evalDlit_flag (a b : Aig) (i : Nat → Bool) (j : Nat) :
    evalDlit (casn a b i) (flagLit a b j)
      = (a.denote i (a.outputs.getD j 0) != b.denote i (b.outputs.getD j 0)) := by
  unfold flagLit
  rw [evalDlit_pos]
  unfold casn
  rw [if_neg (by omega), if_neg (by omega),
    show a.M + b.ands.size + j - a.M - b.ands.size = j by omega]

/-- The three clauses of an AND node hold whenever the node's literal really is
    the conjunction of its two fanins.  Both halves of the encoding go through
    this -- the original's nodes and the substituted adder's. -/
theorem andInts_sat (asn : Nat → Bool) {x r0 r1 : Int}
    (hx : x ≠ 0) (h0 : r0 ≠ 0) (h1 : r1 ≠ 0)
    (heq : evalDlit asn x = (evalDlit asn r0 && evalDlit asn r1)) :
    ∀ cl ∈ andInts x r0 r1, cl.any (evalDlit asn) = true := by
  intro cl hcl
  simp only [andInts, List.mem_cons, List.not_mem_nil, or_false] at hcl
  rcases hcl with rfl | rfl | rfl <;>
    simp only [List.any_cons, List.any_nil, Bool.or_false,
      evalDlit_neg asn hx, evalDlit_neg asn h0, evalDlit_neg asn h1, heq] <;>
    cases evalDlit asn r0 <;> cases evalDlit asn r1 <;> rfl

/-- **Every clause holds**, once the two circuits are assumed to differ at
    output `j0`.  Each is a rearrangement of an AND node's defining equation,
    of what a flag means, or -- the last one -- of the assumption itself. -/
theorem composedInts_sat (a b : Aig) (al : Array Nat) (ha : a.wf = true) (hb : b.wf = true)
    (hok : alignOk a b al = true) (i : Nat → Bool) {j0 : Nat} (hj0 : j0 < a.outputs.size)
    (hdiff : a.denote i (a.outputs.getD j0 0) ≠ b.denote i (b.outputs.getD j0 0)) :
    ∀ cl ∈ composedInts a b al, cl.any (evalDlit (casn a b i)) = true := by
  intro cl hcl
  -- `List.mem_range` is deliberately left out: with `k < size` in scope, `simp`
  -- unfolds the `getD`s and the bounds below stop matching syntactically
  simp only [composedInts, List.mem_append, List.mem_flatMap,
    List.mem_singleton] at hcl
  rcases hcl with (((hcl | ⟨k, hk, hcl⟩) | ⟨k, hk, hcl⟩) | ⟨j, hj, hcl⟩) | hcl
  · -- the constant, asserted as the true literal
    subst hcl
    have h1 : (1 : Nat) < 2 * a.M := by rw [Aig.M]; omega
    simp only [List.any_cons, List.any_nil, Bool.or_false, evalDlit_alit a b i h1,
      Aig.denote_one]
  · -- an AND node of the original circuit
    replace hk := List.mem_range.1 hk
    split at hcl
    · exact absurd hcl (by simp)
    obtain ⟨h0, h1⟩ := Aig.wf_and a ha k hk
    have hlt : a.ninputs + 1 + k < a.M := by rw [Aig.M]; omega
    have hbd : andAt a k = a.ands[k] := andAt_eq a hk
    have key : evalDlit (casn a b i) (alit (2 * (a.ninputs + 1 + k)))
        = (evalDlit (casn a b i) (alit (andAt a k).1) &&
           evalDlit (casn a b i) (alit (andAt a k).2)) := by
      rw [hbd, evalDlit_alit a b i (by omega), evalDlit_alit a b i (by omega),
        evalDlit_alit a b i (by omega)]
      exact Aig.denote_and a i k hk h0 h1
    exact andInts_sat _ (alit_ne_zero _) (alit_ne_zero _) (alit_ne_zero _) key cl hcl
  · -- an AND node of the substituted adder
    replace hk := List.mem_range.1 hk
    split at hcl
    · exact absurd hcl (by simp)
    obtain ⟨h0, h1⟩ := Aig.wf_and b hb k hk
    have hlt : b.ninputs + 1 + k < b.M := by rw [Aig.M]; omega
    have hbd : andAt b k = b.ands[k] := andAt_eq b hk
    have key : evalDlit (casn a b i) (blit a b al (2 * (b.ninputs + 1 + k)))
        = (evalDlit (casn a b i) (blit a b al (andAt b k).1) &&
           evalDlit (casn a b i) (blit a b al (andAt b k).2)) := by
      rw [hbd, evalDlit_blit a b al ha hb hok i (by omega),
        evalDlit_blit a b al ha hb hok i (by omega),
        evalDlit_blit a b al ha hb hok i (by omega)]
      exact Aig.denote_and b i k hk h0 h1
    exact andInts_sat _ (blit_ne_zero a b al _) (blit_ne_zero a b al _)
      (blit_ne_zero a b al _) key cl hcl
  · -- what a flag means: it holds only if that output really differs
    have eo := evalDlit_alit a b i (Aig.getD_out_lt a ha j)
    have ep := evalDlit_blit a b al ha hb hok i (Aig.getD_out_lt b hb j)
    have ed := evalDlit_flag a b i j
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hcl
    rcases hcl with rfl | rfl <;>
      simp only [List.any_cons, List.any_nil, Bool.or_false,
        evalDlit_neg _ (alit_ne_zero _), evalDlit_neg _ (blit_ne_zero a b al _),
        evalDlit_neg _ (by unfold flagLit; omega : flagLit a b j ≠ 0), eo, ep, ed] <;>
      cases a.denote i (a.outputs.getD j 0) <;>
      cases b.denote i (b.outputs.getD j 0) <;> rfl
  · -- and the assumption: some output does
    subst hcl
    rw [List.any_map]
    refine List.any_eq_true.2 ⟨j0, List.mem_range.2 hj0, ?_⟩
    simp only [Function.comp_apply, evalDlit_flag]
    cases h : a.denote i (a.outputs.getD j0 0) <;>
      cases h' : b.denote i (b.outputs.getD j0 0) <;> simp_all

theorem composedCnf_sat (a b : Aig) (al : Array Nat) (ha : a.wf = true) (hb : b.wf = true)
    (hok : alignOk a b al = true) (i : Nat → Bool) {j0 : Nat} (hj0 : j0 < a.outputs.size)
    (hdiff : a.denote i (a.outputs.getD j0 0) ≠ b.denote i (b.outputs.getD j0 0)) :
    CNF.eval (casn a b i) (composedCnf a b al) = true := by
  have h := composedInts_sat a b al ha hb hok i hj0 hdiff
  simp only [CNF.eval, composedCnf, List.all_toArray, List.all_eq_true, List.mem_map,
    forall_exists_index, and_imp]
  rintro cl cl' hcl' rfl
  have := h cl' (List.mem_filter.1 hcl').1
  simpa [CNF.Clause.eval, List.any_map, Function.comp_def, dlit, evalDlit] using this

/-! ### The check, and what it proves -/

/-- Everything the substitution certificate asserts, in one Boolean: both AIGs
    satisfy the AIGER ordering invariant, the alignment really reproduces the
    definitions it claims to, and the LRAT proof refutes the CNF those three
    determine.

    The last conjunct is `bv_decide`'s own checker, unchanged. -/
def composedOk (a b : Aig) (al : Array Nat) (cert : String) : Bool :=
  a.wf && b.wf && alignOk a b al &&
    Std.Tactic.BVDecide.Reflect.verifyCert (composedCnf a b al) cert

/-- **The rewrite did not change the circuit.**  For every input assignment,
    the circuit that was read and the circuit the certificate describes agree
    on every output. -/
theorem circuits_agree (a b : Aig) (al : Array Nat) (cert : String)
    (h : composedOk a b al cert = true) (i : Nat → Bool) (j : Nat)
    (hj : j < a.outputs.size) :
    a.denote i (a.outputs.getD j 0) = b.denote i (b.outputs.getD j 0) := by
  simp only [composedOk, Bool.and_eq_true] at h
  obtain ⟨⟨⟨ha, hb⟩, hok⟩, hcert⟩ := h
  by_contra hdiff
  have hu := Std.Tactic.BVDecide.Reflect.verifyCert_correct _ _ hcert
  have := composedCnf_sat a b al ha hb hok i hj hdiff
  rw [hu (casn a b i)] at this
  exact Bool.noConfusion this

/-! ### Carrying the multiplier statement back to the circuit that was read

`circuits_agree` is about `denote`; the specification layer speaks in `sig` and
in the operand layout.  The two meet in three places -- the outputs, operand A
and operand B -- and each is a `List.map` over a list the two circuits share. -/

/-- The two circuits agree on the primary inputs, which is all the operand
    layout ever reads. -/
theorem sig_transfer (a b : Aig) (hn : a.ninputs = b.ninputs) (i : Nat → Bool) {l : Nat}
    (h2 : l % 2 = 0) (hpos : 0 < l) (hle : l ≤ 2 * a.ninputs) :
    a.sig i l = b.sig i l := by
  rw [Aig.sig_of_lt a i (by rw [Aig.M]; omega), Aig.sig_of_lt b i (by rw [Aig.M]; omega),
    Aig.denote_input a i h2 (by omega) hle, Aig.denote_input b i h2 (by omega) (by omega)]

/-- Every entry is a primary input literal. -/
def inputLits (c : Aig) (xs : Array Nat) : Bool :=
  xs.toList.all fun l => (l % 2 == 0) && decide (0 < l) && decide (l ≤ 2 * c.ninputs)

/-- The composition certificate, plus the four facts that make the rewritten
    circuit's multiplier statement a statement about the original: same input
    count, same number of outputs, same operand layout, and that the layout is
    made of primary inputs. -/
def transferOk (a b : Aig) (al : Array Nat) (cert : String) : Bool :=
  composedOk a b al cert &&
  (a.ninputs == b.ninputs) && (a.outputs.size == b.outputs.size) &&
  (a.aBits == b.aBits) && (a.bBits == b.bBits) &&
  inputLits a a.aBits && inputLits a a.bBits

theorem lits_transfer (a b : Aig) (hn : a.ninputs = b.ninputs) (i : Nat → Bool)
    {xs : Array Nat} (hx : inputLits a xs = true) :
    xs.toList.map (a.sig i) = xs.toList.map (b.sig i) := by
  refine List.map_congr_left ?_
  intro l hl
  simp only [inputLits, List.all_eq_true] at hx
  have hl' := hx l hl
  simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at hl'
  exact sig_transfer a b hn i hl'.1.1 hl'.1.2 hl'.2

/-- `circuits_agree` from the bundled check, so a generated file needs only the
    one `native_decide`. -/
theorem circuits_agree_of_transfer (a b : Aig) (al : Array Nat) (cert : String)
    (h : transferOk a b al cert = true) (i : Nat → Bool) (j : Nat)
    (hj : j < a.outputs.size) :
    a.denote i (a.outputs.getD j 0) = b.denote i (b.outputs.getD j 0) := by
  simp only [transferOk, Bool.and_eq_true] at h
  exact circuits_agree a b al cert h.1.1.1.1.1.1 i j hj

theorem out_transfer (a b : Aig) (al : Array Nat) (cert : String)
    (h : transferOk a b al cert = true) (i : Nat → Bool) :
    (outIdx a).map (a.sig i) = (outIdx b).map (b.sig i) := by
  have h' := h
  simp only [transferOk, Bool.and_eq_true, beq_iff_eq] at h'
  obtain ⟨⟨⟨⟨⟨⟨hc, -⟩, hs⟩, -⟩, -⟩, -⟩, -⟩ := h'
  simp only [outIdx, List.map_map, Function.comp_def, hs]
  refine List.map_congr_left ?_
  intro j hj
  rw [Aig.sig_out, Aig.sig_out]
  exact circuits_agree a b al cert hc i j (by rw [hs]; exact List.mem_range.1 hj)

/-- **The circuit that was read multiplies.**  The algebraic certificate proves
    it of the rewritten circuit; the refutation moves it across. -/
theorem is_multiplier_sub (a b : Aig) (al : Array Nat) (comp cert : String) (n : Nat)
    (hchk : checkSpec b cert n = true) (htr : transferOk a b al comp = true) (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx a).map (a.sig i))).toNat
      = (BitVec.ofBoolListLE (a.aBits.toList.map (a.sig i))).toNat
        * (BitVec.ofBoolListLE (a.bBits.toList.map (a.sig i))).toNat := by
  have h := htr
  simp only [transferOk, Bool.and_eq_true, beq_iff_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨-, hn⟩, -⟩, haB⟩, hbB⟩, hxa⟩, hxb⟩ := h
  have ea : a.aBits.toList.map (a.sig i) = b.aBits.toList.map (b.sig i) := by
    rw [← haB]; exact lits_transfer a b hn i hxa
  have eb : a.bBits.toList.map (a.sig i) = b.bBits.toList.map (b.sig i) := by
    rw [← hbB]; exact lits_transfer a b hn i hxb
  rw [out_transfer a b al comp htr i, ea, eb]
  exact is_multiplier_bv b cert n hchk i

/-- The same, for two's complement operands. -/
theorem is_multiplier_signed_bv_transfer (a b : Aig) (al : Array Nat) (comp cert : String)
    (n : Nat) (hchk : checkSpecS b cert n = true) (htr : transferOk a b al comp = true)
    (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx a).map (a.sig i))).toInt
      = (BitVec.ofBoolListLE (a.aBits.toList.map (a.sig i))).toInt
        * (BitVec.ofBoolListLE (a.bBits.toList.map (a.sig i))).toInt := by
  have h := htr
  simp only [transferOk, Bool.and_eq_true, beq_iff_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨-, hn⟩, -⟩, haB⟩, hbB⟩, hxa⟩, hxb⟩ := h
  have ea : a.aBits.toList.map (a.sig i) = b.aBits.toList.map (b.sig i) := by
    rw [← haB]; exact lits_transfer a b hn i hxa
  have eb : a.bBits.toList.map (a.sig i) = b.bBits.toList.map (b.sig i) := by
    rw [← hbB]; exact lits_transfer a b hn i hxb
  rw [out_transfer a b al comp htr i, ea, eb]
  exact is_multiplier_signed_bv b cert n hchk i

end PacSat
