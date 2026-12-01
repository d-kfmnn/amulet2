/-
Lemma 1, generically: the polynomial encoding matches the AIG.

The replay backend proves this one node at a time — 194 emitted `gate_<k>`
lemmas for a 4-bit design, each a separate `simp only [...]; ring`.  Here it is
a single theorem quantified over the nodes of an `Aig`, so the AIG-to-polynomial
translation is *stated* rather than left as an emitter convention, and the
positional join between the circuit layer and the algebra layer disappears.

The axioms are derived from the AIG (`deriveAxioms`) instead of read from the
certificate.  `polysMatch` checks those against what the certificate actually
carries, and `spec_vanishes` composes the two halves into the reflective
backend's end-to-end theorem.
-/
import PacSat.Aig
import PacSat.ReflectSound

namespace PacSat

variable {S : Type} [CommRing S]

/-! ### The encoding -/

/-- The polynomial of an AIGER literal: `0`, `1`, `x_l`, or `1 - x_{l-1}`.

Variables are indexed by *even literal*, which is what `lean_sig_idx` writes
into the certificate. -/
def litPoly (l : Nat) : Poly :=
  if l = 0 then []
  else if l = 1 then [(1, [])]
  else if l % 2 = 1 then [(1, []), (-1, [l - 1])]
  else [(1, [l])]

/-- The gate constraint of AND node `k`: `-x_lhs + p(rhs0) * p(rhs1)`.
    Compare `gate.cpp:426-450`, which builds exactly this product. -/
def andPoly (c : Aig) (k : Nat) : Poly :=
  (-1, [2 * (c.ninputs + 1 + k)]) ::
    polyMul (litPoly (c.ands.getD k (0, 0)).1) (litPoly (c.ands.getD k (0, 0)).2)

/-- The constraint of output `j`: `-s_j + p(lit_j)`. -/
def outPoly (c : Aig) (j : Nat) : Poly :=
  (-1, [2 * c.M + j]) :: litPoly (c.outputs.getD j 0)

/-- The axioms of a certificate, derived from the AIG rather than read from the
    certificate.

Indices follow `gate.cpp:490` (`p->set_idx(2 + i - NN)`) and
`lean.cpp:lean_print_prelude`: `1` is the modulus generator `2^NN`, `k+2` is AND
node `k`, and `ands.size + 2 + j` is output `j`. -/
def deriveAxioms (c : Aig) : List (Nat × Poly) :=
  (1, [((2 : Int) ^ c.ninputs, ([] : Mono))]) ::
    (((List.range c.ands.size).map fun k => (k + 2, andPoly c k)) ++
     ((List.range c.outputs.size).map fun j => (c.ands.size + 2 + j, outPoly c j)))

/-! ### The valuation induced by the circuit -/

/-- The valuation a certificate is evaluated at: every signal index maps to its
    value in the circuit, embedded by `β`. -/
def βsig (c : Aig) (i : Nat → Bool) : Nat → S := fun x => β (c.sig i x)

/-- Booleanness of circuit signals, in the one form the checker's soundness
    proof consumes.  This is the *only* place the reflective pipeline uses it. -/
theorem idem_βsig (c : Aig) (i : Nat → Bool) : Idem (βsig (S := S) c i) := by
  intro v
  cases h : c.sig i v <;> simp [βsig, h, β]

/-! ### Each derived axiom vanishes -/

theorem evalPoly_litPoly (c : Aig) (i : Nat → Bool) {l : Nat} (hl : l < 2 * c.M) :
    evalPoly (βsig (S := S) c i) (litPoly l) = β (c.denote i l) := by
  rcases Nat.eq_zero_or_pos l with rfl | hpos
  · simp [litPoly, evalPoly]
  by_cases h1 : l = 1
  · subst h1; simp [litPoly, evalPoly, evalMono]
  by_cases hodd : l % 2 = 1
  · have hl' : l - 1 < 2 * c.M := by omega
    rw [Aig.denote_odd c i hodd, beta_not]
    simp only [litPoly, if_neg (by omega : ¬ l = 0), if_neg h1, if_pos hodd]
    rw [evalPoly_cons', evalPoly_cons', evalPoly_nil]
    simp only [evalMono_cons, evalMono_nil, mul_one, βsig, c.sig_of_lt i hl']
    push_cast
    ring
  · simp only [litPoly, if_neg (by omega : ¬ l = 0), if_neg h1, if_neg hodd]
    rw [evalPoly_cons', evalPoly_nil]
    simp [evalMono, βsig, c.sig_of_lt i hl]

theorem evalPoly_modulus (c : Aig) (i : Nat → Bool) (hmod : (2 : S) ^ c.ninputs = 0) :
    evalPoly (βsig (S := S) c i) [((2 : Int) ^ c.ninputs, ([] : Mono))] = 0 := by
  rw [evalPoly_cons', evalPoly_nil]
  push_cast
  simp [evalMono, hmod]

theorem evalPoly_andPoly (c : Aig) (hc : c.wf = true) (i : Nat → Bool)
    {k : Nat} (hk : k < c.ands.size) :
    evalPoly (βsig (S := S) c i) (andPoly c k) = 0 := by
  obtain ⟨h0, h1⟩ := c.wf_and hc k hk
  have hget : c.ands.getD k (0, 0) = c.ands[k] := by
    simp [Array.getD_eq_getD_getElem?, Array.getElem?_eq_getElem hk]
  have hlhs : 2 * (c.ninputs + 1 + k) < 2 * c.M := by
    simp only [Aig.M]; omega
  have hr0 : (c.ands[k]).1 < 2 * c.M := by omega
  have hr1 : (c.ands[k]).2 < 2 * c.M := by omega
  rw [andPoly, hget, evalPoly_cons', evalPoly_polyMul (idem_βsig c i),
      evalPoly_litPoly c i hr0, evalPoly_litPoly c i hr1]
  simp only [evalMono_cons, evalMono_nil, mul_one, βsig, c.sig_of_lt i hlhs]
  rw [c.denote_and i k hk h0 h1, beta_and]
  push_cast
  ring

theorem evalPoly_outPoly (c : Aig) (hc : c.wf = true) (i : Nat → Bool)
    {j : Nat} (hj : j < c.outputs.size) :
    evalPoly (βsig (S := S) c i) (outPoly c j) = 0 := by
  have hget : c.outputs.getD j 0 = c.outputs[j] := by
    simp [Array.getD_eq_getD_getElem?, Array.getElem?_eq_getElem hj]
  rw [outPoly, evalPoly_cons', hget, evalPoly_litPoly c i (c.wf_out hc j hj)]
  simp only [evalMono_cons, evalMono_nil, mul_one, βsig, Aig.sig_out, hget]
  push_cast
  ring

/-- **Lemma 1.**  Every polynomial the AIG gives rise to vanishes at the
    valuation the AIG itself induces — one theorem for every node of every
    circuit, in place of the emitter's per-node lemmas. -/
theorem deriveAxioms_vanish (c : Aig) (hc : c.wf = true) (i : Nat → Bool)
    (hmod : (2 : S) ^ c.ninputs = 0) :
    ∀ n p, (n, p) ∈ deriveAxioms c → evalPoly (βsig (S := S) c i) p = 0 := by
  intro n p hp
  simp only [deriveAxioms, List.mem_cons, List.mem_append, List.mem_map,
             List.mem_range, Prod.mk.injEq] at hp
  rcases hp with ⟨-, rfl⟩ | ⟨k, hk, -, rfl⟩ | ⟨j, hj, -, rfl⟩
  · exact evalPoly_modulus c i hmod
  · exact evalPoly_andPoly c hc i hk
  · exact evalPoly_outPoly c hc i hj

/-! ### Joining the two halves

Everything above is about the AIG; `checkCert_sound` is about the certificate.
What connects them is that the axioms the certificate carries are the axioms the
AIG derives — a decidable check on data, which is the point: re-elaborating the
axioms as terms would reintroduce exactly the cost the reflective backend
removes. -/

/-- Do the derived axioms and the certificate's axioms agree, pairwise?

Single-pass and position-by-position, which **assumes the two lists are in the
same order**.  They are, for every certificate AMulet emits — `deriveAxioms`
follows `gen_gate_constraint`'s loop — but that is an emitter property, not a
theorem, so a reordering there shows up as `checkAll` returning `false` rather
than as unsoundness.

Index equality is checked for the same reason (it catches emitter drift) but is
not used by the soundness proof: `checkCert_sound` needs only that each
certificate axiom *vanishes*, and that follows from the polynomial alone. -/
def polysMatch : List (Nat × Poly) → List (Nat × Poly) → Bool
  | [], [] => true
  | (n1, p1) :: as, (n2, p2) :: bs =>
      n1 == n2 && polyEq p2 p1 && polysMatch as bs
  | _, _ => false

theorem polysMatch_sound {σ : Nat → S} (h : Idem σ) :
    ∀ (der cax : List (Nat × Poly)), polysMatch der cax = true →
      (∀ n q, (n, q) ∈ der → evalPoly σ q = 0) →
      ∀ n p, (n, p) ∈ cax → evalPoly σ p = 0 := by
  intro der
  induction der with
  | nil =>
    intro cax hm _ n p hp
    cases cax with
    | nil => simp at hp
    | cons _ _ => simp [polysMatch] at hm
  | cons d ds ih =>
    intro cax hm hder n p hp
    cases cax with
    | nil => simp at hp
    | cons c cs =>
      obtain ⟨n1, p1⟩ := d
      obtain ⟨n2, p2⟩ := c
      simp only [polysMatch, Bool.and_eq_true] at hm
      rcases List.mem_cons.1 hp with heq | hmem
      · rw [Prod.mk.injEq] at heq
        rw [heq.2, polyEq_sound h hm.1.2]
        exact hder n1 p1 List.mem_cons_self
      · exact ih cs hm.2 (fun n q hq => hder n q (List.mem_cons_of_mem _ hq)) n p hmem

/-- Everything the reflective backend checks, in one Boolean.

`n` pins the input count, so that the `2^n = 0` the caller supplies is about the
right ring.  Folding the well-formedness check in here rather than emitting it
separately keeps the generated file to a single `native_decide`. -/
def checkAllP (c : Aig) (pc : Cert) (n : Nat) : Bool :=
  (c.ninputs == n) && c.wf &&
    polysMatch (deriveAxioms c) pc.axioms && checkParsed pc

/-- Parses the certificate once for both of its uses. -/
def checkAll (c : Aig) (cert : String) (n : Nat) : Bool :=
  checkAllP c (parseCert cert) n

theorem checkAll_eq (c : Aig) (cert : String) (n : Nat) :
    checkAll c cert n = ((c.ninputs == n) && c.wf &&
      polysMatch (deriveAxioms c) (certAxioms cert) && checkCert cert) := rfl

/-- **The reflective backend's theorem.**  One decidable check on data and one
    fact about the coefficient ring, and the certificate's specification
    polynomial vanishes at the valuation the circuit induces — for every input. -/
theorem spec_vanishes (c : Aig) (i : Nat → Bool) (cert : String) (n : Nat)
    (hmod : (2 : S) ^ n = 0) (hall : checkAll c cert n = true) :
    evalPoly (βsig (S := S) c i) (certTarget cert) = 0 := by
  rw [checkAll_eq] at hall
  simp only [Bool.and_eq_true, beq_iff_eq] at hall
  obtain ⟨⟨⟨hn, hwf⟩, hm⟩, hchk⟩ := hall
  refine checkCert_sound (idem_βsig c i) cert ?_ hchk
  exact polysMatch_sound (idem_βsig c i) _ _ hm
    (deriveAxioms_vanish c hwf i (by rw [hn]; exact hmod))

/-! ### Smoke test

A three-node AIG, small enough to read: `x = a ∧ b` (variable 3), `y = ¬x`
(variable 4, as `¬x ∧ ¬x`), `z = a ∧ y` (variable 5), with outputs `z` and the
constant `1`.  This pins the index scheme — a change to it shows up here rather
than as a silent mismatch against a certificate. -/

private def demo : Aig :=
  { ninputs := 2
    ands    := #[(2, 4), (7, 7), (2, 8)]
    outputs := #[10, 1]
    aBits   := #[2]
    bBits   := #[4] }

example : demo.wf = true := by decide

#guard (deriveAxioms demo).map Prod.fst == [1, 2, 3, 4, 5, 6]
#guard andPoly demo 0 == [((-1 : Int), [6]), (1, [2, 4])]
#guard outPoly demo 0 == [((-1 : Int), [12]), (1, [10])]
#guard outPoly demo 1 == [((-1 : Int), [13]), (1, [])]

/-- Lemma 1 instantiated: every axiom this AIG derives vanishes at the
    valuation the AIG induces. -/
example (i : Nat → Bool) (n : Nat) (p : Poly)
    (h : (n, p) ∈ deriveAxioms demo) :
    evalPoly (βsig (S := ZMod (2 ^ 2)) demo i) p = 0 :=
  deriveAxioms_vanish demo (by decide) i (two_pow_eq_zero 2) n p h

end PacSat
