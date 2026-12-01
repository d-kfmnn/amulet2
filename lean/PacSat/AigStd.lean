/-
Validation: run `toPoly` (13) on real multiplier AIGs.

`AigPoly.lean` encodes a `Std.Sat.AIG`; the AMulet pipeline carries this
project's own `Aig`.  This module converts one to the other so that `toPoly` can
be checked against `deriveAxioms` on actual designs, rather than only on the
four-node demo.

This is *validation*, not adoption -- nothing in the certificate pipeline goes
through here.  What it buys is the difference between "we built the analogous
encoding" and "we built it and it produces the right polynomials for a 48-bit
multiplier".

The layout is chosen so that **decls index = AIGER variable index**: `decls[0]`
is the constant, `decls[v] = .atom (v-1)` for an input, and
`decls[ninputs+1+k]` is AND node `k`.  AIGER's literal encoding then coincides
with `Fanin` on the nose -- `Fanin.mk gate invert = gate*2 ||| invert.toNat` is
exactly `2v + inverter` -- so a fanin is `Fanin.ofRaw` of the literal, with no
arithmetic at all.
-/
import PacSat.Encode
import PacSat.AigPoly

namespace PacSat

open Std.Sat

/-! ### Conversion -/

/-- The declaration at index `i`, in AIGER variable numbering. -/
def declAt (c : Aig) (i : Nat) : AIG.Decl Nat :=
  if i = 0 then .false
  else if i ≤ c.ninputs then .atom (i - 1)
  else
    match c.ands[i - c.ninputs - 1]? with
    | some (r0, r1) => .gate (AIG.Fanin.ofRaw r0) (AIG.Fanin.ofRaw r1)
    | none => .false

def toStdDecls (c : Aig) : Array (AIG.Decl Nat) :=
  ((List.range c.M).map (declAt c)).toArray

@[simp] theorem toStdDecls_size (c : Aig) : (toStdDecls c).size = c.M := by
  simp [toStdDecls]

@[simp] theorem toStdDecls_getElem (c : Aig) (i : Nat) (h : i < (toStdDecls c).size) :
    (toStdDecls c)[i] = declAt c i := by
  simp [toStdDecls]

theorem toStdDecls_isDag (c : Aig) (hc : c.wf = true) : AIG.IsDAG Nat (toStdDecls c) := by
  intro i lhs rhs h heq
  rw [toStdDecls_getElem] at heq
  rw [declAt] at heq
  split at heq
  · exact absurd heq (by simp)
  · split at heq
    · exact absurd heq (by simp)
    · rename_i hgt
      split at heq
      · rename_i r0 r1 hlk
        obtain ⟨hk, hget⟩ := Array.getElem?_eq_some_iff.1 hlk
        have hidx : c.ninputs + 1 + (i - c.ninputs - 1) = i := by
          simp only [toStdDecls_size, Aig.M] at h
          omega
        obtain ⟨h0, h1⟩ := c.wf_and hc _ hk
        rw [hidx] at h0 h1
        rw [hget] at h0 h1
        injection heq with hl hr
        subst hl; subst hr
        constructor
        · simp only [AIG.Fanin.gate]; omega
        · simp only [AIG.Fanin.gate]; omega
      · exact absurd heq (by simp)

/-- This project's `Aig` as a `Std.Sat.AIG`. -/
def stdAig (c : Aig) (hc : c.wf = true) : AIG Nat where
  decls := toStdDecls c
  cache := AIG.Cache.empty
  hdag  := toStdDecls_isDag c hc
  hzero := by simp [Aig.M]
  hconst := by simp [declAt]

/-! ### Relabelling, so the two encodings can be compared

`toPoly` numbers a node by its `decls` index and an atom by `a + decls.size`;
`deriveAxioms` numbers a signal by its AIGER literal.  Node `v` becomes literal
`2v`, and atom `a` (which is variable `a+1`) becomes literal `2(a+1)` -- under
which an atom's constraint `x_v - x_(a+size)` collapses to `0`, exactly as the
end of 13 predicted. -/

def relabel (size : Nat) (x : Nat) : Nat :=
  if x < size then 2 * x else 2 * (x - size + 1)

def relabelStdPoly (size : Nat) (p : Poly) : Poly :=
  normalize (p.map (fun t => (t.1, sortMono (t.2.map (relabel size)))))

/-! ### The check

Every AND node's polynomial, as produced by `toPoly` on the `Std.Sat.AIG`,
matches the one `deriveAxioms` produces on the same design; and every atom
node's polynomial collapses to zero. -/

def toPolyAgrees (c : Aig) (hc : c.wf = true) : Bool :=
  let a := stdAig c hc
  let sz := a.decls.size
  ((List.range c.ands.size).all fun k =>
      polyEq (relabelStdPoly sz (declToPoly a (c.ninputs + 1 + k))) (andPoly c k))
  && ((List.range c.ninputs).all fun j =>
      polyEq (relabelStdPoly sz (declToPoly a (j + 1))) [])

end PacSat
