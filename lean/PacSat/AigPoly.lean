/-
The AIG-to-polynomial encoding, built the way `bv_decide` builds its
AIG-to-CNF encoding.

`Std/Sat/AIG/CNF.lean` turns an AIG into CNF in four layers: a tiny encoder per
`Decl` constructor with a `@[simp]` evaluation lemma each; a distinguished
assignment that evaluates the AIG at every node; an invariant saying everything
emitted so far holds at that assignment, with one preservation lemma per
constructor; and a traversal that maintains it.  `toCNF_equisat` falls out.

This module is the same four layers with polynomials as the destination.  CNF
and polynomials are *sibling* encodings of the same AIG, not stages of one
pipeline — going through CNF would introduce Tseitin variables and lose the
algebra, which is the whole content here.

Two things get simpler than the CNF version, one gets harder:

  * no cache or marking.  `toCNF` walks the cone of one entry node and marks
    what it has seen; a multiplier needs the constraint of *every* node, so a
    fold over `decls` visits each exactly once by construction.  That removes
    `Cache`, `IsExtensionBy` and their extension lemmas.
  * no `Unsat` direction.  The CNF theorem is an iff because satisfiability has
    to be reflected back; a vanishing polynomial only ever needs one direction.
  * the invariant is not Boolean.  It lives in a `CommRing` and needs `Idem`,
    i.e. the Booleanness of circuit signals, which is what makes
    `evalPoly_polyMul` apply.
-/
import PacSat.ReflectSound
import Std.Sat.AIG

namespace PacSat

open Std.Sat

variable {S : Type} [CommRing S]

/-! ### Per-declaration encoding

Mirrors `AIG.Decl.falseToCNF` / `atomToCNF` / `gateToCNF`.  Node `i` is
polynomial variable `i`; atom `a` is variable `a + decls.size`, the same
namespace shift `toCNF` uses, so node and atom variables cannot collide. -/

namespace Decl

/-- A fanin as a polynomial: `x_v`, or `1 - x_v` when inverted. -/
def faninToPoly (v : Nat) (inv : Bool) : Poly :=
  if inv then [(1, []), (-1, [v])] else [(1, [v])]

/-- `Decl.false` at `output`: `x_out = 0`. -/
def falseToPoly (output : Nat) : Poly := [(1, [output])]

/-- `Decl.atom` at `output`: `x_out - x_atom = 0`. -/
def atomToPoly (output atom : Nat) : Poly := [(1, [output]), (-1, [atom])]

/-- `Decl.gate` at `output`: `-x_out + lhs * rhs = 0`. -/
def gateToPoly (output lhs rhs : Nat) (linv rinv : Bool) : Poly :=
  (-1, [output]) :: polyMul (faninToPoly lhs linv) (faninToPoly rhs rinv)

/-- Value of a fanin. -/
def faninVal (σ : Nat → S) (v : Nat) (inv : Bool) : S :=
  if inv then 1 - σ v else σ v

theorem evalPoly_faninToPoly (σ : Nat → S) (v : Nat) (inv : Bool) :
    evalPoly σ (faninToPoly v inv) = faninVal σ v inv := by
  cases inv <;> (simp [faninToPoly, faninVal, evalPoly, evalMono]; try ring)

theorem evalPoly_falseToPoly (σ : Nat → S) (output : Nat) :
    evalPoly σ (falseToPoly output) = σ output := by
  simp [falseToPoly, evalPoly, evalMono]

theorem evalPoly_atomToPoly (σ : Nat → S) (output atom : Nat) :
    evalPoly σ (atomToPoly output atom) = σ output - σ atom := by
  simp only [atomToPoly, evalPoly, evalMono, List.map_cons, List.map_nil, List.sum_cons,
             List.sum_nil, List.prod_cons, List.prod_nil]
  push_cast
  ring

theorem evalPoly_gateToPoly {σ : Nat → S} (h : Idem σ)
    (output lhs rhs : Nat) (linv rinv : Bool) :
    evalPoly σ (gateToPoly output lhs rhs linv rinv)
      = -σ output + faninVal σ lhs linv * faninVal σ rhs rinv := by
  rw [gateToPoly, evalPoly_cons', evalPoly_polyMul h,
      evalPoly_faninToPoly, evalPoly_faninToPoly]
  simp [evalMono]

end Decl

/-! ### The distinguished assignment

Mirrors `toCNF.cnfSatAssignment`: below `decls.size` a variable reads the AIG's
own value at that node, above it reads the atom assignment. -/

/-- Evaluate the AIG at node `v`, or read the atom assignment above the nodes. -/
def aigAssign (aig : AIG Nat) (assign : Nat → Bool) : Nat → Bool := fun v =>
  if h : v < aig.decls.size then
    AIG.denote assign ⟨aig, ⟨v, false, h⟩⟩
  else
    assign (v - aig.decls.size)

/-- The same, embedded in the coefficient ring. -/
def βaig (aig : AIG Nat) (assign : Nat → Bool) : Nat → S := fun v => β (aigAssign aig assign v)

theorem idem_βaig (aig : AIG Nat) (assign : Nat → Bool) : Idem (βaig (S := S) aig assign) :=
  idem_beta _

@[simp] theorem βaig_node (aig : AIG Nat) (assign : Nat → Bool) {v : Nat}
    (h : v < aig.decls.size) :
    βaig (S := S) aig assign v = β (AIG.denote assign ⟨aig, ⟨v, false, h⟩⟩) := by
  simp [βaig, aigAssign, h]

@[simp] theorem βaig_atom (aig : AIG Nat) (assign : Nat → Bool) (a : Nat) :
    βaig (S := S) aig assign (a + aig.decls.size) = β (assign a) := by
  have : ¬ (a + aig.decls.size < aig.decls.size) := by omega
  simp [βaig, aigAssign, this]

/-! ### The invariant

Mirrors `toCNF.State.Inv`: everything emitted so far vanishes at the AIG's own
valuation. -/

/-- Every polynomial in `ps` vanishes at the AIG's own valuation. -/
def Inv (aig : AIG Nat) (assign : Nat → Bool) (ps : List Poly) : Prop :=
  ∀ p ∈ ps, evalPoly (βaig (S := S) aig assign) p = 0

theorem Inv_nil (aig : AIG Nat) (assign : Nat → Bool) : Inv (S := S) aig assign [] := by
  intro p hp; simp at hp

theorem Inv_append {aig : AIG Nat} {assign : Nat → Bool} {ps qs : List Poly}
    (h1 : Inv (S := S) aig assign ps) (h2 : Inv (S := S) aig assign qs) :
    Inv (S := S) aig assign (ps ++ qs) := by
  intro p hp
  rcases List.mem_append.1 hp with h | h
  · exact h1 p h
  · exact h2 p h

theorem Inv_falseToPoly {aig : AIG Nat} {assign : Nat → Bool} {i : Nat}
    {h : i < aig.decls.size} (heq : aig.decls[i]'h = .false) :
    Inv (S := S) aig assign [Decl.falseToPoly i] := by
  intro p hp
  simp only [List.mem_singleton] at hp
  subst hp
  rw [Decl.evalPoly_falseToPoly, βaig_node aig assign h, AIG.denote_idx_false heq]
  simp

theorem Inv_atomToPoly {aig : AIG Nat} {assign : Nat → Bool} {i a : Nat}
    {h : i < aig.decls.size} (heq : aig.decls[i]'h = .atom a) :
    Inv (S := S) aig assign [Decl.atomToPoly i (a + aig.decls.size)] := by
  intro p hp
  simp only [List.mem_singleton] at hp
  subst hp
  rw [Decl.evalPoly_atomToPoly, βaig_node aig assign h, βaig_atom,
      AIG.denote_idx_atom heq]
  simp

theorem Inv_gateToPoly {aig : AIG Nat} {assign : Nat → Bool} {i : Nat}
    {lhs rhs : AIG.Fanin} {h : i < aig.decls.size}
    (heq : aig.decls[i]'h = .gate lhs rhs) :
    Inv (S := S) aig assign
      [Decl.gateToPoly i lhs.gate rhs.gate lhs.invert rhs.invert] := by
  intro p hp
  simp only [List.mem_singleton] at hp
  subst hp
  have hl : lhs.gate < aig.decls.size := Nat.lt_trans (aig.hdag h heq).left h
  have hr : rhs.gate < aig.decls.size := Nat.lt_trans (aig.hdag h heq).right h
  rw [Decl.evalPoly_gateToPoly (idem_βaig aig assign), βaig_node aig assign h,
      AIG.denote_idx_gate heq]
  simp only [Decl.faninVal, βaig_node aig assign hl, βaig_node aig assign hr]
  -- the two fanins, with their inverter bits resolved
  have hlv : (AIG.denote assign ⟨aig, ⟨lhs.gate, lhs.invert, hl⟩⟩)
      = (AIG.denote assign ⟨aig, ⟨lhs.gate, false, hl⟩⟩ ^^ lhs.invert) := by
    cases hd : aig.decls[lhs.gate]'hl with
    | false => simp [AIG.denote_idx_false hd]
    | atom a => simp [AIG.denote_idx_atom hd]
    | gate l r => simp [AIG.denote_idx_gate hd]
  have hrv : (AIG.denote assign ⟨aig, ⟨rhs.gate, rhs.invert, hr⟩⟩)
      = (AIG.denote assign ⟨aig, ⟨rhs.gate, false, hr⟩⟩ ^^ rhs.invert) := by
    cases hd : aig.decls[rhs.gate]'hr with
    | false => simp [AIG.denote_idx_false hd]
    | atom a => simp [AIG.denote_idx_atom hd]
    | gate l r => simp [AIG.denote_idx_gate hd]
  rw [hlv, hrv]
  cases lhs.invert <;> cases rhs.invert <;>
    cases AIG.denote assign ⟨aig, ⟨lhs.gate, false, hl⟩⟩ <;>
    cases AIG.denote assign ⟨aig, ⟨rhs.gate, false, hr⟩⟩ <;>
    simp [β]

/-! ### The traversal

Mirrors `toCNF.go`, without the cache: every node is visited exactly once
because the fold is over `List.range decls.size`. -/

/-- The constraint of node `i`. -/
def declToPoly (aig : AIG Nat) (i : Nat) : Poly :=
  if h : i < aig.decls.size then
    match aig.decls[i] with
    | .false => Decl.falseToPoly i
    | .atom a => Decl.atomToPoly i (a + aig.decls.size)
    | .gate l r => Decl.gateToPoly i l.gate r.gate l.invert r.invert
  else []

/-- Every gate constraint of an AIG. The analogue of `AIG.toCNF`. -/
def toPoly (aig : AIG Nat) : List Poly :=
  (List.range aig.decls.size).map (declToPoly aig)

theorem Inv_declToPoly (aig : AIG Nat) (assign : Nat → Bool) (i : Nat) :
    Inv (S := S) aig assign [declToPoly aig i] := by
  rw [declToPoly]
  split
  · split
    · rename_i heq; exact Inv_falseToPoly heq
    · rename_i a heq; exact Inv_atomToPoly heq
    · rename_i l r heq; exact Inv_gateToPoly heq
  · intro p hp
    simp only [List.mem_singleton] at hp
    subst hp
    simp [evalPoly]

/-- **The encoding is correct.** Every polynomial `toPoly` produces vanishes at
    the valuation the AIG itself induces — the analogue of `toCNF_equisat`. -/
theorem toPoly_vanishes (aig : AIG Nat) (assign : Nat → Bool) :
    Inv (S := S) aig assign (toPoly aig) := by
  intro p hp
  rw [toPoly, List.mem_map] at hp
  obtain ⟨i, -, rfl⟩ := hp
  exact Inv_declToPoly aig assign i _ List.mem_cons_self

/-! ### Restricting to an entry node's cone

`toCNF` encodes only the nodes reachable from its `Entrypoint`, using the cache
marks both to avoid re-encoding shared nodes *and* to bound the walk.  Splitting
those two jobs apart is what lets this module drop the cache: reachability is a
single reverse sweep, because `IsDAG` puts every fanin at a smaller index than
its gate, and de-duplication is then automatic because the emit step is a
`filter` over indices rather than a recursion.

A multiplier uses every node, so `toPoly` is the operative definition; this
exists so the correspondence with `toCNF` is exact. -/

/-- Propagate a mark at index `i` to its fanins. -/
def markFanins (decls : Array (AIG.Decl Nat)) (marks : Array Bool) (i : Nat) : Array Bool :=
  if marks.getD i false then
    match decls[i]? with
    | some (.gate l r) => (marks.setIfInBounds l.gate true).setIfInBounds r.gate true
    | _ => marks
  else marks

/-- Sweep indices `n-1 … 0`, which is enough for a DAG in `IsDAG` order. -/
def reachableGo (decls : Array (AIG.Decl Nat)) : Nat → Array Bool → Array Bool
  | 0, marks => marks
  | n + 1, marks => reachableGo decls n (markFanins decls marks n)

/-- The nodes reachable from `root`. -/
def reachable (aig : AIG Nat) (root : Nat) : Array Bool :=
  reachableGo aig.decls aig.decls.size
    ((Array.replicate aig.decls.size false).setIfInBounds root true)

/-- The constraints of the nodes in an entry point's cone -- the exact analogue
    of what `toCNF` walks. -/
def toPolyFrom (entry : AIG.Entrypoint Nat) : List Poly :=
  let marks := reachable entry.aig entry.ref.gate
  ((List.range entry.aig.decls.size).filter (fun i => marks.getD i false)).map
    (declToPoly entry.aig)

/-- Reachability is irrelevant to correctness: each node's constraint vanishes
    on its own, so restricting the set cannot break the invariant.  This is why
    the cache needs no soundness argument here, where `toCNF` needs
    `Cache.Inv`. -/
theorem toPolyFrom_vanishes (entry : AIG.Entrypoint Nat) (assign : Nat → Bool) :
    Inv (S := S) entry.aig assign (toPolyFrom entry) := by
  intro p hp
  rw [toPolyFrom, List.mem_map] at hp
  obtain ⟨i, -, rfl⟩ := hp
  exact Inv_declToPoly _ assign i _ List.mem_cons_self

/-! ### Asserting the entry node

`toCNF` finishes by adding the unit clause `[(entry.ref.gate, !entry.ref.invert)]`,
asserting the entry node is true; `toCNF_equisat` is then about the
satisfiability of that.  The polynomial analogue is a polynomial that vanishes
exactly when the node is true. -/

/-- `x_g - 1` when the entry is positive, `x_g` when it is inverted. -/
def assertPoly (entry : AIG.Entrypoint Nat) : Poly :=
  if entry.ref.invert then [(1, [entry.ref.gate])]
  else [(1, [entry.ref.gate]), (-1, [])]

theorem evalPoly_assertPoly [Nontrivial S] (entry : AIG.Entrypoint Nat) (assign : Nat → Bool) :
    evalPoly (βaig (S := S) entry.aig assign) (assertPoly entry) = 0
      ↔ AIG.denote assign entry = true := by
  obtain ⟨aig, g, inv, hg⟩ := entry
  have hval : AIG.denote assign ⟨aig, ⟨g, inv, hg⟩⟩
      = (AIG.denote assign ⟨aig, ⟨g, false, hg⟩⟩ ^^ inv) := by
    cases hd : aig.decls[g]'hg with
    | false => simp [AIG.denote_idx_false hd]
    | atom a => simp [AIG.denote_idx_atom hd]
    | gate l r => simp [AIG.denote_idx_gate hd]
  simp only [assertPoly, hval]
  cases inv <;>
    cases h : AIG.denote assign ⟨aig, ⟨g, false, hg⟩⟩ <;>
      simp [evalPoly, evalMono, βaig_node aig assign hg, h, β]

/-! ### Smoke test

Build `x = a ∧ ¬b` with the same constructors `bv_decide` uses, and read off its
polynomials.  `decls` ends up `#[.false, .atom 0, .atom 1, .gate ..]`, so the
node variables are `0..3` and the atom variables `0+4` and `1+4`. -/

private def demoEntry : AIG.Entrypoint Nat :=
  let e1 := AIG.empty.mkAtom (0 : Nat)
  let e2 := e1.aig.mkAtom (1 : Nat)
  let r1 : AIG.Ref e2.aig := e1.ref.cast (by decide)
  e2.aig.mkGate ⟨r1, e2.ref.not⟩

private def demoAig : AIG Nat := demoEntry.aig

#guard demoAig.decls.size == 4
#guard toPoly demoAig
  == [ [(1, [0])]                                  -- node 0: x_0 = 0
     , [(1, [1]), (-1, [4])]                       -- node 1: x_1 = a
     , [(1, [2]), (-1, [5])]                       -- node 2: x_2 = b
     , [(-1, [3]), (1, [1]), (-1, [1, 2])] ]       -- node 3: -x_3 + x_1(1 - x_2)

-- The cone of the entry node is nodes 1, 2 and 3: the constant at index 0 is
-- unreachable, so `toPolyFrom` drops it where `toPoly` keeps it.
#guard (toPolyFrom demoEntry).length == 3
#guard !((toPolyFrom demoEntry).contains [((1 : Int), [0])])
#guard (toPoly demoAig).contains [((1 : Int), [0])]

-- Asserting the entry node: `x_3 - 1`.
#guard assertPoly demoEntry == [((1 : Int), [3]), (-1, [])]

/-- The encoding theorem, instantiated. -/
example (assign : Nat → Bool) :
    ∀ p ∈ toPoly demoAig, evalPoly (βaig (S := ZMod 256) demoAig assign) p = 0 :=
  toPoly_vanishes demoAig assign

example (assign : Nat → Bool) :
    ∀ p ∈ toPolyFrom demoEntry,
      evalPoly (βaig (S := ZMod 256) demoEntry.aig assign) p = 0 :=
  toPolyFrom_vanishes demoEntry assign

end PacSat
