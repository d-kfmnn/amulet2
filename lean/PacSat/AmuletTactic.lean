/-
The `amulet` tactic.

AMulet emits a circuit and a certificate as two string literals.  Everything
that has to happen to turn them into a multiplier theorem is the same every
time: check the pair with `checkSpec`, then apply the generic theorem of
`Spec.lean` to the resulting Boolean.  The tactic does that, so the emitter
writes data and a goal rather than data and a proof.

The width argument of `checkSpec` is not free: `checkAll` requires
`c.ninputs == n`, so the only `n` at which the check can succeed is
`c.ninputs`.  The wrappers below fix it there, which is what lets the tactic
read everything else off the goal -- `n` is the one thing the statement of a
multiplier theorem does not mention, and so the one thing unification cannot
recover.
-/
import Lean
import PacSat.Spec
import PacSat.AmuletSat

namespace PacSat

/-! ### Width-fixed wrappers

Identical conclusions to the theorems of `Spec.lean`; they differ only in
taking the check at `c.ninputs` rather than at an arbitrary `n`. -/

theorem is_multiplier_of_check (c : Aig) (cert : String)
    (hchk : checkSpec c cert c.ninputs = true) (i : Nat → Bool) :
    outVal c i = aVal c i * bVal c i :=
  is_multiplier_alg c cert c.ninputs hchk i

theorem is_multiplier_bv_of_check (c : Aig) (cert : String)
    (hchk : checkSpec c cert c.ninputs = true) (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx c).map (c.sig i))).toNat
      = (BitVec.ofBoolListLE (c.aBits.toList.map (c.sig i))).toNat
        * (BitVec.ofBoolListLE (c.bBits.toList.map (c.sig i))).toNat :=
  is_multiplier_bv c cert c.ninputs hchk i

theorem is_multiplier_signed_of_check (c : Aig) (cert : String)
    (hchk : checkSpecS c cert c.ninputs = true) (i : Nat → Bool) :
    outValS c i = aValS c i * bValS c i :=
  is_multiplier_signed c cert c.ninputs hchk i

theorem is_multiplier_signed_bv_of_check (c : Aig) (cert : String)
    (hchk : checkSpecS c cert c.ninputs = true) (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx c).map (c.sig i))).toInt
      = (BitVec.ofBoolListLE (c.aBits.toList.map (c.sig i))).toInt
        * (BitVec.ofBoolListLE (c.bBits.toList.map (c.sig i))).toInt :=
  is_multiplier_signed_bv c cert c.ninputs hchk i

/-! ### Adder substitution

When a rewrite happened, the certificate is about the rewritten circuit and the
theorem wanted is about the original.  Bundling the two checks into one Boolean
keeps that case to a single `native_decide` as well. -/

def checkTransfer (a b : Aig) (al : Array Nat) (comp cert : String) : Bool :=
  checkSpec b cert b.ninputs && transferOk a b al comp

def checkTransferS (a b : Aig) (al : Array Nat) (comp cert : String) : Bool :=
  checkSpecS b cert b.ninputs && transferOk a b al comp

theorem is_multiplier_bv_of_transfer (a b : Aig) (al : Array Nat) (comp cert : String)
    (h : checkTransfer a b al comp cert = true) (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx a).map (a.sig i))).toNat
      = (BitVec.ofBoolListLE (a.aBits.toList.map (a.sig i))).toNat
        * (BitVec.ofBoolListLE (a.bBits.toList.map (a.sig i))).toNat := by
  rw [checkTransfer, Bool.and_eq_true] at h
  exact is_multiplier_sub a b al comp cert b.ninputs h.1 h.2 i

theorem is_multiplier_signed_bv_of_transfer (a b : Aig) (al : Array Nat) (comp cert : String)
    (h : checkTransferS a b al comp cert = true) (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx a).map (a.sig i))).toInt
      = (BitVec.ofBoolListLE (a.aBits.toList.map (a.sig i))).toInt
        * (BitVec.ofBoolListLE (a.bBits.toList.map (a.sig i))).toInt := by
  rw [checkTransferS, Bool.and_eq_true] at h
  exact is_multiplier_signed_bv_transfer a b al comp cert b.ninputs h.1 h.2 i

/-! ### The tactic

`amulet cert` closes any of the four multiplier statements -- natural or
integer valued, in `Nat`/`Int` or in `BitVec` form -- about whichever circuit
the goal mentions.  Signedness is read off the goal rather than configured:
the `Int`-valued statements are the ones that need `checkSpecS`.

`amulet_kernel cert` discharges the check by kernel reduction instead of by
compilation, which is the kernel-only trusted base.  It stands to `amulet` as
`decide +kernel` stands to `native_decide`, and it is the wrong choice at any
certificate size that occurs in practice -- see the evaluation; it is here so
that the configuration can be exercised at all. -/

/-- Shared by `amulet` and `amulet_kernel`: pick the theorem the goal is an
    instance of and leave its check as the goal `hchk`.

    The choice is made on the head symbol of the equation's left-hand side,
    which distinguishes all four statements and costs nothing.  Trying the four
    in turn with `first` does not work here: refuting the wrong one means
    unifying `outVal c i` against a `BitVec` projection, and the unifier
    unfolds both against the circuit's data before giving up, which exhausts
    the heartbeat limit on an 8-bit design. -/
syntax (name := amuletApply) "amulet_apply " term : tactic

open Lean Elab Tactic Meta in
elab_rules : tactic
  | `(tactic| amulet_apply $arg:term) => do
    evalTactic (← `(tactic| intros))
    withMainContext do
      let tgt ← instantiateMVars (← getMainTarget)
      let some (_, lhs, _) := tgt.eq?
        | throwError "amulet: the goal is not an equation:{indentExpr tgt}"
      let thm ← match lhs.getAppFn.constName? with
        | some ``outVal       => pure (``is_multiplier_alg, ``is_multiplier_of_check)
        | some ``outValS      => pure (``is_multiplier_signed, ``is_multiplier_signed_of_check)
        | some ``BitVec.toNat => pure (``is_multiplier_bv, ``is_multiplier_bv_of_check)
        | some ``BitVec.toInt => pure (``is_multiplier_signed_bv, ``is_multiplier_signed_bv_of_check)
        | _ => throwError
            "amulet: the goal is not a multiplier statement.\n\
             Expected the left-hand side to be `outVal`, `outValS`, or a \
             `BitVec` `toNat`/`toInt` projection, but found:{indentExpr lhs}"
      -- A `String` is a certificate and the check still has to be run; anything
      -- else is taken to be a proof of the check, which then supplies the
      -- certificate and the width as well.  Passing the proof is what keeps a
      -- file with several multiplier statements down to a single check.
      let ty ← instantiateMVars (← inferType (← elabTerm arg none))
      if ty.isConstOf ``String then
        evalTactic (← `(tactic| refine $(mkIdent thm.2) _ $arg ?hchk _))
      else
        evalTactic (← `(tactic| exact $(mkIdent thm.1) _ _ _ $arg _))

/-- Prove that the circuit in the goal multiplies, from the certificate `cert`. -/
syntax (name := amuletTac) "amulet " term : tactic

/-- `amulet`, with the certificate check done by the kernel rather than the
    compiler. -/
syntax (name := amuletKernelTac) "amulet_kernel " term : tactic

/-- `amulet cert transfer b al comp`: the goal is about the circuit that was
    read, while `cert` is about the rewritten circuit `b`; `al` and `comp` are
    the alignment and the refutation that move the statement across. -/
-- The three are `ident`s, not `term`s: three adjacent `term`s cannot be
-- parsed, since `b al comp` is itself a term.  Generated code always passes
-- names, and by-hand use can bind them first.
syntax (name := amuletTransferTac)
  "amulet " term " transfer " ident ident ident : tactic

open Lean Elab Tactic Meta in
elab_rules : tactic
  | `(tactic| amulet $cert:term transfer $b:ident $al:ident $comp:ident) => do
    evalTactic (← `(tactic| intros))
    withMainContext do
      let tgt ← instantiateMVars (← getMainTarget)
      let some (_, lhs, _) := tgt.eq?
        | throwError "amulet: the goal is not an equation:{indentExpr tgt}"
      let thm ← match lhs.getAppFn.constName? with
        | some ``BitVec.toNat => pure ``is_multiplier_bv_of_transfer
        | some ``BitVec.toInt => pure ``is_multiplier_signed_bv_of_transfer
        | _ => throwError
            "amulet … transfer: expected a `BitVec` `toNat`/`toInt` goal, \
             but found:{indentExpr lhs}"
      evalTactic (← `(tactic| refine $(mkIdent thm) _ $b $al $comp $cert ?hchk _))
      evalTactic (← `(tactic| all_goals native_decide))

-- `all_goals` rather than `case hchk`: when the argument is a proof of the
-- check rather than a certificate, `amulet_apply` closes the goal outright and
-- there is no `hchk` left to discharge.
macro_rules
  | `(tactic| amulet $arg:term) =>
    `(tactic| (amulet_apply $arg
               all_goals native_decide))
  | `(tactic| amulet_kernel $arg:term) =>
    `(tactic| (amulet_apply $arg
               all_goals decide +kernel))

end PacSat
