# PacSat

SAT and algebra, interleaved: a Lean 4 library that checks algebraic (PAC)
certificates together with SAT (LRAT) refutations, and proves that the
circuit in an AIGER file multiplies. It checks the Lean files written by
AMulet2 (`-lean`, `-lean-reflect`).

```
amulet -certify <in.aig> <out.polys> <out.lean> <out.spec> -p2 -lean
```

## Configuration axes

| flag | default | alternative |
|---|---|---|
| `-p1` / `-p2` / `-p3` | `-p2` | certificate granularity, PC to NSS -- unchanged from the PAC backend |
| `-lean-steps` | one `have` chain inside `algebra` | one standalone theorem per proof rule, assembled by a tactic-free application chain |
| `-lean-char` | modulus via `two_pow_eq_zero` | modulus via `reduce_mod_char`, absorbed into the ring's characteristic |
| `-lean-reflect` | proof terms (replay) | certificate *and AIG* as data for the reflective checker in `PacSat/Reflect.lean` -- far faster, but `native_decide` puts the compiler in the trusted base |
| `-signed` | unsigned (`toNat`) | two's complement (`toInt`); selects `checkSpecS` / `is_multiplier_signed` |

All combinations are valid; `-lean-steps` and `-lean-char` imply `-lean`.

### Measured (sp-ar-rc / bp-ar-rc, `-p2`, elaboration time)

| design | `have` chain | `-lean-steps` | speedup |
|---|---:|---:|---:|
| 4-bit  | 11s | 7s  | 1.6x |
| 6-bit  | 31s | 16s | 1.9x |
| 8-bit  | 68s | 29s | 2.3x |

`-lean-steps` produces a ~50% larger file and is faster anyway, by a margin that
grows with size.  The reason is context: in the `have` chain every step is
elaborated against all 136 signals, all 128 gate hypotheses and every previously
derived `have`, which grows as the proof proceeds.  As standalone theorems the
same steps carry a mean of 5.8 signals and 3.2 premises each.  It also makes the
steps independent, which is what would let them be split across modules and
checked in parallel.

`-lean-char` costs nothing in time but changes the axiom set from
`[propext, Quot.sound]` to `[propext, Classical.choice, Quot.sound]`, and only
for designs that actually use the modulus -- so it makes Booth and non-Booth
rows differ.  That is why it is not the default.

## What the generated file contains

### Replay (`-lean`)

| Layer | Contents |
|---|---|
| circuit | `n<lit>`/`o<j>`, the AIG transcribed as Boolean definitions |
| `algebra` | gate constraints as hypotheses, the LPAC certificate replayed one `linear_combination` per rule |
| `gate_<i>` | one lemma per AIG node, discharging a gate constraint against the circuit definition |
| `spec_holds` | the composition, over `ZMod (2 ^ NN)` |

### Reflection (`-lean-reflect`)

| Declaration | Contents |
|---|---|
| `fileHex` | the bytes of `<in.aig>`, as hex |
| `aBits`, `bBits` | the operand layout, which the AIGER format does not record |
| `circuit` | `fromFile fileHex aBits bBits` -- the circuit is parsed from the file's own bytes, in Lean |
| `cert` | the certificate, as one line of integers |
| `is_multiplier` | the output word is the product of the operands, as bit vectors -- `toNat`, or `toInt` under `-signed` |

`is_multiplier` is proved by the `amulet` tactic (`PacSat/AmuletTactic.lean`),
which runs one `native_decide` over `checkSpec` -- input count, AIGER ordering
invariant, axioms-match-the-AIG, the replay, the operand layout, and that the
certificate targets the multiplier specification -- and applies the soundness
theorem to it.

With `-substitute` (a `cl`/`ks`/`bk`/`lf` final stage adder) the certificate is
about the *rewritten* circuit, which is in no file, so the file carries it
together with the check that gets the result back to the one that was read:

| Declaration | Contents |
|---|---|
| `original` | `fromFile fileHex aBits bBits` -- the circuit that was read |
| `aigData` | the rewritten AIG as one line of integers: `<ninputs> <nands> [<rhs0> <rhs1>]* <nouts> <literal>*` |
| `circuit` | `parseAig aigData` |
| `alignData`, `alignment` | for each AND node of the rewritten circuit, the original variable it reproduces, or `0` |
| `compCert` | CaDiCaL's LRAT refutation of the two circuits differing, verbatim |
| `is_multiplier` | **the circuit that was read multiplies** -- stated about `original` |

Here the tactic is `amulet cert transfer circuit alignment compCert`, and its one
`native_decide` covers `checkTransfer`: both ordering invariants, the alignment,
the LRAT proof, the four facts that make the operand layout transfer, and the
algebraic check of the rewritten circuit.

Neither the circuit nor the certificate is elaborated as a term, which is the
point: at 48 bits that is 26,881 AND nodes and 24,767 proof steps that the
elaborator never sees.

`#print axioms is_multiplier` is what the file ends on.

## The AIG-to-polynomial encoding

`PacSat/Aig.lean` gives the AIG a semantics (`Aig.denote`, on AIGER
literals) and `PacSat/Encode.lean` gives it an encoding
(`litPoly`/`andPoly`/`outPoly`, assembled by `deriveAxioms`).  The link between
them is one theorem:

```lean
theorem deriveAxioms_vanish (c : Aig) (hc : c.wf = true) (i : Nat → Bool)
    (hmod : (2 : S) ^ c.ninputs = 0) :
    ∀ n p, (n, p) ∈ deriveAxioms c → evalPoly (βsig (S := S) c i) p = 0
```

`denote` guards each child recursion rather than requiring the AIGER ordering
invariant up front, so it is total for any `Aig`; the invariant is `Aig.wf`, a
decidable check folded into `checkAll`.

`spec_vanishes` composes this with the checker's soundness theorem, and
`PacSat/Spec.lean` lifts it to a multiplier statement -- which is what a
generated file exports:

```lean
theorem is_multiplier_bv (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx circuit).map (circuit.sig i))).toNat
      = (BitVec.ofBoolListLE (circuit.aBits.toList.map (circuit.sig i))).toNat
        * (BitVec.ofBoolListLE (circuit.bBits.toList.map (circuit.sig i))).toNat
```

The lift is a range argument (both sides are `< 2^NN`, so the congruence *is*
the equation) plus one induction relating `BitVec.ofBoolListLE` to the weighted
sum.  Everything is in Horner form, so nothing is ever `2^n`-cased.

`polysMatch` compares the derived and certificate axioms position by position,
which assumes they are in the same order.  They are; a reordering would make
`checkAll` return `false` and the proof stop compiling, not make an unsound
proof compile.

## AIG to polynomials, the `bv_decide` way

`PacSat/AigPoly.lean` encodes a `Std.Sat.AIG` -- the AIG `bv_decide`
bitblasts into -- as polynomials, following the architecture of
`Std/Sat/AIG/CNF.lean`: one encoder per `Decl` constructor with an evaluation
lemma each, a distinguished assignment that evaluates the AIG at every node, an
invariant with one preservation lemma per constructor, and a traversal that
maintains it.  `toPoly_vanishes` is the analogue of `toCNF_equisat`.

CNF and polynomials are *sibling* encodings of the same AIG, not stages of one
pipeline: routing polynomials through CNF would introduce Tseitin variables and
lose the algebra.

| | `bv_decide` | PacSat |
|---|---|---|
| encoding | `toCNF` | `toPoly` |
| asserted | entry node is true | the specification polynomial |
| solver | CaDiCaL | AMulet |
| certificate | LRAT | PAC/LPAC |
| checked by | the LRAT checker | `checkCert` |

Both columns are in use here -- *The SAT step, and the composition*, below,
is the LRAT one.

`toPolyFrom` restricts to an entry node's cone, as `toCNF` does; `assertPoly` is
the analogue of its final unit clause.  Neither needs a cache: reachability is a
reverse sweep (fanins sit at smaller indices), and each node's constraint
vanishes on its own, so the invariant is a property of the finished list rather
than something the traversal has to carry.

`AigStd.lean` converts this project's `Aig` into a `Std.Sat.AIG` so `toPoly` can
be checked against `deriveAxioms` on real designs -- it agrees on all 26,784 AND
nodes of a 48-bit multiplier.  That is validation, not adoption: the AMulet
pipeline still runs on the project's own `Aig` type.

## The SAT step, and the composition

`PacSat/AmuletSat.lean` checks the adder substitution rather than trusting it,
and gets the multiplier statement back to the circuit that was read.

The checking is `bv_decide`'s: `Std.Tactic.BVDecide.Reflect.verifyCert` and
`verifyCert_correct` are used as they stand, and they are stated over a plain
`Std.Sat.CNF Nat`, so they apply to AMulet's CNF without adaptation.

What this file adds is the bridge from an unsatisfiable CNF back to the AIGs it
came from.  `bv_decide` gets that from `toCNF_equisat`, but an LRAT proof's
hints index clauses by position and its literals name DIMACS variables, so the
CNF here has to be *AMulet's*, down to clause order and numbering.
`composedCnf` mirrors `encode_composed_cnf` (`src/compose.cpp`) for that
reason -- and the mirror needs no proof of faithfulness, because a mismatch
makes the hints index the wrong clauses and the check fail.

**The two circuits share a variable space.**  Almost every node of the
rewritten AIG reproduces a node of the original -- 48,044 of 48,852 at 64
bits -- and those become the very same CNF variable.  The partial product
network is then encoded once, its clauses are satisfied by construction, and
the refutation is about the two adders and nothing else.  Definitions are
emitted only for the nodes the circuits do *not* share, which is why comparing
whole circuits costs less than comparing the adders alone.

The correspondence is emitted as data and rechecked (`alignOk`): an aligned
node must have, literally, the aligned definition of the node it claims to
reproduce.  `align_denote` turns that into the semantic fact by induction, so
AMulet may compute the alignment however it likes.

The direction proved is the only one needed: every clause holds under the
assignment an input valuation induces, so an unsatisfiable CNF means no
valuation makes the two circuits differ.  `toCNF_equisat` is an iff because
`bv_decide` also reads counter-models back out; nothing here does.

```lean
theorem circuits_agree (a b : Aig) (al : Array Nat) (cert : String)
    (h : composedOk a b al cert = true) (i : Nat → Bool) (j : Nat)
    (hj : j < a.outputs.size) :
    a.denote i (a.outputs.getD j 0) = b.denote i (b.outputs.getD j 0)
```

`transferOk` adds the four decidable facts that carry this from `denote` to the
specification layer's `sig` and operand layout, and
`is_multiplier_sub` applies `is_multiplier_bv` to the rewritten circuit
and rewrites the three lists across.

What is still trusted is `aBits`/`bBits` -- which inputs form which operand,
which binary AIGER does not record and AMulet works out, carried across as
data rather than derived.  The circuit that was read is parsed from `fileHex`,
the file's own bytes, in Lean, so it is not taken from AMulet's account of the
file (R6).  See `FINDINGS.md`, sections 15 and 18.

## The modulus

AMulet works in `Z/2^NN [X] / (X_i^2 - X_i)`: two ideal quotients, of which it
handles the exponent one implicitly (monomials are sets) and the coefficient one
explicitly, as generator 1 of the certificate.

Here the coefficient quotient is the *characteristic of the coefficient ring*,
so it is not an assumption of `algebra` at all.  AMulet's mod rules -- whose
conclusions are always `2^NN * p` (`multiply_poly_with_constant` at the
`print_pac_mod_rule` call sites in `elimination.cpp`) -- are discharged in place
with `two_pow_eq_zero`.  Circuits that need the modulus (Booth recoding) and
circuits that do not therefore produce proofs of identical shape and identical
axiom set.

Mathlib's `reduce_mod_char` closes those steps outright, making the modulus
vanish entirely -- but it depends on `Classical.choice`, which would give Booth
multipliers a different axiom set from non-Booth ones.  Swapping to it is a
one-line change in `lean_mod_rule`; note it does not see through `abbrev`, which
is why the generated files use `local notation "R"` for the coefficient ring.

The exponent quotient cannot be absorbed the same way: the only commutative ring
in which every element is idempotent is Boolean, of characteristic 2.  `x^2 = x`
is a property of the image of `β`, not of the ring, so it stays a rewrite.

## Boolean signals

Circuit signals are Boolean, so every polynomial variable appears as `β s`.
AMulet's proof steps are Boolean-reduced, so a plain `ring` cannot close them --
the residual lies in the ideal generated by `x^2 - x`.  Each step is a sum of
products of two multilinear polynomials, so no atom ever reaches exponent 3 and
`β s ^ 2 = β s` is the only reduction needed.  The `bool_ring` tactic in
`PacSat/Basic.lean` does exactly that, and is passed as `linear_combination`'s
normaliser on every emitted step.

## Checking a generated proof

Build the library once, then check a generated file against it:

```
lake build PacSat
lake env lean /path/to/out.lean
```

A replay file ends in `#print axioms spec_holds` and should report
`[propext, Quot.sound]` -- kernel only, no `ofReduceBool`, no `native_decide`.
A reflective file ends in `#print axioms is_multiplier` and reports
`[propext, Classical.choice, Quot.sound, is_multiplier._native.native_decide.ax…]`,
with `-substitute` or without.  `PacSat/Bench/satcl8.lean` is a file produced
with `-substitute`, kept as a regression (`lake build` builds it).
