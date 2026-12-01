# PacSat — findings and decisions

Working record of the Lean 4 certificate backend for AMulet2 (`-lean`).
Everything below was measured on this machine unless marked *unverified*.

Lean 4.31.0, Mathlib v4.31.0. Benchmarks from `calgtp/benchmarks/mult`
(`sp-ar-rc-N`, `bp-ar-rc-N`).

---

## 1. Status

Two backends, both driven from `amulet -certify <in.aig> <polys> <out.lean> <spec>`:

| backend | flag | what it emits | proved | scale reached |
|---|---|---|---|---|
| replay | `-lean` | Lean proof terms, one `linear_combination` per rule | end-to-end for the emitted circuit | 8 bits, 68s |
| reflection | `-lean-reflect` | the certificate *and the AIG* as data for a verified checker | **the circuit multiplies**, signed and unsigned | 64 bits, 8.4s |

**Replay** produces a self-contained file with four layers -- circuit, `algebra`
(the certificate replayed), `gate_<i>` (one encoding lemma per AIG node), and
`spec_holds` composing them over `ZMod (2 ^ NN)`. Axiom base
`[propext, Quot.sound]`: kernel only, no `native_decide`, no `ofReduceBool`, no
`sorryAx`. (`Classical.choice` appears only under `-lean-char`, see 5.3.)

Circuits whose final stage adder is not a ripple-carry adder additionally need
`-substitute`, which runs the SAT equivalence check inside AMulet (14) and
carries CaDiCaL's LRAT refutation into the Lean file, where `bv_decide`'s own
checker verifies it (15). The refutation is of the *whole rewrite*, not only of
the adder, so the two halves compose: a `cl`/`ks`/`bk`/`lf` multiplier ends at

```lean
theorem is_multiplier_bv_original (i : Nat → Bool) : ...
```

-- the circuit that was **read** multiplies, with no solver and no rewrite in
the trusted base. Largest so far `sp-wt-cl-64`: 16.2s for both halves, of which
4.1s is the SAT call and 98 MB the proof it leaves behind.

That theorem is about `original`, which until 18 was `parseAig` of a numeric
string AMulet's emitter wrote out -- a transcription, trusted. It no longer is:
the generated file now also carries the input file's own bytes and a
`native_decide` that `original` (or `circuit`, on the designs that need no
substitution) is what those bytes parse to, so the final theorem,
`is_multiplier_bv_read`, is about a circuit tied to the file on disk rather
than to AMulet's account of it. R6, closed (18).

**Reflection** emits two string literals — the certificate and the AIG — and
checks them computationally, in a single `native_decide`. Three theorems, axiom
base `[propext, Classical.choice, Quot.sound]` and no `sorry`:
`checkCert_sound` (8), that an accepted certificate's target vanishes if its
axioms do; `deriveAxioms_vanish` (9), that the polynomials an AIG gives rise to
vanish on that AIG; `spec_vanishes` (10), joining them; and `is_multiplier` (11),
lifting that to a statement about bit vector multiplication. `native_decide` puts
the compiler in the trusted base.

The generated headline is

```lean
theorem is_multiplier_bv (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx circuit).map (circuit.sig i))).toNat
      = (BitVec.ofBoolListLE (circuit.aBits.toList.map (circuit.sig i))).toNat
        * (BitVec.ofBoolListLE (circuit.bBits.toList.map (circuit.sig i))).toNat
```

— for every input assignment, the output word is the product of the operands.

**The reflective backend proves the circuit multiplies**, signed and unsigned,
including Booth recoding -- largest so far `2c-bp-ar-rc-64`: 128 inputs, 37,127
AND nodes, 8.4s. What it still takes on faith is that `native_decide`'s
compiler is correct (Config B; kernel-only is R4) -- that `aigData` is a
faithful transcription of the AIGER file was R6, closed in 18.

The replay backend stops at the polynomial statement. Nothing blocks giving it
the same bridge — 11 is written against `Aig`, not against reflection — but it
caps at 8 bits, so it is the baseline, not the target.

What remains is in 16: kernel-only reflection (R4), measurements (R7), and --
for the composition half of the paper -- adopting `Std.Sat.AIG` (R9) and the
SAT-dependent benchmarks (R8).

---

## 2. AMulet-side audit

### 2.1 Preprocessing is inside the proof

Answers decision 2 of the project plan. `remove_internal_xor_gates`,
`remove_single_occs_gates`, `remove_slice_minus_one_gates`,
`eliminate_booth_pattern` and `decomposing` all take the proof file and emit
del/add/mul rules (`polynomial_solver.cpp:98-124`). Slicing itself emits
nothing — it only reorders.

**Consequence:** `is_multiplier` is the honest headline theorem for the
`-verify`/`-certify` path. The only preprocessing outside the proof is
`-substitute` (adder substitution via a CNF miter), which the plan already
descopes. State this explicitly in the paper.

### 2.2 The emitter is a 7-function interface

All 32 proof-rule emissions live in `elimination.cpp` and every one funnels
through the seven `print_pac_*` functions in `pac.cpp`. The Lean backend
therefore needed **no changes to `elimination.cpp`** — it dispatches inside
`pac.cpp` (plus `nss.cpp` for the `-p3` single combination).

### 2.3 Granularity already exists

`-p1`/`-p2`/`-p3` (`amulet.cpp:153-161`) are the plan's independent variable,
already implemented. `-p3` routes through `nss.cpp print_cofactors_poly_nss` —
the NSS end of the PC–NSS spectrum, free.

PAC output for `sp-ar-rc-4`, all three checked by `pacheck` (`TARGET CHECKED`):

| mode | proof lines | inferences |
|---|---:|---:|
| -p1 | 709 | 291 |
| -p2 | 344 | 127 |
| -p3 | 129 | 1 |

### 2.4 The coefficient ring is Z/2^NN, not Z

`polynomial.cpp:373` sets `mod_coeff = 2^NN` via `init_mpz(NN)`, and it is
emitted as *generator 1* of every certificate (`1 256;` heads each `.polys`).
The plan's Lemma 1 sketch (`beta : Bool -> Z`) does not account for this.

`NN` is the number of inputs, which `parser.cpp:78-84` forces to be even and
equal to the number of outputs. So operands are `n = NN/2` bits, the product is
exactly `2n` bits, and `(2^n-1)^2 < 2^{2n}` holds structurally — AMulet rejects
a truncated multiplier rather than accept one.

### 2.5 Variable namespaces are nearly unified

`gate.cpp:123-150`: inputs `a<i>`/`b<i>`, internal `l<aiger literal>`, outputs
`s<j>`. `Var::num` is the AIGER literal for inputs and internal gates.
**Trap:** for output gates `num = M-i-1`, which is `<= 0`; the output position
is the index in the *name*. Getting this wrong produced `o-7` in a first draft.

### 2.6 AIGER ordering invariant holds

Checked across `sp-ar-rc-4`, `bp-ar-rc-4`, `sp-ar-rc-8`: **929 AND nodes, zero**
reference a literal >= their own. `Aig.denote` no longer needs this to be
*defined* (it guards each child recursion instead, 9) — but it needs it to be
*unfolded*, so the invariant survives as the decidable `Aig.wf`, checked on the
emitted data rather than assumed.

### 2.7 Bug fixed

Commit `cff5957` added `print_all_gate_constraints(f2)` at
`polynomial_solver.cpp:95`, writing 128 `[amulet2] gate …` comment lines into
the `.proof` file — the PAC output was not a valid certificate. Now guarded to
stdout at `-v3`. Verified: `pacheck` reports `TARGET CHECKED` at all three
granularities.

---

## 3. Gate 1 — is replay viable?

**Yes, but not with plain `ring`.** AMulet's proof steps are Boolean-reduced, so
the residual of a step lies in the ideal generated by `x^2 - x`. On step 196 of
the 4-bit proof, `linear_combination … ` leaves

```
-(l18*b1) + l18*b1^2 + l18^2*b1 - l18^2*b1^2 = 0
```

**The exponent bound is 2 and can never be 3.** Every AMulet rule is a sum of
products of *two* multilinear polynomials, so no atom exceeds exponent 2.
Therefore a single rewrite `β x ^ 2 = β x` is sufficient — no per-variable
hypotheses, no per-step lists.

`bool_ring` (in `PacSat/Basic.lean`) is
`ring_nf; try simp only [beta_sq]; try ring1`, passed as `linear_combination`'s
normaliser on every step.

### Two traps found while getting this to work

- **Unresolved ring metavariable.** `have h : <poly> = 0` leaves the coefficient
  ring undetermined (`= 0` carries no information), producing a
  `synthesize pending MVars` heartbeat timeout rather than a useful error.
  Every emitted statement must ascribe the ring: `= (0 : R)`.
- **`all_goals` not `try`.** If `ring_nf` closes the goal, a following tactic
  errors with "no goals"; `all_goals (try …)` is a no-op on zero goals.

---

## 4. The three-layer structure and how the layers join

`algebra` is quantified over abstract Booleans and mentions no circuit.
`gate_<k>` proves each gate constraint from the circuit definitions.
`spec_holds` joins them **positionally**: the `k`-th argument fills the `k`-th
binder. `l18` and `n18` share the number 18 only as a mnemonic — Lean never
checks that correspondence.

Both lists are emitted by the same traversal (`lean_foreach_signal` in
`lean.cpp`), once with `emit_binder` and once with `emit_argument`, so they
agree by construction. A misalignment would be a **type error**, not a silently
wrong proof: the supplied `gate_k i` must have exactly the type the substituted
hypothesis demands.

This is nonetheless the weakest seam in the design. It is gone on the
reflective path (9); it stands on the replay path, deliberately — see
"What R3 does not do" in 9.

---

## 5. Decisions

### 5.1 Roll our own encoding, over `ZMod (2 ^ NN)`

Polynomial variables are `β s` for a Boolean signal `s`, where
`β : Bool -> S` is `if b then 1 else 0`. Coefficient ring is `ZMod (2 ^ NN)`.

*Rejected:* keeping the plan's `Z`. The identity is genuinely **false over Z**
for Booth-encoded designs (5.3), so a Z-based encoding would prove `sp-ar-rc`
and fail on `bp-ar-rc`.

### 5.2 Both ideal quotients, and why only one can be absorbed

AMulet works in `Z/2^N [X] / (X_i^2 - X_i)` — two ideal quotients. AMulet
handles the exponent one implicitly (monomials are sets) and the coefficient one
explicitly (generator 1). In Lean the coefficient quotient becomes the *ring's
characteristic* and leaves the proof.

The exponent quotient **cannot** be absorbed the same way: the only commutative
ring in which every element is idempotent is Boolean, of characteristic 2.
`x^2 = x` is a property of the image of `β`, not of the ring, so it stays a
rewrite. Building a proper quotient type would not help — `ring` would treat the
images as atoms and still need the lemma. The asymmetry in `bool_ring` is
therefore intrinsic, not an artefact of the encoding.

### 5.3 Modulus: `two_pow_eq_zero`, not `reduce_mod_char` (default)

Every mod-rule conclusion is `2^NN * p` — `multiply_poly_with_constant` at all
three `print_pac_mod_rule` call sites (`elimination.cpp:608, 642, 686`). So over
`ZMod (2^NN)` it is a fact about the ring, not an assumption. `h1` was dropped
from `algebra` entirely.

Whether the modulus is *used* is design-dependent:

| design | `h1` uses in the certificate |
|---|---:|
| `sp-ar-rc-4` | 0 — identity holds over Z |
| `sp-ar-rc-4` `-p3` | 0 |
| `bp-ar-rc-4` | 3, with polynomial cofactors |

**`bp-ar-rc` is the benchmark that matters.** Booth recoding produces
intermediate negative partial products that only cancel modulo `2^NN`, so the
exactness of the final claim comes entirely from the range argument. Writing the
`BitVec` bridge against `sp-ar-rc` would let a wrong bridge pass.

Mathlib's `reduce_mod_char` closes those steps outright and is available as
`-lean-char`, but it is **not the default**:

| route | axioms |
|---|---|
| `two_pow_eq_zero` generator | `[propext, Quot.sound]` |
| `reduce_mod_char` | `[propext, Classical.choice, Quot.sound]` |

`Classical.choice` is not a meaningful trust difference — it is one of Lean's
three standard axioms and does not put the compiler in the TCB. But it fires
only on designs that use the modulus, so Booth rows would carry it and non-Booth
rows would not. That is exactly the "never publish a table whose rows quietly
have different trusted bases" case, and avoiding it was free.

Two incidental facts about `reduce_mod_char`, both found empirically:

- It does **not see through `abbrev`**. The identical goal passes as
  `(0 : ZMod (2^8))` and fails as `(0 : R)` when `R` is an `abbrev`. Generated
  files therefore use `local notation "R" => ZMod (2 ^ NN)`, which is parse-time
  expansion and behaves like writing the type out.
- It must **not** be applied to ordinary steps: it rewrites `-1` to `255`, after
  which `ring1` cannot match. Hence it is applied only to mod rules.

It also does not fire through an abstract `[CharP S (2^8)]` instance, so using
it forces `algebra` to be concrete rather than ring-generic. Cost of the
concrete ring: 251 -> 328 heartbeats per step (~30%).

### 5.4 Packaging: one theorem per rule is the better default *and* faster

`-lean-steps` emits each PAC rule as a standalone theorem with exactly the
premises it cites, assembled by a tactic-free application chain.

| design | `have` chain | `-lean-steps` | speedup |
|---|---:|---:|---:|
| 4-bit | 11s | 7s | 1.6x |
| 6-bit | 31s | 16s | 1.9x |
| 8-bit | 68s | 29s | 2.3x |

Faster despite producing a ~50% larger file, and the gap **widens with size**.
Cause is context: in the `have` chain every step elaborates against all 136
signals, all 128 gate hypotheses and every previously derived `have`. As
standalone theorems the same steps carry a mean of **5.8 signals and 3.2
premises** (8-bit; max 79 and 656).

It also makes the steps independent, which is the prerequisite for splitting
them across modules and checking them in parallel (plan week 6).

*Implementation note:* a standalone theorem must restate the conclusions it
cites, so the emitter keeps a table of live conclusions, freed on the deletion
rules exactly where AMulet frees its own. The vector rules only pass indices,
which is what makes the table necessary.

*Kept as default:* the `have` chain, so the comparison stays available. Given
the numbers, flipping the default to `-lean-steps` is defensible.

### 5.5 Deferred: σ-indexed signals

Intended alongside `-lean-steps`, and **not built**, because it turned out
`-lean-steps` does not need it — per-step signal sets are small (mean 5.8), so
named binders are fine. σ's cost is entirely in the *composition* layer: it
needs a concrete `σ : Nat -> Bool` built from the circuit, i.e. either a
literal->signal lookup table (whose per-node `rfl` reductions risk O(n^2)) or
the generic `denote`-based Lemma 1.

**Now built, for reflection only.** `Aig.sig` is that σ (9). It stays deferred
for replay, where the per-node reductions are exactly the cost that made it
unattractive in the first place.

---

## 6. Measurements — replay backend

Generation is free; elaboration is the whole cost. Reflective-backend numbers
are in 8; the two are not comparable row-for-row because they reach different
sizes (replay is measured to 8 bits, reflection to 48).

`sp-ar-rc-N`, `-p2`, `have` chain:

| bits | generation | Lean lines | elaboration |
|---:|---:|---:|---:|
| 4 | 14ms | 1064 | 11s |
| 6 | 7ms | 2704 | 31s |
| 8 | 8ms | 5096 | 68s |
| 10 | 12ms | 8242 | not run |
| 12 | 16ms | 12138 | not run |

Certificate granularity, `sp-ar-rc-4`:

| mode | Lean lines | elaboration |
|---|---:|---:|
| -p1 | 1390 | 29s |
| -p2 | 1062 | 12s |
| -p3 | 810 | 6s |

(`-p3` requires `set_option maxRecDepth`; the single NSS combination otherwise
blows simp's recursion limit. It is baked into the generated header.)

Packaging (`have` chain vs `-lean-steps`) is 5.4; where the time actually goes
is 7.

---

## 7. Where the time actually goes

Prompted by "can we prove our own `linear_combination` to speed this up?".
Measured on `sp-ar-rc-8`, `-p2`, `-lean-steps` (607 step theorems, 29s total).

| experiment | result |
|---|---|
| all tactic proofs replaced by `sorry` | **21s** |
| steps that plain `ring1` closes (no Boolean reduction needed) | **507 of 607** |
| `first \| ring1 \| bool_ring` fast path | **29s — no gain** |
| all `β` removed from statements (ring-valued binders), proofs `sorry` | **>240s — 14x worse** |

**72% of elaboration time is spent with no tactic work at all.** Parsing and
elaborating the *statements* dominates; the whole `linear_combination` +
`ring_nf` + `simp` + `ring1` machinery accounts for only ~8s of 29s.

Consequences:

1. **A custom normaliser has a 28% ceiling.** Even an infinitely fast
   replacement for `linear_combination` cannot do better, and only 1 step in 6
   needs the Boolean part at all. Not worth writing.
2. **The `β` encoding is not the overhead — it is load-bearing.** Replacing
   `β l18` (Bool binder, rigid head symbol) with a bare ring-typed variable made
   elaboration more than 14x slower. *Undiagnosed*, but it rules out "strip `β`
   to make statements cheaper", which was the obvious next idea.
3. **The dominant lever is total statement text, i.e. certificate granularity** —
   which is already an axis, and this retro-explains 6. `-p3` has the fewest
   steps and is the fastest (6s vs 12s vs 29s at 4-bit) even though each step is
   individually enormous.
4. **This is the argument for the reflective backend.** The 23,031 `β`
   applications in an 8-bit proof are elaborated as *terms*. Reflection parses
   them once into a `Poly` structure and replaces the whole tactic layer with a
   computation — it attacks the 72%, not the 28%. Whether kernel `decide` can
   carry that at scale is the open question, but the target is now quantified.

---

## 8. Reflective backend — attacking the 72%

Built in response to 9: if the certificate is a *string literal* it elaborates
in O(1) and the work becomes computation, so the 70% statement-elaboration cost
disappears rather than being optimised.

`-lean-reflect` emits the certificate in an all-integer whitespace-separated
format inside one string literal. `PacSat/Reflect.lean` tokenizes it,
parses it and checks it. Monomials are sorted deduped variable *lists*, so
`x^2 = x` is built into the representation rather than applied as a rewrite --
the same Boolean fact as 3, discharged structurally.

### The target must be the last step's conclusion

The first version scanned the environment for anything equal to the target
(`env.any`). Two things are wrong with that:

- **It is weaker than the multiplier statement.** A target that coincides with
  an *axiom* would pass without ever being derived. Still sound -- axioms vanish
  too -- but not "the specification follows from the gate constraints".
- **It was 97% of the runtime.** `polyEq` renormalises *both* sides, so the
  288-term target polynomial was being re-sorted once per environment entry:
  22,656 times at 32 bits.

Anchoring on the last step fixed both. Verified empirically that the target *is*
the last step's conclusion for every certificate AMulet emits -- 4/32-bit, Booth,
and all three granularities including `-p3`, whose proof is a single step.

32-bit checking went from **57s to 2s**.

### Results (`sp-ar-rc-N`, `-p2`)

| bits | certificate | reflective | replay `-lean-steps` | replay `have` chain |
|---:|---:|---:|---:|---:|
| 4  | 21 KB | **1s** | 7s | 11s |
| 8  | 111 KB | **1s** | 29s | 68s |
| 12 | 280 KB | **1s** | -- | -- |
| 16 | 523 KB | **1s** | -- | -- |
| 32 | 2.4 MB | **2s** | -- | -- |
| 48 | 5.6 MB | **3s** | -- | -- |

48-bit: 1,574,057 tokens, 26,881 axioms, 24,767 steps, checked in 3s. The replay
backend was already at 29s for *8* bits and scaling roughly quadratically, so
this is not a constant-factor win -- it is a different curve.

Certificate generation stays negligible: 174ms for 48-bit.

### Trust

`native_decide` puts the compiler in the trusted base:
`[propext, Classical.choice, Quot.sound, all_ok._native.native_decide.ax_1_1]`
-- the plan's **Config B**, versus Config A's `[propext, Quot.sound]`. (The
theorem was named `cert_ok` until 10 folded the circuit checks into it.)

**Config B' (kernel-only reflection) is no longer blocked -- see R4.** Kernel
`decide` used to fail in 172ms with `checkCert cert` not reducing at all. Three
definitions were responsible, and the third only became visible once the first
two were gone:

| definition | why the kernel would not unfold it |
|---|---|
| `String.splitOn`, in `tokenize` | well-founded recursion in core |
| `List.mergeSort`, in `normalize` | well-founded recursion in core |
| **`mergeAdd`** | *ours*: consuming from whichever side is behind is not structural on either argument, so Lean compiled it by well-founded recursion without comment |

`mergeAdd` is the lesson. The header of `Reflect.lean` claimed everything in the
file was structurally recursive, and it was not; nothing in the build says so,
because auto-derived well-founded recursion is silent. The check that does say
so is a scan of the environment for definitions whose value mentions
`WellFounded.fix`, which is worth re-running after any edit to the checker:

```lean
run_cmd do
  let env ← getEnv
  for (n, ci) in env.constants.toList do
    if (`PacSat).isPrefixOf n then
      if let .defnInfo d := ci then
        if (d.value.find? fun e => e.isConstOf ``WellFounded.fix).isSome then
          logInfo m!"{n}"
```

All three are now carried on fuel. The design point that made the soundness
proof cheap is the **choice of out-of-fuel case**: `mergeBy` and `mergeAddFuel`
return `as ++ bs`, `msortFuel` returns its input. Each is a permutation of, and
has the same `evalPoly` as, what a completed run would return, so
`mergeBy_perm`, `msortFuel_perm` and `evalPoly_mergeAddFuel` hold for *every*
fuel value and no lemma ever has to argue that the fuel supplied is sufficient.
Returning `[]` instead would have forced a fuel-adequacy invariant through the
whole proof. Fuel adequacy is still true -- one element is consumed per step, so
`a.length + b.length` and `l.length` are ample -- but it is now needed only for
the checker to *accept*, never for it to be sound.

The rewrite is behaviour-preserving, checked rather than argued: the new
tokenizer is token-identical to `splitOn`+`toInt?` on every benchmark
certificate, and the fuelled merge sort agrees with `List.mergeSort` on every
polynomial appearing in the rg_p3/r4/rb4/r8 certificates.

### Validation

The checker is not vacuous:

| input | result |
|---|---|
| 8-bit, 48-bit certificates | `true` |
| Booth 4-bit (exercises the modulus axiom) | `true` |
| `-p1` and `-p3` certificates | `true` |
| one coefficient altered mid-proof (token 19,448 of 38,897) | `false` |
| 8-bit with a coefficient altered globally (two variants) | `false` |
| empty certificate | `false` |

The mid-proof tamper is the one that matters: it confirms every step is really
checked, rather than the result following from the last-step comparison alone.

A first version accepted the empty certificate, because uninstalled environment
slots defaulted to the zero polynomial and an unparsed target is also zero.
Sound (0 is in every ideal) but permissive enough to hide a broken pipeline;
slots are now `Option` and citing an unestablished index is a hard failure.

### Soundness — proved

`PacSat/ReflectSound.lean`, 372 lines, no `sorry`:

```lean
theorem checkCert_sound (h : Idem σ) (cert : String)
    (hax : ∀ i p, (i, p) ∈ certAxioms cert → evalPoly σ p = 0)
    (hchk : checkCert cert = true) :
    evalPoly σ (certTarget cert) = 0
```

`#print axioms checkCert_sound` reports `[propext, Classical.choice, Quot.sound]`.

The structure is exactly the informal argument:

| step | lemma |
|---|---|
| normalisation preserves value | `evalPoly_normalize` |
| polynomial ops are ring ops on values | `evalPoly_mergeAdd`, `evalPoly_polyMul` |
| a checked step's conclusion vanishes | `evalCombo_sound` |
| the invariant survives every step | `checkSteps_sound`, `checkSteps_concl` |
| the target is the last conclusion | `checkCert`'s last-step anchor |

**Where Booleanness enters, exactly once.** `sortMono` dedupes, so `normalize`
preserves evaluation only for valuations satisfying `Idem σ : ∀ v, σ v * σ v = σ v`.
That is the `x^2 = x` of 3, discharged structurally instead of by rewriting; for
`σ v = β (signal v)` it is `beta_mul_self`. Every lemma downstream of
`evalMono_sortMono` carries the hypothesis, and nothing else needs it.

**One lemma the informal argument hides.** `mergeAdd` merges two head terms only
when neither monomial precedes the other, and to combine their coefficients it
must know the monomials are *equal*. That needs antisymmetry of the monomial
order (`monLt_eq_of_not_lt`), which is not mentioned in the sketch and is a
genuine proof obligation.

### What remains

Nothing on this path. The encoding half is 9, the join is 10, and the lift to a
multiplier statement is 11; the generated `is_multiplier_bv` is end-to-end for
the emitted circuit -- and, since 18, so is `is_multiplier_bv_read`, tied to
the file itself rather than to the emitted circuit's transcription of it.

---

## 9. Encoding layer — Lemma 1, generically

Layer 2 used to be unrolled by the emitter: one `def n<k>` per AIG node and one
`gate_<k>` lemma to match — 194 of each for a 4-bit design. The correspondence
between node `k` and its polynomial was an emitter convention that Lean
type-checked but never *stated*, which is what made the positional join (4) the
weakest seam in the design.

`PacSat/Aig.lean` and `PacSat/Encode.lean` replace that with one data
type and one theorem, on the reflective path.

| layer | before | now |
|---|---|---|
| AIG | 194 emitted `def n<k>` | `def circuit : Aig := parseAig aigData` — one string |
| encoding | 194 emitted lemmas | `deriveAxioms_vanish`, one theorem |
| valuation | 136 `Bool` binders | one `Aig.sig c i : Nat -> Bool` |

### `denote` is total; well-formedness is a separate, decidable check

The obvious design makes the AIGER ordering invariant a *precondition* of the
semantics and defines `denote` by well-founded recursion under it. That does not
work: the invariant is a property of the array contents, which the termination
argument cannot see.

Instead each child recursion is **guarded**:

```lean
| some rr => (if h0 : rr.1 < l then denote c i rr.1 else false) &&
             (if h1 : rr.2 < l then denote c i rr.2 else false)
```

so `denote` terminates for *any* `Aig` — a forward reference reads as `false` —
and the ordering invariant is needed only to *unfold* it (`denote_and`). The
invariant then becomes `Aig.wf`, a `Bool`, discharged on the emitted data by
`decide` (small) or `native_decide` (at scale). It is checked, not assumed.

**`Array.all` does not reduce in the kernel.** The first version of `wf` used
`c.outputs.all (· < 2 * c.M)` and `decide` got stuck on it, while the
`List.range … |>.all` conjunct beside it reduced fine. Both conjuncts now use
the `List.range` form. This is a smaller instance of the same obstacle as R4,
and worth knowing before writing any more kernel-facing code.

### The theorem

```lean
theorem deriveAxioms_vanish (c : Aig) (hc : c.wf = true) (i : Nat -> Bool)
    (hmod : (2 : S) ^ c.ninputs = 0) :
    ∀ n p, (n, p) ∈ deriveAxioms c -> evalPoly (βsig (S := S) c i) p = 0
```

One theorem, every node of every circuit. `hmod` is `two_pow_eq_zero` at
`S = ZMod (2 ^ NN)`; keeping it a hypothesis rather than fixing the ring means
the encoding layer does not care which of 5.2's two quotients the caller picks.

`spec_vanishes` (10) composes it with `checkCert_sound`.

Axiom base `[propext, Classical.choice, Quot.sound]`, no `sorry`.
`Classical.choice` enters through `denote`'s well-founded recursion, so it is
not avoidable here — but it costs nothing, because `checkCert_sound` already
carries it and the reflective path is on `native_decide` regardless. It would
matter if this layer were ever reused by the replay backend, which is
`[propext, Quot.sound]`.

### The index scheme, which is where this could silently be wrong

`gate.cpp:490` sets `idx = 2 + i - NN`, and `lean_sig_idx` indexes signals by
AIGER literal (`2*v`) except outputs, which get `2*M + j` because their AMulet
`num` is `<= 0`. `deriveAxioms` reproduces both: index `1` is the modulus
generator `2^NN`, `k+2` is AND node `k`, `ands.size + 2 + j` is output `j`.
Nothing checks this by construction — hence the validation below and the
`#guard`s on a three-node AIG in `Encode.lean`.

### Validated, and not vacuous

`deriveAxioms circuit` was compared against `certAxioms cert` — same index, and
`polyEq`-equal polynomial — for every axiom of every certificate:

| design | AND nodes | axioms | `-p1` | `-p2` | `-p3` |
|---|---|---|---|---|---|
| `sp-ar-rc-4` | 120 | 129 | ok | ok | ok |
| `bp-ar-rc-4` (Booth) | 185 | 194 | ok | ok | ok |
| `sp-wt-rc-8` | 648 | 665 | ok | ok | ok |
| `bp-ar-rc-8` (Booth) | 707 | 724 | ok | ok | ok |
| `sp-cn-rc-16` | 2,776 | 2,809 | ok | ok | ok |
| `sp-ar-rc-32` | 11,712 | 11,777 | | ok | |
| `sp-ar-rc-48` | 26,784 | 26,881 | | ok | |

Counts agree exactly on both sides in every row, so nothing is being skipped.

Two negative controls, because a check that cannot fail proves nothing:

- one literal changed in 1 of 120 AND nodes (`97` -> `95`) — match returns
  `false`;
- one AND node made to reference a later literal — `circuit_wf` reports
  `native_decide evaluated that the proposition is false`.

### Cost, at 48 bits

| file | time |
|---|---|
| certificate only (before R3) | 3.28s |
| + AIG data + `circuit_wf` | 3.88s |
| + axiom match, array-indexed | 4.72s |
| + axiom match, `List.find?` | 27.4s |

Carrying the AIG and checking it well formed costs **0.6s at 48 bits**, ~18%.

That last row is worth keeping. The naive matching loop — `List.find?` over the
derived axioms for each certificate axiom — is 8x the cost of the entire rest of
the file, because it is O(n^2) in 26,881 axioms. R3's note about array indexing
was a prediction; this is the measurement.

### What R3 does not do

**The replay path is unchanged.** Reworking it to go through `denote` would
require every `algebra` hypothesis to be phrased via `Aig.sig` and every gate
hypothesis discharged by `denote_and`, i.e. per-node tactic work to reduce the
array lookups — almost certainly slower than the current
`simp only [n<k>, …]; ring`, on the backend that caps at 8 bits and exists to be
the paper's baseline. Its 194 emitted lemmas and positional join stand, and
5.5's σ-indexed variant stays deferred *for replay*. On the reflective path,
which is the one that reaches 48 bits, both are gone.

---

## 10. Joining the halves — the end-to-end reflective theorem

8 proves the checker sound assuming its axioms vanish. 9 proves the AIG's
polynomials vanish. Nothing said those were the *same* polynomials, so the
48-bit result was a statement about a string, not about a circuit. This closes
that.

### One Boolean, one `native_decide`

```lean
def checkAll (c : Aig) (cert : String) (n : Nat) : Bool :=
  (c.ninputs == n) && c.wf &&
    polysMatch (deriveAxioms c) (certAxioms cert) && checkCert cert
```

Four checks, one evaluation: the input count (which pins the coefficient ring),
the AIGER ordering invariant, that the certificate's axioms are the ones the AIG
derives, and the replay itself. `Aig.wf` moved in here from its own theorem —
the generated file went from two `native_decide` calls to one.

```lean
theorem spec_vanishes (c : Aig) (i : Nat → Bool) (cert : String) (n : Nat)
    (hmod : (2 : S) ^ n = 0) (hall : checkAll c cert n = true) :
    evalPoly (βsig (S := S) c i) (certTarget cert) = 0
```

Two hypotheses: one decidable check on data, one fact about the coefficient
ring. Everything else is proved.

### `polysMatch` assumes the order, deliberately

The comparison is single-pass and position-by-position:

```lean
def polysMatch : List (Nat × Poly) → List (Nat × Poly) → Bool
  | [], [] => true
  | (n1, p1) :: as, (n2, p2) :: bs => n1 == n2 && polyEq p2 p1 && polysMatch as bs
  | _, _ => false
```

The two lists *are* in the same order — `deriveAxioms` follows
`gen_gate_constraint`'s loop — but that is an emitter property, not a theorem.
The failure mode is benign: a reordering makes `checkAll` return `false` and the
generated proof stops compiling. It cannot make an unsound proof compile.

This is also why it beats the array-indexed version measured in 9: no indexing
at all, single pass, and the proof is a plain two-list induction with no
`Array`/`List` conversion.

**Index equality is checked but not used.** `checkCert_sound`'s `hax` needs only
that each certificate axiom *vanishes*, which follows from the polynomial alone.
`n1 == n2` is in there to catch emitter drift, and the soundness proof ignores
it — worth knowing before someone "simplifies" it away and is surprised that
nothing breaks.

### Results

Every design end-to-end, `-p2`, wall clock for the whole generated file:

| design | inputs | AND nodes | time |
|---|---:|---:|---:|
| `sp-ar-rc-4` | 8 | 120 | 1.5s |
| `bp-ar-rc-4` (Booth) | 8 | 185 | 1.6s |
| `sp-wt-rc-8` | 16 | 648 | 1.4s |
| `bp-ar-rc-8` (Booth) | 16 | 707 | 1.4s |
| `sp-cn-rc-16` | 32 | 2,776 | 5.3s |
| `sp-ar-rc-32` | 64 | 11,712 | 2.8s |
| `sp-ar-rc-48` | 96 | 26,784 | 4.7s |

All report
`spec_holds depends on axioms: [propext, Classical.choice, Quot.sound, all_ok._native.native_decide.ax_1_1]`.

Against the 3.28s baseline of 9 (certificate only, no circuit), the whole
circuit connection costs **1.4s at 48 bits**, ~44%.

`sp-cn-rc-16` is slower than designs four times its size; its `-p2` certificate
is disproportionately large. Not investigated — it is a certificate-size effect,
not a scaling one.

### Negative controls

The check is now load-bearing, so it matters that it can fail. All three break
the *proof*, not merely the check:

| perturbation | result |
|---|---|
| one literal changed in 1 of 120 AND nodes | `native_decide evaluated … is false` |
| declared input count 6 instead of 8 | `native_decide evaluated … is false` |
| one certificate token incremented | `native_decide evaluated … is false` |

### What this does and does not say

It says: for every input assignment `i`, the specification polynomial the
certificate targets vanishes at the valuation `circuit` induces on `i`.

It does not say the circuit multiplies. That needs the specification polynomial
related to `BitVec` multiplication — R2, unchanged and now the only thing
between here and the headline theorem.

---

## 11. The `BitVec` bridge — "the circuit multiplies"

10 ends at *a polynomial vanishes*. Three things stand between that and a
multiplier statement, and `PacSat/Spec.lean` closes all three.

### 1. The target is opaque data

`certTarget cert` is whatever the certificate says. It is pinned to a known
polynomial by one more decidable check, in the same style as the axiom match:

```lean
def checkSpec (c : Aig) (cert : String) (n : Nat) : Bool :=
  checkAll c cert n && layoutOk c && polyEq (certTarget cert) (specPoly c)
```

`specPoly` is built in **Horner form**, not as the flat weighted sum `nss.cpp`
emits. It does not have to match syntactically — `polyEq` normalises — and
Horner form is what makes step 3 an induction rather than a case split.

### 2. The identity is modular

`spec_vanishes` gives `A*B = O` in `ZMod (2^NN)`. Lifting to `Nat` is the range
argument 2.4 promised: `bitsVal_lt` gives `O < 2^NN` from the output width, and
`A < 2^|a|`, `B < 2^|b|` with `|a| + |b| = NN` gives `A*B < 2^NN`. Then
`ZMod.natCast_eq_natCast_iff` and `Nat.ModEq.eq_of_lt_of_lt`. Both existed under
the names the earlier analysis guessed.

The widths come from `layoutOk`, whose first three conjuncts are load-bearing
for exactly this: `|a| = |b|`, `2|a| = NN`, `|outputs| = NN`.

### 3. Weighted sums have to become bit vectors

`BitVec.ofBoolListLE` recurses by `concat`, and `toNat_concat` is
`toNat (concat x b) = 2 * x.toNat + b.toNat` — the same Horner step as
`bitsVal`. So the bridge is one induction, linear in the width:

```lean
theorem toNat_ofBoolListLE_map (f : Nat → Bool) (idx : List Nat) :
    (BitVec.ofBoolListLE (idx.map f)).toNat = bitsVal f idx
```

There is no `toNat = Σ 2^i · bit` lemma in core or Mathlib, and none is needed.
The naive route — case-splitting per bit — is `2^n` and dies around 16 bits.

Stating the result with `.toNat` on all three bit vectors means their widths are
those of the index lists, so **no casts appear anywhere**.

### The theorem

```lean
theorem is_multiplier (c : Aig) (cert : String) (n : Nat)
    (hchk : checkSpec c cert n = true) (i : Nat → Bool) :
    outVal c i = aVal c i * bVal c i
```

and its bit vector form, which is what a generated file exports:

```lean
theorem is_multiplier_bv (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx circuit).map (circuit.sig i))).toNat
      = (BitVec.ofBoolListLE (circuit.aBits.toList.map (circuit.sig i))).toNat
        * (BitVec.ofBoolListLE (circuit.bBits.toList.map (circuit.sig i))).toNat
```

For every input assignment, the output word is the product of the two operands.
Still one `native_decide`.

### The operand layout has to be carried across

AIGER does not record which inputs form which operand; AMulet works it out
(`a0`/`ainc`, `b0`/`binc` in `aig.h`) precisely because AOKI benchmarks
interleave them. So `Aig` gained `aBits`/`bBits`, emitted explicitly rather than
as a stride — 2n extra integers, and it removes a whole class of index
arithmetic from the Lean side.

This is the first place operand *structure* matters. Everything up to 10 went
through signal indices and was indifferent to it.

### Results

| design | inputs | AND nodes | `is_multiplier_bv` | time |
|---|---:|---:|---|---:|
| `sp-ar-rc-4` | 8 | 120 | proved | 1.4s |
| `bp-ar-rc-4` (Booth) | 8 | 185 | proved | 1.4s |
| `sp-wt-rc-8` | 16 | 648 | proved | 1.6s |
| `bp-ar-rc-8` (Booth) | 16 | 707 | proved | 2.5s |
| `sp-cn-rc-16` | 32 | 2,776 | proved | 9.9s |
| `sp-ar-rc-32` | 64 | 11,712 | proved | 5.8s |
| `bp-ar-rc-32` (Booth) | 64 | 9,911 | proved | 3.2s |
| `sp-ar-rc-48` | 96 | 26,784 | proved | 5.8s |

Minimum of three runs. **This machine has ~2x run-to-run variance** on these
files -- the same file has measured 5.7s and 10.7s minutes apart -- so single
measurements are not trustworthy and none of these should go in a paper without
being redone on a quiet machine.

Axiom base uniform:
`[propext, Classical.choice, Quot.sound, all_ok._native.native_decide.ax_1_1]`.

The Booth rows matter. On `sp-ar-rc` the modulus is unused and the identity
holds over `Z`, so a wrong range argument would pass; on `bp-ar-rc` it does not
(5.3), and 32-bit Booth exercises it at scale.

Against 10's 4.7s at 48 bits, pinning the specification and proving the product
costs **1.8s**.

### Negative controls

| perturbation | result |
|---|---|
| two of operand A's bit indices swapped | proof fails |
| an operand bit pointing at an internal literal, not an input | proof fails |
| operands A and B exchanged wholesale | **still proves** |
| a signed design (`2c-sp-ar-rc-4 -signed`) | proof fails |

The last is the one that matters for R5: `-signed` is not yet supported, and the
generated proof refuses to compile rather than quietly proving the unsigned
statement about a signed circuit.

The third is correct, not a hole: multiplication commutes, so `out = a*b` and
`out = b*a` are both true statements about the circuit. Nothing in the theorem
distinguishes the operands, and nothing should.

### What is still trusted

`aigData` — the AIG and the output literals — was written by the C++ emitter
and taken on faith; 18 closes that, tying `circuit` (or `original`, on designs
that substitute) to the input file's own bytes with a `native_decide`. The
operand layout does not come from the file — AIGER does not record which
inputs form which operand — so it is still carried across as data. `layoutOk`
narrows that: the operand bits must be the input literals, each used exactly
once. It cannot catch a permutation *within* an operand that the certificate
happens to agree with, which is why the negative controls above matter.

---

## 12. Signed multipliers

`-signed` negates the MSB coefficient of each operand and of the output
(`nss.cpp:24-42`). Nothing else changes: the gate constraints, the axiom match
and the replay are bit-for-bit the same, so only the specification layer needed
a signed variant.

### In Horner form it is a change at one end

```lean
def bitsValS (f : Nat → Bool) : List Nat → Int
  | []      => 0
  | [x]     => -(if f x then 1 else 0)      -- the sign bit
  | x :: xs => (if f x then 1 else 0) + 2 * bitsValS f xs
```

`wvalS`, `wpolyS` and `specPolyS` follow the same three-case shape. This is why
11 built everything in Horner form rather than as flat weighted sums: the signed
variant is one extra base case, not a reindexing.

### The range argument becomes two-sided

Unsigned needed `A*B < 2^NN` and `O < 2^NN`. Signed needs both sides inside an
interval of length `2^NN`:

- `|A| ≤ 2^(p)` and `|B| ≤ 2^(p)` where each operand is `p+1` bits, so
  `|A*B| ≤ 2^(2p)`;
- `|O| ≤ 2^(2p+1)`;
- `2^(2p) + 2^(2p+1) = 3·2^(2p) < 4·2^(2p) = 2^NN`.

`ZMod.intCast_eq_intCast_iff_dvd_sub` gives `2^NN ∣ (O - A*B)`, and
`Int.eq_zero_of_abs_lt_dvd` finishes. Both exist; the `Int`-side lemma R5
flagged as *unverified* is `Int.eq_zero_of_abs_lt_dvd`.

The bounds are stated for `length = k + 1`, not `2 ^ (length - 1)`. Truncated
subtraction in an exponent makes every later step worse.

### `toInt` is `toNat` plus one correction

`BitVec.toInt_eq_msb_cond` gives `toInt = if msb then toNat - 2^w else toNat`,
and `msb_eq_getLsbD_last` plus `getLsbD_ofBoolListLE` make the msb of an
`ofBoolListLE` the last element of the list. So the signed bridge is the
unsigned one plus `bitsValS f l = bitsVal f l - (if last then 2^|l| else 0)`.

`checkSpecS` also requires `0 < aBits.size` — a zero-width number has no sign
bit — and `checkSpecS_ne_nil` derives the three nonemptiness side conditions
from it, so the generated file passes no extra proofs.

### Results

| design | inputs | AND nodes | `is_multiplier_bv` | time |
|---|---:|---:|---|---:|
| `2c-sp-ar-rc-4` | 8 | 122 | proved | 1.4s |
| `2c-bp-ar-rc-4` (Booth) | 8 | 138 | proved | 1.4s |
| `2c-sp-ar-rc-8` | 16 | 626 | proved | 1.5s |
| `2c-bp-ar-rc-8` (Booth) | 16 | 587 | proved | 1.5s |
| `2c-sp-ar-rc-16` | 32 | 2,786 | proved | 1.8s |
| `2c-sp-ar-rc-32` | 64 | 11,714 | proved | 3.3s |
| `2c-sp-ar-rc-48` | 96 | 26,786 | proved | 5.7s |
| `2c-bp-ar-rc-64` (Booth) | 128 | 37,127 | proved | 8.4s |

Minimum of three runs; the variance caveat in 11 applies.

**Signed costs the same as unsigned** at the same size (48-bit: 5.7s vs 5.8s),
which is what the structure predicts -- only the target polynomial differs, and
the replay and axiom match dominate.

`2c-bp-ar-rc-64` is the largest design proved so far: 128 inputs, 37,127 AND
nodes, signed Booth recoding, 9.2 MB of generated Lean, 8.4s.

### Two traps that produced false results

Both were caught, but only because the numbers looked wrong.

**`lake env lean` does not rebuild dependencies.** `Spec.olean` was five hours
stale while `Spec.lean` had the signed definitions. Every signed file elaborated
against an olean with no `checkSpecS` in it.

**A failed theorem still prints a `#print axioms` line.** When elaboration
fails, Lean admits the declaration with `sorryAx`, so
`#print axioms is_multiplier_bv` still printed `depends on axioms: [...]` and a
grep for that string reported PROVED. The tell was the timing: the "signed"
files ran 4x *faster* than unsigned ones of the same size, because
`native_decide` was never reached.

The check must be for the **exact expected axiom set**, and must reject
`sorryAx` explicitly:

```bash
out=$(lake env lean "$f" 2>&1 | tr '\n' ' ' | tr -s ' ')
echo "$out" | grep -q sorryAx && echo BOGUS
echo "$out" | grep -q "depends on axioms: \[propext, Classical.choice, Quot.sound, all_ok._native"
```

The `tr` is load-bearing: Lean wraps long axiom lists across lines, so a
single-line grep silently fails.

---

## 13. AIG to polynomials, built like AIG to CNF

`Std/Sat/AIG/CNF.lean` is the encoding `bv_decide` uses to get from an AIG to
CNF. `PacSat/AigPoly.lean` is the same architecture with polynomials as the
destination.

**CNF and polynomials are siblings, not stages.** Routing polynomials *through*
CNF would introduce Tseitin variables and destroy the algebra, which is the
entire content. What transfers is the shape of the construction.

### The four layers, mapped

| `Std.Sat.AIG.CNF` | `PacSat.AigPoly` |
|---|---|
| `Decl.falseToCNF` / `atomToCNF` / `gateToCNF` | `Decl.falseToPoly` / `atomToPoly` / `gateToPoly` |
| `falseToCNF_eval` etc., by `cases <;> decide` | `evalPoly_falseToPoly` etc., by `simp`/`ring` |
| `cnfSatAssignment` | `aigAssign` / `βaig` |
| `satAssignment_inl` / `_inr` | `βaig_atom` / `βaig_node` |
| `State.Inv cnf := ∀ assign1, cnf.Sat (cnfSatAssignment ..)` | `Inv aig assign ps := ∀ p ∈ ps, evalPoly (βaig ..) p = 0` |
| `Inv_nil`, `Inv_append`, `Inv_falseToCNF`, `Inv_atomToCNF`, `Inv_gateToCNF` | the same five |
| `toCNF.go` (recursive, cached) | `toPoly` (fold over `List.range decls.size`) |
| `toCNF.go` restricted to an `Entrypoint` cone | `toPolyFrom` (reverse sweep + `filter`) |
| the final unit clause asserting the entry node | `assertPoly` |
| `gateToCNF_eval` characterising that clause | `evalPoly_assertPoly` |
| `toCNF_equisat` | `toPoly_vanishes` |

The atom namespace shift is kept verbatim: node `i` is polynomial variable `i`,
atom `a` is variable `a + decls.size`, so node and atom variables cannot
collide. That is `toCNF`'s `mixAssigns` trick, and it costs five lines here too.

### Two things get simpler, one gets harder

**No cache, no marking.** `toCNF`'s marks do two jobs at once: they bound the
walk to the entry node's cone, and they stop a shared node being encoded twice.
`Cache`, `Cache.Inv`, `Cache.IsExtensionBy`, `State.IsExtensionBy` and their
transitivity lemmas -- lines 153-355 and 435-464 of `CNF.lean`'s 633 -- are what
it costs to carry both jobs through a recursion while keeping the invariant true
at every step.

Splitting the two jobs apart removes all of it. Reachability is a single reverse
sweep (`reachable`), because `IsDAG` puts every fanin at a smaller index than
its gate; de-duplication is then free, because the emit step is a `filter` over
indices rather than a recursion, so no index can be visited twice. `toPolyFrom`
is the result and is the exact analogue of what `toCNF` walks.

**The invariant does not need to be carried.** `toCNF`'s `State` bundles the
CNF with its invariant so that the cached recursion maintains it step by step.
Here each node's constraint vanishes *on its own* -- `Inv_declToPoly` -- so the
invariant is a property of the finished list, and restricting that list cannot
break it. `toPolyFrom_vanishes` is four lines and never mentions reachability.
This is the one place the polynomial setting is genuinely easier than the CNF
one, and it is worth stating in the paper rather than leaving as an absence.

**One direction, not an iff.** `toCNF_equisat` has to reflect satisfiability
back; a vanishing polynomial only ever needs the forward direction.

**The invariant is not Boolean.** Theirs is a `Bool` equation closable by
`decide` over at most 32 cases. Ours lives in a `CommRing` and needs `Idem` --
the Booleanness of circuit signals -- because that is what makes
`evalPoly_polyMul` apply. This is the same `Idem` that 9 introduced, arriving in
the same place for the same reason.

### `denote_idx_*` came for free

The three unfolding lemmas `denote_idx_false` / `denote_idx_atom` /
`denote_idx_gate` are already proved in `Std/Sat/AIG/Lemmas.lean`. They are
exactly what `Aig.denote_and` (9) had to establish by hand, and they are the
reason the `Inv_*` lemmas here are four lines each.

`AIG.IsDAG` also replaces `Aig.wf`'s ordering conjunct, and it is *bundled into
the structure* rather than checked -- an `AIG` cannot be constructed without it.

### Smoke test

`demoAig` is built with `bv_decide`'s own `AIG.empty`, `mkAtom`, `mkGate` and
`Ref.not`, giving `x = a ∧ ¬b`:

```lean
#guard toPoly demoAig
  == [ [(1, [0])]                              -- node 0: x_0 = 0
     , [(1, [1]), (-1, [4])]                   -- node 1: x_1 = a
     , [(1, [2]), (-1, [5])]                   -- node 2: x_2 = b
     , [(-1, [3]), (1, [1]), (-1, [1, 2])] ]   -- node 3: -x_3 + x_1(1 - x_2)
```

This passes, so the encoding is checked against an AIG their constructors built,
not one shaped to fit.

### The correspondence, end to end

`assertPoly` is where the two pipelines diverge, and the shape of the divergence
is the paper's claim:

| | `bv_decide` | PacSat |
|---|---|---|
| source | `Std.Sat.AIG` | the same |
| encoding | `toCNF` -- Tseitin clauses | `toPoly` -- gate polynomials |
| what is asserted | entry node is true (a unit clause) | the specification polynomial |
| external tool | CaDiCaL | AMulet |
| certificate | LRAT refutation | PAC/LPAC derivation |
| checked in Lean by | the LRAT checker | `checkCert` (8) |
| soundness theorem | `toCNF_equisat` + LRAT soundness | `toPoly_vanishes` + `checkCert_sound` |

Both columns of this table are now realised in this project, though not from a
common `Std.Sat.AIG`: the LRAT column is §15, where `LRAT.check` and its
soundness theorem are reused as they stand, and the PAC column is 8-12. The two
run on the same *circuits* and their results compose (§15); what they do not yet
share is the AIG *type*, which is R9.

The two encodings are *siblings*, not stages: both consume the same AIG, and
each is complete for its own solver. Composing them -- proving one circuit
partly by SAT and partly by algebra -- is R8, and needs nothing from this table
except that both columns start in the same place.

### Validated on real multiplier AIGs

`AigStd.lean` converts this project's `Aig` into a `Std.Sat.AIG` so that
`toPoly` can be run on actual designs rather than only on `demoAig`. The layout
puts **decls index = AIGER variable index**, which makes AIGER's literal
encoding coincide with `Fanin` exactly (`Fanin.mk gate invert` is `2v + inv`),
so a fanin is `AIG.Fanin.ofRaw` of the literal with no arithmetic.

`toStdDecls_isDag` derives `AIG.IsDAG` from `Aig.wf` -- the ordering invariant
this project already checks is literally the one `Std.Sat.AIG` demands. `Cache`
is free (`Cache.empty` is generic in `decls`), `hzero` and `hconst` are `simp`.

`toPolyAgrees` then checks, node by node, that `toPoly`'s polynomial relabelled
into AIGER literals equals the one `deriveAxioms` produces:

| design | AND nodes | | time |
|---|---:|---|---:|
| `sp-ar-rc-4` | 120 | agrees | 1.7s |
| `bp-ar-rc-4` (Booth) | 185 | agrees | 1.3s |
| `sp-wt-rc-8` | 648 | agrees | 1.4s |
| `2c-sp-ar-rc-8` (signed) | 626 | agrees | 1.4s |
| `2c-bp-ar-rc-8` (signed Booth) | 587 | agrees | 1.4s |
| `sp-cn-rc-16` | 2,776 | agrees | 1.6s |
| `sp-ar-rc-32` | 11,712 | agrees | 2.0s |
| `sp-ar-rc-48` | 26,784 | agrees | 2.2s |

Since `deriveAxioms` was itself checked against AMulet's certificate axioms on
15 configurations (9), this chains: **AMulet's axioms = `deriveAxioms` =
`toPoly`, relabelled.** `toPoly` produces the polynomials a real multiplier
proof needs, not merely well-typed ones.

**The atom collapse, confirmed.** 13 predicted that under the relabelling an
atom's constraint `x_i - x_(a+size)` degenerates to `0 = 0`. Measured on
`sp-ar-rc-4`: an atom polynomial has 2 terms before relabelling and 0 after,
while a gate polynomial still has 2 after. So the collapse is real and the
relabelling is not simply erasing everything.

**Negative controls.** `toPolyAgrees` compares two functions of the *same* data,
so perturbing the AIG changes both sides and proves nothing. What does test it:

| control | result |
|---|---|
| node `k` against derived polynomial `k+1` | `false` |
| relabelling to odd literals instead of even | `false` |

### What is not yet connected

`toPoly` is a **parallel** encoding: it is validated against the pipeline, not
used by it. The AMulet pipeline (9-12) still runs on this project's own `Aig`
type and `deriveAxioms`. That is deliberate -- the claim being made is that the
same *step* exists for polynomials that `bv_decide` has for CNF, and that claim
does not need adoption. Were adoption wanted, it would need:

1. **AIGER to `Std.Sat.AIG`** -- R6 (18) already reads the file into this
   project's `Aig`; this step is converting *that* rather than reparsing.
   Constructing a `Std.Sat.AIG` requires discharging `IsDAG`, `hzero` and
   `hconst`; the cache is free (`Cache.WF.empty` holds for any `decls`).
2. **A decision about atom constraints.** `toPoly` emits `x_i - x_a = 0` for
   every atom node, faithfully mirroring `atomToCNF`. AMulet emits no constraint
   for inputs at all, so the two axiom lists differ by `NN` entries and
   `polysMatch` (10), which is positional, would reject them. Either drop atom
   constraints when matching, or number atom nodes by their atom variable so the
   constraint degenerates to `0 = 0`.

Neither is hard, but until they are done this is a second encoding sitting
beside the first, not a replacement.

---

## 14. The SAT half — adder substitution inside AMulet

R8's first half is done on the AMulet side: the SAT equivalence check now runs
inside the tool, so a `cl`/`ks`/`bk`/`lf` multiplier is one command instead of
three. CaDiCaL 2.2 is linked as a library (`libcadical.a`, the C++
`CaDiCaL::Solver` API); no solver binary is spawned and no CNF file is written.

```
amulet -substitute in.aig miter.cnf rewritten.aig     amulet -substitute -verify  in.aig
cadical miter.cnf                    # UNSAT     ->   amulet -substitute -certify in.aig \
amulet -verify rewritten.aig                                p.polys p.proof p.spec
```

### What the pieces are

| file | what it does |
|---|---|
| `src/sat.cpp` | `solve_miter()` / `solve_composed()` — CaDiCaL wrapper, returns 10/20/0; with `trace`, also an LRAT refutation in `lrat_proof` |
| `src/substitution.cpp` | `encode_miter_cnf(CnfSink&)` — the miter's CNF encoding, once |
| `src/substitution_engine.cpp` | `substitute_and_check()` — identify, miter, solve, rewrite |
| `src/parser.cpp` | `reparse_rewritten()` — hand the rewritten AIG to the verify phase |
| `src/compose.cpp` | `compute_alignment()` / `encode_composed_cnf()` — the certified path's formula (§15) |
| `src/lean.cpp` | writes `origData` / `alignData` / `compCert` and the theorems (§15) |
| `lean/PacSat/Sat.lean` | the Lean side: `composedCnf`, `transferOk`, `is_multiplier_bv_original` (§15) |

The one design decision worth recording is the **`CnfSink`**. `miter_to_file`
used to be the only place that knew how the miter becomes CNF, and it wrote
`fprintf`s directly. Splitting the *encoding* from the *destination* — a
`FileCnfSink` for `-substitute`, a `SolverCnfSink` for the integrated path —
means the solver sees byte-for-byte the clauses that `-substitute` writes out.
That is what makes "the integrated check means the same thing as the external
one" a fact rather than a hope, and it is verifiable with `cmp`.

The second decision is that the rewritten AIG is handed over **in memory**:
`adopt_rewritten_as_model()` swaps the aiger object, then the existing
`init_aiger_with_checks()` recomputes `M`, `NN` and the input order. This is
literally the code path the two-step flow takes when it re-reads `rw.aig` from
disk, which is why the verification phase cannot tell the difference.

### Fallbacks

Two cases discard the substitution and verify the *original* AIG, which is
always sound:

- no final stage adder identified — this is what `rc` benchmarks do, so
  `-substitute -verify` is a safe superset of `-verify`;
- **miter satisfiable** — the identified adder is not equivalent to its
  ripple-carry replacement, so the rewrite must not be used.

### Validation

Against the three-step flow, on the AOKI benchmarks. `old`/`new` are exit codes;
recall **exit 1 means CORRECT**.

- **Encoding is byte-neutral.** `-substitute` under the old and new binaries
  produces identical `.cnf` and `.aig` files on all 7 designs tried (`cmp`).
- **Verdicts agree on 24 designs**: `sp-{ar,ba,bd,ct,wt,dt}-{cl,ks,bk,lf}-{8,16}`
  (16 designs), `sp-{ar,wt}-cl-{32,64}`, and signed `2c-sp-ar-cl-8`,
  `2c-bp-wt-cl-{16,32}`, `2c-bp-os-cl-32`. All CORRECT, all matching.
- **Certificates are identical.** `-substitute -certify` on `sp-ar-cl-8`
  produces byte-identical `.polys`, `.proof` and `.spec` to certifying the
  separately-written rewritten AIG.
- **The Lean certificate elaborates.** `-substitute -certify -lean-reflect` on
  `sp-ar-cl-8` gives
  `[propext, Classical.choice, Quot.sound, all_ok._native.native_decide.ax_1_1]`
  — no `sorryAx`. This is the first carry-lookahead multiplier to get a
  Lean-checked certificate here.
- **Negative control with teeth.** Corrupting one AND gate of `sp-ar-cl-8`
  *outside* the final stage adder (flipping the sign of one rhs literal in the
  `.aag`) leaves the miter UNSAT — the substitution still succeeds — and the
  algebraic half reports INCORRECT through the integrated flow, matching the old
  flow. A corruption inside the adder would have been caught by the SAT step
  instead, so this control specifically exercises the *composition*.
- **SAT-fallback control.** Running `-substitute -verify` on a signed benchmark
  *without* `-signed` makes the miter genuinely satisfiable; the tool reports
  `SUBSTITUTED ADDER IS NOT EQUIVALENT`, discards the rewrite and verifies the
  original. (Found by accident — a baseline generated without `-signed`.)

SAT time is negligible below 32 bits (≤0.16s) and dominates at 64: `sp-wt-cl-64`
spends 5.8s of its 6.1s total in the solver. These numbers share the caveat of
§11 — same machine, same variance, not paper-ready.

### What is still trusted

Nothing, on the certified path. §15 replaces the miter there with a check of
the *whole* rewrite and certifies it. The adder miter described above remains
the decision procedure for `-substitute` and `-substitute -verify`, which write
no certificate and so have nothing to gain from the stronger, slightly larger
formula.

---

## 15. The SAT certificate, and the composition

§14 put the SAT call inside AMulet and left it trusted. It no longer is, and
neither is the step that used it: the generated file now ends with

```lean
theorem is_multiplier_bv_original (i : Nat → Bool) : ...
```

— **the circuit that was read multiplies**, not the rewritten one. Two
`native_decide`s stand behind it: `all_ok`, the algebraic certificate for the
rewritten circuit (8-12), and `comp_ok`, an LRAT refutation of the two circuits
differing.

### The checking is `bv_decide`'s, verbatim

Two definitions do the whole job:

```lean
Std.Tactic.BVDecide.Reflect.verifyCert   : CNF Nat → String → Bool
Std.Tactic.BVDecide.Reflect.verifyCert_correct
  : ∀ cnf cert, verifyCert cnf cert = true → cnf.Unsat
```

`verifyCert` parses textual LRAT (`LRAT.Parser`, which auto-detects binary vs
text) and runs `LRAT.check`, whose soundness is `LRAT.check_sound`. None of it
is bv_decide-specific — it is stated over a plain `Std.Sat.CNF Nat` — so it
applies to AMulet's CNF unchanged. The first thing tried was pointing
`verifyCert` at a miter CNF from `-substitute` and a refutation from the
`cadical` binary; it returned `true`, on four designs, before a line of AMulet
was touched.

### What is not reusable, and why

`bv_decide` never needs a bridge from CNF back to a circuit: it built the CNF
itself with `AIG.toCNF` and has `toCNF_equisat` waiting. Here the clauses have
to be **AMulet's**, because an LRAT proof's hints index clauses by position and
its literals name DIMACS variables. So `composedCnf` (`PacSat/Sat.lean`)
mirrors `encode_composed_cnf` (`src/compose.cpp`).

**The mirror is not proved to be a mirror.** It does not need to be: a mismatch
makes the hints index the wrong clauses and the check fail. What does need an
argument is that the clauses are *true*, and only one direction of that — the
same asymmetry §13 found for polynomials. `toCNF_equisat` is an iff because
`bv_decide` must also read counter-models back out; nothing here does.

### The idea that makes it affordable: one variable space

The obvious composed check — one copy of each circuit, joined at the primary
inputs — asks a solver to prove two multipliers equivalent, which is the
textbook hard case. Measured, at 64 bits:

| what is compared | solve | LRAT |
|---|---:|---:|
| two separate copies, joined at the inputs | 74.6s | 956 MB |
| the adder alone (§14's miter) | 5.8s | 167 MB |
| **shared variable space, adders only** | **4.0s** | **98 MB** |

Almost every node of the rewritten AIG *reproduces* a node of the original —
at 64 bits, 48,044 of 48,852. Give those the same CNF variable and the partial
product network is present once, its clauses are satisfied by construction, and
it never enters the refutation. Emitting definitions only for the nodes the two
circuits do **not** share leaves exactly the two adders, so the composed check
costs less than the adder miter it replaces while proving something strictly
stronger. That is why it also *becomes* the decision on the certified path:
`-verify` still discharges the adder miter, `-lean-reflect` discharges the
composed check and uses its verdict.

It is also a strictly more permissive test, and that is sound. The adder miter
quantifies over the adder's inputs as if they were free; the composed check
quantifies over primary inputs, which constrain them. A substitution that is
wrong for unreachable adder inputs but right for reachable ones is safe, and
only the composed check says so. (Observed: a signed design verified without
`-signed` makes the adder miter satisfiable but the composed check
unsatisfiable — the rewrite really is harmless there, and the *specification*
is what fails.)

### The alignment is emitted and rechecked

`alignment[k]` is the original-circuit variable that AND node `k` of the
rewritten circuit reproduces, or `0`. AMulet computes it by structural hashing;
Lean does not recompute it. `alignOk` checks the one thing the proof needs —
that an aligned node has, literally, the aligned definition of the node it
claims to reproduce — and `align_denote` turns that into the semantic fact by
induction. So AMulet may compute the alignment however it likes, and a wrong
alignment either fails `alignOk` or changes the CNF and fails the refutation.

Over-sharing is the danger this guards against: identifying two nodes that
compute different things would make the CNF unsatisfiable for the wrong reason,
and the check would "succeed" vacuously. It cannot, because the assignment the
soundness proof builds would not exist, and `alignOk` is exactly the condition
under which it does.

### The trap: CaDiCaL numbers clauses differently through `add`

This cost an afternoon and is worth recording. `LRAT.check` assumes original
clause `k` has id `k` — the position in the DIMACS file. CaDiCaL guarantees
that only when its **own parser** has seen the header: `Parser::parse_dimacs`
calls `Internal::reserve_ids(clauses)`, which reserves ids `1…n` so that every
original clause keeps its position. Clauses handed to `Solver::add` instead get
`++clause_id` *as they survive being added*, and `add_new_original_clause`
rolls the counter back for each one it discards — so a single dropped clause
silently shifts every id after it.

Measured on an 8-bit design: 559 clauses in, learned clauses starting at id 560
through the parser and at **528** through `add`. The proofs were the same length
and differed from the first line.

So `solve()` writes the CNF out through `FileCnfSink` and reads it back with
`Solver::read_dimacs` whenever it is tracing. Same encoder, one more sink; the
uncertified path still calls `add` directly. It is also a better story: the
clauses the certificate talks about are the ones CaDiCaL's own parser accepted.

### Getting from `circuits_agree` to the multiplier statement

`circuits_agree` is about `denote`; the specification layer (11) speaks in
`sig` and in the operand layout. `transferOk` adds the four decidable facts
that join them — same input count, same number of outputs, same operand
layout, and that the layout is made of primary inputs — and
`is_multiplier_bv_transfer` rewrites the three lists across and applies
`is_multiplier_bv` to the rewritten circuit. Signed operands go through
`is_multiplier_signed_bv_transfer`, identical but for `toInt`.

### Results

`-substitute -certify … -p2 -lean-reflect`, then `lake env lean` on the result.

| design | SAT | LRAT | generated file | check |
|---|---:|---:|---:|---:|
| `sp-ar-cl-8` | 0.01s | 62 KB | 0.1 MB | 1.6s |
| `sp-wt-cl-16` | 0.04s | 0.8 MB | 1.5 MB | 2.0s |
| `sp-ar-cl-32` | 0.12s | 2.7 MB | 5.4 MB | 3.4s |
| `sp-wt-cl-32` | 0.48s | 11.6 MB | 14.8 MB | 4.3s |
| `sp-ar-cl-64` | 1.19s | 21.1 MB | 33.1 MB | 9.9s |
| `sp-wt-cl-64` | 4.09s | 98.0 MB | 112.8 MB | 16.2s |
| `2c-bp-wt-cl-32` (signed) | 0.55s | 12.0 MB | 14.2 MB | 3.5s |
| `2c-bp-os-cl-32` (signed) | 0.51s | 11.6 MB | 13.8 MB | 3.5s |

Also checked, same shape: `sp-ar-ks-8`, `sp-ar-bk-8`, `sp-dt-lf-16`,
`2c-sp-ar-cl-8`, `2c-bp-wt-cl-16`. Axiom base everywhere

```
[propext, Classical.choice, Quot.sound,
 all_ok._native.native_decide.ax_1_1, comp_ok._native.native_decide.ax_1_1]
```

with no `sorryAx`. The whole 64-bit Wallace-tree carry-lookahead multiplier —
both halves, original circuit — is 16.2s, less than the 19.1s the weaker
adder-miter certificate cost.

`rc` designs need no substitution and emit no `origData`, no `compCert` and no
`is_multiplier_bv_original`; the fall-through is silent. `-lean` without
`-lean-reflect` never asks for a proof, so the replay backend pays nothing.

### Negative controls

Perturbing the generated file, expecting `comp_ok` to fail:

| control | result |
|---|---|
| flip one fanin bit of the original circuit | rejected |
| flip one fanin bit of the rewritten circuit | rejected |
| point one alignment entry at a different variable | rejected |
| claim an unaligned node is aligned | rejected |
| declare an aligned node fresh | rejected |
| swap two outputs of the original | rejected |
| corrupt one LRAT antecedent hint | rejected |

Non-vacuity: the two circuits genuinely differ — 673 AND nodes against 596 at
8 bits, and 8 of the 16 output literals differ, which are exactly the adder
outputs. The other 8 are literally the same literal, so their difference flags
are forced false by unit propagation, which is what makes the refutation the
adder problem and nothing more.

**The composition itself**, exercised end to end: negate one output literal of
`sp-ar-cl-8` in the AIGER file. The AND network is untouched, so the
substitution proceeds normally, the composed check *passes* (`the rewritten
circuit is equivalent to the original one`, 62 KB of LRAT), and the algebraic
half reports `INCORRECT MULTIPLIER`. Each half catches what it is responsible
for. Corrupting an AND node instead makes the composed check satisfiable —
`SUBSTITUTION CHANGES THE CIRCUIT` — and the substitution is discarded and the
original AIG verified directly, which is the sound fallback.

`-substitute` on its own is byte-identical to before on every design tried,
`-substitute -verify` gives the same verdicts, and valgrind reports 0 errors
and no leaks on the composed path.

### What is still trusted

Nothing left of the kind this section used to name. The transcription — that
`origData` is a faithful rendering of the AIGER file that was read, and
`aigData` of the circuit AMulet verified — was R6, the same boundary `pacheck`
has always had; 18 closes it by tying `original` (or `circuit`) to the input
file's own bytes with one more `native_decide`. Between the file and the
headline theorem there is now the rewrite, the SAT call that justified it, the
algebraic derivation, and the transcription itself, all checked in Lean.

Two smaller things worth stating plainly in the paper regardless. The operand
layout (`aBits`/`bBits`) is AMulet's reading of which inputs form which
operand — AIGER does not record it, so it is carried across as data rather
than derived, same as before. And `native_decide` puts the Lean compiler in
the trusted base; kernel-only reflection is R4.

---

## 16. Remaining work

R1-R3 are done and the main claim holds on the reflective path (1). What is
left is coverage, trust, and the paper's tables. Nothing below is research risk.

| # | task | unlocks | depends on | size |
|---|---|---|---|---|
| ~~R1~~ | ~~discharge `hax` on the reflective path~~ | **done** -- see 10 | -- | -- |
| ~~R2~~ | ~~`BitVec` bridge~~ | **done** -- see 11 | -- | -- |
| ~~R3~~ | ~~generic Lemma 1 (`denote`)~~ | **done** -- see 9 | -- | -- |
| ~~R4~~ | ~~unblock kernel-only reflection (Config B')~~ | **done** -- unblocked and measured; the answer is that it does not scale, see R4 below | -- | -- |
| ~~R5~~ | ~~signed multipliers~~ | **done** -- see 12 | -- | -- |
| ~~R6~~ | ~~parse the AIGER file itself~~ | **done** -- see 18 | -- | -- |
| R7 | the measurements not yet taken | the paper's tables | -- | ~1 day |
| R8 | SAT-dependent benchmarks | `cl`/`cu` adders, Talisman path | -- | tool, certificate and composition **done** (14, 15); Talisman path untouched |
| R9 | adopt `Std.Sat.AIG` throughout | a shared representation with `bv_decide`; wires in `toPoly` (13) | -- | ~2 days, encoding half **done** (13) |

### R1. Discharge `hax` on the reflective path -- done

Implemented as `polysMatch` / `checkAll` / `spec_vanishes` in
`PacSat/Encode.lean`, and written up in 10.

Two departures from the plan as written, both for the better. The single-pass
`polysMatch` replaced the array-indexed matcher R1 had specified -- no indexing,
one pass, and a two-list induction instead of `Array`/`List` conversion. And
`Aig.wf` folded into `checkAll`, so a generated file has one `native_decide`
rather than two.

The order assumption is deliberate and its failure mode is benign; see 10.

### R2. The `BitVec` bridge -- done

Implemented in `PacSat/Spec.lean`, written up in 11. All four predicted
pieces landed, and the two library lemmas the analysis guessed at
(`ZMod.natCast_eq_natCast_iff`, `Nat.ModEq.eq_of_lt_of_lt`) exist under exactly
those names.

Piece 4 came out simpler than planned. Stating the result with `.toNat` on all
three bit vectors makes their widths those of the index lists, so
`BitVec.eq_of_getLsbD_eq` and the `Fin n` split were never needed -- and neither
was any cast.

Delivered on the **reflective** path. `is_multiplier` is stated about an `Aig`,
not about reflection, so giving the replay backend the same conclusion is
mechanical; it has not been done, because replay caps at 8 bits.

### R3. Generic Lemma 1 (`denote`) -- done

Implemented in `PacSat/Aig.lean` and `PacSat/Encode.lean`; written up in
9, including the two design points that were not obvious in advance (guarding
the recursion instead of assuming the ordering invariant, and `Array.all` not
reducing in the kernel) and the measured cost.

Delivered on the **reflective** path only. The replay path keeps its per-node
lemmas and its positional join, for the reason given at the end of 9.

### R4. Unblock kernel-only reflection (Config B') -- done, and the answer is "no"

`Aig.wf` was a small worked example of this in the other direction: written
with `Array.all` it did not reduce, written with `List.range … |>.all` it does,
and the smoke test in `Encode.lean` discharges it with plain `decide` (9). So
the obstacle really was specific functions, not reduction in general.

Unblocking took three replacements, not the two this entry predicted -- see the
Trust section of 8 for the third, `mergeAdd`, and for the fuel convention that
keeps the soundness proof free of fuel-adequacy reasoning. `checkCert` now
reduces in the kernel: `decide` proves a 23-token certificate in 0.4s where it
previously did not reduce at all.

**It does not scale, and that is the B' row.** Synthetic certificates, one step,
growing axiom count; `native_decide` for reference:

| axioms | tokens | `native_decide` | `decide` | `decide +kernel` |
|---|---|---|---|---|
| 1 | 23 | 0.2s | 0.4s | 0.3s |
| 2 | 29 | 0.1s | 0.5s | 0.3s |
| 4 | 41 | 0.1s | 0.7s | 0.5s |
| 8 | 65 | 0.1s | 1.7s | 1.0s |
| 16 | 113 | 0.1s | 5.3s | 3.2s |
| 32 | 209 | 0.2s | 20.0s | 12.0s |
| 64 | 401 | 0.1s | 88.2s | 48.6s |
| 128 | 785 | 0.1s | >90s | >90s |

Kernel reduction is quadratic in certificate size -- each doubling costs about
4x -- while the compiled path is flat at process startup. Extrapolating from
the last row the kernel completes (401 tokens, 48.6s):

| certificate | tokens | x the 401-token row | extrapolated `decide +kernel` |
|---|---|---|---|
| `rg_p3`, smallest in the suite | 3,168 | 7.9x | ~50 min |
| `r4` | 7,877 | 19.6x | ~5 h |
| `r12` | 92,189 | 230x | ~30 days |
| 48-bit | 1,574,057 | 3,925x | ~20 years |

A one-step prefix of the 4-bit certificate (1,829 tokens) exceeds 120s in both
kernel modes while `native_decide` takes 0.1s.

`decide +kernel` runs at roughly 60% of plain `decide` throughout, which is what
its docstring predicts: the default mode reduces twice, once in the elaborator
and again in the kernel. `+kernel` does *not* help with well-founded recursion
-- it ignores transparency, and `WellFounded.fix` is blocked by an opaque
accessibility proof, not by transparency -- which is why both modes failed
identically before the rewrite.

**The cost to Config B.** The rewrite is not free for the compiled path, because
the definitions it replaced were `@[extern]` C. Net of a ~0.15s baseline:

| bench | tokens | old | new | attributable to |
|---|---|---|---|---|
| r8 | 38,897 | 0.052s | 0.103s | tokenize 0.035s, sort 0.020s, mergeAdd 0.002s |
| r12 | 92,189 | 0.158s | 0.310s | tokenize 0.106s, sort 0.043s, mergeAdd 0.001s |

So roughly 2x, of which about 70% is `tokenize` alone. The fuelled `mergeAdd` is
free, which is worth knowing: the `a.length + b.length` computed on every call
does not show up at all. Probing `tokenize` in isolation at 12 bits gives ~0s
for the old `splitOn`+`toInt?` against 0.114s for the scan, and ~0s for
`cert.toList` in both -- so the cost is the scan being in Lean rather than in C,
*not* materialising the character list, which `@[extern]` makes free.

A second tokenizer that consumes digit runs in an inner loop, allocating once
per token instead of once per character, was written and measured: 0.130s, i.e.
no better and slightly worse. Discarded. The remaining way to recover the 2x
would be `@[implemented_by]` on `tokenize`, which is the wrong trade here: it
would put a hand-written parser equivalence into Config B's trusted base -- the
very kind of unchecked correspondence the recipe exists to eliminate -- to save
0.15s at 12 bits.

**Conclusion.** Config B' is reachable and measured rather than blocked, and the
measurement says the compiled path is not an optimisation but the only viable
one: the gap is not a constant factor but flat against quadratic. The honest
statement of the trust position is therefore that kernel-only checking of these
certificates is *possible in principle and not available in practice*, which is
a sharper claim than "we use `native_decide` because it is faster".

### R5. Signed multipliers -- done

Implemented in `PacSat/Spec.lean`, written up in 12. The `Int`-side lemma
this entry flagged as *unverified* exists: `Int.eq_zero_of_abs_lt_dvd`, together
with `ZMod.intCast_eq_intCast_iff_dvd_sub`.

`-signed` now selects `checkSpecS` / `is_multiplier_signed` in the emitter; the
`Nat` and `Int` paths share everything except the specification layer.

### R6. Parse the AIGER file itself -- done

Written up in 18. The AIGER-to-Lean transcription was done by the C++ emitter
and taken on faith, the same boundary `pacheck` has always had for its own
parsing; a `native_decide` now checks it against the input file's own bytes
instead.

The surface had already shrunk to almost nothing by the time this was reachable.
Before 9 the emitter wrote 194 Lean definitions and 194 lemma statements per
4-bit design, all trusted; by 15 it wrote one line of integers, `aigData` /
`origData`, whose only consumers were `parseAig` and a `wf` check. That made
this a parser for the binary AIGER format (`PacSat/Aiger.lean`) plus one
`Bool`-valued structural comparison (`aigEq`) against the circuit already
named in the file, rather than a redesign of anything upstream.

Parses directly into this project's `Aig`, not `Std.Sat.AIG` -- that migration
is R9, and is no longer gated on this: R6 needed *a* parser whose output could
be compared against `original`/`circuit`, not the specific target `bv_decide`
uses internally.

### R7. Measurements not yet taken

- ~~**Kernel typechecking time vs elaboration time**, separately.~~ **done --
  see 19.** The plan wants this and it is the number reviewers remember; 7
  splits tactic vs non-tactic cost but not kernel vs elaborator.
- ~~**Peak memory**, not instrumented at all.~~ **done -- see 19.**
- **Declaration-count scaling** under `-lean-steps`: 607 theorems at 8 bits,
  tens of thousands at 32. Large declaration counts have their own costs.
- **Replay beyond 8 bits.** The replay curve is only measured to 8 bits (68s);
  where it actually dies is a headline number and is currently unknown.
- **`-p1`/`-p3` at scale.** Granularity is measured only at 4 bits.
- **Encoding-layer overhead as a curve.** Measured at 48 bits only (0.6s, ~18%,
  see 9); whether `circuit_wf` stays linear is untested.

### R9. Adopt `Std.Sat.AIG` throughout (encoding half done)

**The paper is about composing algebraic and SAT-based circuit verification.**
The algebraic half is being built first; this is the seam where the two meet.

`Std.Sat.AIG` (the AIG `bv_decide` bitblasts into) is very close to what
`Aig.lean` already defines. Checked against the 4.31.0 source:

- `Fanin.mk gate invert = ⟨gate * 2 ||| invert.toNat⟩` -- *is* the AIGER literal
  encoding, for the same memory reason;
- `IsDAG decls := ∀ {i lhs rhs} (h : i < decls.size), decls[i] = .gate lhs rhs →
  lhs.gate < i ∧ rhs.gate < i` -- is `Aig.wf`'s ordering conjunct verbatim;
- their `denote` carries `termination_by (x, 0) -- Don't allow reduction`, the
  same decision made here for the same reason.

**They have no AIGER parser.** `grep -rli aiger` over `Std/` and `Init/` returns
nothing: `bv_decide` builds AIGs from `BitVec` terms and never reads a file.
R6 (18) gave this project one, but into its own `Aig`, not into `Std.Sat.AIG`
directly -- so the file-reading part of this row is done, and what is left is
converting one in-Lean structure to the other, not parsing anything.

**`toCNF` is the wrong thing to reuse.** `toCNF_equisat` preserves only
satisfiability and introduces Tseitin variables. Polynomials are not downstream
of CNF -- they are a sibling destination from the same source, and
`deriveAxioms` is 30 lines with a proof.

*What the swap costs:* `Cache.WF.empty : WF decls {}` holds for any `decls`, so
the cache is free; `IsDAG` has no `Decidable` instance, so it needs a `Bool`
checker plus a soundness lemma (~20 lines, the shape of `wf`/`wf_and`); their
inputs are `.atom` nodes rather than a prefix range, which is more general than
the current convention. Roughly half a day.

*What it buys:* `is_multiplier` becomes a theorem about the circuit type Lean's
own bitblaster uses, instead of one only this project uses. That is the
precondition for R8 -- and only the precondition. `bv_decide` constructs its AIG
inside the tactic and exposes no handle on it, so composing the two halves is a
research direction, not an integration.

*Status:* the **encoding half is done** — `AigPoly.lean` (13) is `toPoly` on
`Std.Sat.AIG`, architecturally a peer of `toCNF`. What remains is the
`Aig → Std.Sat.AIG` conversion above (step 1) and the atom-constraint decision
(step 2), then pointing the certificate pipeline at the result.

*Sequencing:* nothing blocks it now — R6 no longer stands in front of it, since
the conversion starts from this project's `Aig`, which 18 already ties to the
file. Swapping the pipeline over is a refactor of working code and buys the
algebraic results nothing on its own, which is why it has not been done.

### R8. SAT-dependent benchmarks -- tool and certificate done

Only `rc`-type adders verify with `-verify` alone. `cl`, `cu` and similar need
the adder-substitution path, and the Talisman/CP'25 hybrid path needs SAT-derived
facts admitted as vanishing polynomials.

The **tool** half is done, see §14: CaDiCaL is linked into AMulet and
`-substitute -verify` / `-substitute -certify` run the whole flow in one call,
so `cl`/`ks`/`bk`/`lf` benchmarks reach the Lean backend at all.

The **certificate** half is done, see §15: CaDiCaL emits an LRAT refutation of
the two circuits differing, the emitter carries it into the Lean file, and
`Std.Tactic.BVDecide.Reflect.verifyCert` checks it there.

The **composition** is done with it, and by the same refutation. Rather than
prove the transformation correct, the check was made to say the whole thing
outright: the original and the rewritten circuit share a CNF variable space, so
comparing them costs no more than comparing the adders did, and
`is_multiplier_bv_original` follows from the algebraic certificate plus
`circuits_agree`. 64 bits, signed and unsigned.

What remains:

- **the Talisman/CP'25 hybrid path**, which is untouched. This is a different
  shape of problem: SAT-derived facts admitted as vanishing polynomials, rather
  than one refutation joining two finished halves.

---

## 17. Reproduction

```bash
./configure.sh --cadical=<dir> && make   # <dir> holds src/cadical.hpp and build/libcadical.a
# replay backend
./amulet -certify <in.aig> out.polys out.lean out.spec -p2 -lean [-lean-steps] [-lean-char]
# reflective backend (proves the circuit multiplies; see 9-11)
./amulet -certify <in.aig> out.polys out.lean out.spec -p2 -lean-reflect
# same, for a circuit whose final stage adder needs adder substitution (14, 15);
# the file then also carries the miter and CaDiCaL's LRAT refutation of it
./amulet -substitute -certify <in.aig> out.polys out.lean out.spec -p2 -lean-reflect
cp out.lean lean/PacSat/Bench/Name.lean   # rename the namespace to match
cd lean && lake build
```

A replay file ends in `#print axioms spec_holds`; a reflective file ends in
`#print axioms is_multiplier_bv_read`, the headline (18) -- the circuit that
was *read* multiplies, tied to the bytes of `<in.aig>` itself via `def fileHex`
and `theorem file_ok`. Along the way it carries `def aigData`, `def circuit`,
and `theorem all_ok` -- the single `native_decide` for the algebraic half. A
reflective file produced with `-substitute` carries a second one: `def
origData`, `def alignData`, `def compCert`, `theorem comp_ok`, and
`theorem is_multiplier_bv_original`, about the pre-rewrite circuit, before
`file_ok` ties *that* to the file instead. `PacSat/Bench/satcl8.lean` is
such a file, kept as a regression.

*Gotchas:* up to AMulet 2.2, `main` returned `res`, so **exit code 1 meant
CORRECT** and shell `&&` chains around it were inverted; since 2.3 it is 0 for
CORRECT and 1 for INCORRECT. And `lean/lakefile.toml` needs
`globs = ["PacSat", "PacSat.+"]`, without which `lake build` silently
builds only `Basic.lean` and skips every generated proof.

---

## 18. Closing the transcription (R6)

Every theorem through 15 is about a circuit named by two integers AMulet's
emitter wrote out -- `aigData` for the one verified, `origData` for the one
read, when a rewrite happened. That the integers are a faithful rendering of
the file `amulet` was pointed at was never checked in Lean. It is now.

### What changed

Two additions, both in `PacSat/Aiger.lean`, plus one more `native_decide`
in the generated file:

- **`parseAiger`, a parser for binary AIGER.** Header, output literals, and the
  delta-encoded AND section (`aiger_read_delta`, `includes/aiger.c:2287`) --
  `fromFile` composes it with `hexDecode` and the operand layout already being
  carried, into an `Aig`.
- **`aigEq` / `aigEq_sound`.** A `Bool` structural comparison of two `Aig`s and
  the lemma that turns an accepted comparison into `Eq` -- what lets a theorem
  proved about one circuit be transported to another verified equal to it.

The emitter now writes the input file's own bytes as hex (`def fileHex`,
`lean_capture_input_file` in `src/lean.cpp`, called once, independently of
everything the rest of the pipeline does with the file) and, at the very end,
ties whichever circuit is "the one that was read" -- `original` when a rewrite
happened, `circuit` when it did not -- to `fromFile fileHex ...`:

```lean
def readCircuit : Aig := fromFile fileHex original.aBits original.bBits
theorem file_ok : aigEq original readCircuit = true := by native_decide

theorem is_multiplier_bv_read (i : Nat → Bool) :
    ⟨statement about readCircuit⟩ := by
  rw [← aigEq_sound file_ok]
  exact is_multiplier_bv_original i
```

`is_multiplier_bv_read` is the new headline, in both the substituted and the
unsubstituted case (the two `lean_write_file_check` call sites in
`src/lean.cpp` differ only in which existing definition and theorem they name).
Auditing the transcription now means comparing two byte strings --

```
od -A n -v -t x1 in.aig | tr -d ' \n'
```

-- against `fileHex`, rather than reading a circuit back out of a number soup.

### Why not `Std.Sat.AIG`

R6 as originally scoped (16) targeted `bv_decide`'s own AIG type, so that R9's
conversion would have a file-backed source to start from. That turned out to
be more machinery than the actual gap needed: the gap is "is this integer
data faithful to the file", and closing it only requires *a* parser whose
output can be compared against the circuit already in the file, in whatever
type that circuit already has. Parsing into this project's `Aig` does that
directly, and R9 -- converting `Aig` to `Std.Sat.AIG` -- is unchanged and no
longer gated on anything (16).

### Validated

`fromFile` was checked against real files, not only against the emitter's own
output (which would only show the two agree with each other, not with the
file): decoding `bp-ar-rc-10.aig`'s raw bytes and comparing field-by-field
against `aigData` for the same design gives an exact match -- `maxvar`,
`ninputs`, `nlatches`, `noutputs`, `nands`, every AND node, every output
literal -- confirming that binary AIGER's own numbering already **is**
AMulet's numbering for a design with no rewrite, with nothing to reconcile.

`-substitute -certify ... -lean-reflect` regenerated and `lake build`s clean,
axioms `[propext, Classical.choice, Quot.sound,
all_ok._native.native_decide.ax_1_1, comp_ok._native.native_decide.ax_1_1,
file_ok._native.native_decide.ax_1_1]`, no `sorryAx`, on: `sp-ar-cl-8`,
`sp-wt-cl-16`, `sp-ar-cl-32`, `sp-wt-cl-32`, `sp-ar-cl-64`, `sp-wt-cl-64`,
`2c-bp-wt-cl-32` (signed), `2c-bp-os-cl-32` (signed). The unsubstituted path
(`bp-ar-rc-10`) checks the same way against `circuit` instead of `original`.
64 bits costs 1.8s more than before this section: `file_ok` decodes ~190 KB of
hex and compares two 48,852-node AND arrays.

**Negative control:** flip one hex nibble of `fileHex` inside the AND-node
section of a generated file. `file_ok` fails --
`` `native_decide` evaluated that the proposition `aigEq original readCircuit
= true` is false `` -- and `is_multiplier_bv_read` falls back to `sorryAx`,
exactly the signature the checking protocol (2) looks for.

### What is still trusted

The operand layout only -- `aBits`/`bBits`, which binary AIGER does not
record. Nothing else: the file's bytes, the circuit, the rewrite, the SAT
call, and the algebraic derivation are all checked in Lean, and the headline
theorem is about the circuit the bytes on disk describe.

---

## 19. Kernel vs elaborator, and peak memory (R7, partial)

Two of R7's six gaps: the split reviewers ask for and the memory number that
was never instrumented. Both reuse the existing `Bench` files -- no new
certificates, no new AMulet run.

### Method

**Kernel time.** `addDecl` normally hands every elaborated term to the kernel
for an independent re-check; `set_option debug.skipKernelTC true` skips that
step and nothing else, so `(plain run) − (skipKernelTC run)` isolates it.
Confirmed to be a real, recognised option (`lake env lean -D
debug.skipKernelTC=true`; an unknown `-D` name errors, this one doesn't) before
trusting it.

**Peak memory.** Each `lake env lean <file>.lean` runs as an isolated
subprocess of a throwaway Python driver, which reads
`resource.getrusage(RUSAGE_CHILDREN).ru_maxrss` right after it exits -- a fresh
interpreter per measurement, so the figure is that one process's peak, not an
accumulation across runs. Same idea as `signal_statistics.cpp`'s own
`getrusage(RUSAGE_SELF)`, one level up.

Dependencies (`lake build`) are prebuilt and cached before any of this, so
each `lake env lean` call elaborates only the one named file from source --
the same thing `17`'s reproduction recipe already does, just isolated and
timed rather than run through `lake build`'s parallel job graph.

All numbers below are from one machine, one sitting, and are internally
consistent with each other; they are **not** comparable to the absolute
seconds in 6 and 8, which predate this and were likely taken on different
hardware. Read them by ratio and by sign of the delta, not by the second count.

### Import baseline

An otherwise-empty file, just the `import` and `open` every generated file
starts with:

| import | time | peak RSS |
|---|---:|---:|
| `PacSat.Reflect` | 0.8s | 778 MB |
| `PacSat.Basic` | 1.3s | 2091 MB |

This matters for reading everything below: it is almost all of what the
reflective benchmarks measure, and most of what the replay ones do.

### Reflective backend (`native_decide`), `sp-ar-rc-N`, `-p2`

3 runs each at the two ends (4, 48 bits), 1 elsewhere -- the ends already
straddle zero, so more runs in the middle would not change the reading.

| bits | full | skipKernelTC | kernel Δ | peak RSS |
|---:|---:|---:|---:|---:|
| 4 | 0.73s | 0.73s | ~0 (noise) | 778 MB |
| 8 | 0.87s | 0.80s | ~0 (noise) | 778 MB |
| 12 | 0.86s | 0.89s | ~0 (noise) | 778 MB |
| 16 | 1.04s | 1.03s | ~0 (noise) | 779 MB |
| 32 | 1.89s | 1.92s | ~0 (noise) | 778 MB |
| 48 | 3.36s | 3.42s | ~0 (noise) | 778 MB |

Every delta is within ±0.07s on totals of 0.7-3.4s, sign flips between sizes,
and matches the import-baseline time almost exactly at the small end. **Kernel
checking is not measurable against process-start noise anywhere on this
curve.** Expected, not surprising: the kernel only ever sees the
`native_decide` axiom application, never `checkCert`'s own computation, so
`Config B`'s claim that the compiler, not the kernel, carries this cost
(8, 15) now has a number: unmeasurable at 4 through 48 bits, both ends checked
three times.

Peak memory is flat at the import baseline across the whole curve -- the
48-bit certificate (5.6 MB, 24,767 steps) costs nothing extra in *peak* RSS
over the 4-bit one, so whatever `checkCert` allocates while running is either
transient or smaller than Mathlib's own footprint at every size measured here.

### Replay backend, `sp-ar-rc-4`

3 runs each -- this pair is where the previous section's "72% is not tactic
work" (7) leaves an open question about the other side of the ledger. **Note:**
`rc_have.lean` / `rc_steps.lean` are the 4-bit fixtures (1064 / 1594 lines,
confirmed by input literal count -- 8 inputs), not the 8-bit,
607-step/29s-total example 7 measures; they were mislabeled as 8-bit in an
earlier draft of this section. 20 below re-measures the 8-bit and 4-bit points
properly, with matching filenames this time.

| packaging | full | skipKernelTC | kernel Δ | peak RSS |
|---|---:|---:|---:|---:|
| `have` chain | 9.61s | 9.11s | **0.50s (~5%)** | 2.56 GB |
| `-lean-steps` (257 theorems) | 5.66s | 5.58s | 0.07s (noise) | 2.40 GB |

The `have`-chain delta is a real signal, not noise: all three full-mode runs
(9.53, 9.61, 10.09s) sit above all three skipKernelTC runs (9.00, 9.11, 9.33s)
with no overlap. The `-lean-steps` delta does not clear that bar -- its two
ranges overlap.

**Reading:** kernel-checking cost tracks proof-term *shape*, not just size.
`have` packages the whole certificate into one deeply nested term per theorem;
`-lean-steps` splits the same work into 257 small, independent ones. Same
certificate, same total work, but the kernel notices the difference between
"one big term" and "many small terms" even when the elaborator (7) does not
show a comparable split. Consistent with 7's finding that elaboration time is
dominated by *statement* text rather than tactic work -- this adds that
kernel-check time is dominated by *term shape* rather than raw term size.

Peak memory: both packagings add a few hundred MB on top of the 2091 MB
`Basic` baseline (465 MB for `have`, 309-450 MB for `-lean-steps` depending on
mode) -- the certificate itself is a modest fraction of what these files cost
to check, same story as the reflective curve.

### Reflective granularity, `sp-ar-rc-4`, `-p1`/`-p2`/`-p3`

Not the granularity table in 6 (that one is the *replay* backend, `have`
chains, 29s/12s/6s) -- these three `Bench` files import `Reflect`, so this is
the same comparison run through the reflective backend instead. Flat, like the
size curve above:

| mode | full | skipKernelTC | peak RSS |
|---|---:|---:|---:|
| `-p1` | 0.77s | 0.72s | 778 MB |
| `-p2` | 0.69s | 0.74s | 778 MB |
| `-p3` | 0.69s | 0.69s | 778 MB |

No kernel signal, no memory movement, and -- unlike the replay table in 6,
where `-p1` is 5x `-p3` -- no time movement either. Reflection erases the
granularity axis: the certificate is a string literal either way, and
`checkCert` does not care how the caller chose to package the steps that
produced it. `-p1`/`-p3` *at scale* (bits, not just granularity) is still
open -- this only covers the 4-bit point R6 already had a fixture for.

### What R7 still needs

Declaration-count scaling, replay beyond 8 bits, `-p1`/`-p3` at scale, and the
encoding-layer curve -- all four need certificates AMulet has not generated
yet, unlike the two above, which only needed a different way of running files
that already existed.
