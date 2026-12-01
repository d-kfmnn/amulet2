/-
Reading the AIGER file itself.

Everything else in this development starts from `aigData` / `origData`: a
numeric rendering of the circuit that AMulet's emitter produced.  That the
rendering is faithful to the file on disk was, until now, taken on faith --
FINDINGS.md R6, and the same boundary `pacheck` has always had.

This module removes it.  The generated file carries the input file's bytes
verbatim, as hex, and `fromFile` parses them here, in Lean.  Auditing the
transcription then means comparing two byte strings,

    od -A n -v -t x1 in.aig | tr -d ' \n'

against the `aigerHex` literal, rather than reading a circuit out of a number
soup.  Nothing about the parser has to be proved: a parser that disagrees with
AMulet's rendering makes the emitted equation false and the check fail.

Only the **binary** AIGER format is read (`aig`, not `aag`).  That is not a
shortcut -- it is the format whose numbering `Aig` already assumes.  Binary
AIGER fixes `M = I + L + A`, the inputs at variables `1 … I`, and the AND
nodes at `I+L+1 … M` in file order, which is exactly the layout of
`Aig.ninputs` / `Aig.ands`.  In the ASCII format none of that holds, so a
`.aag` input is rejected rather than guessed at.
-/
import PacSat.Aig

namespace PacSat

/-- The parts of a binary AIGER file this development is about: the header
    counts, the output literals, and the AND nodes in file order.

    The symbol table and comment section carry no circuit and are ignored --
    the parser stops once it has read `nands` AND nodes. -/
structure Aiger where
  maxvar   : Nat
  ninputs  : Nat
  nlatches : Nat
  noutputs : Nat
  nands    : Nat
  outputs  : Array Nat
  ands     : Array (Nat × Nat)
  deriving Repr, Inhabited

/-! ### Hex

The file's bytes travel as hex because a Lean string literal has to be valid
UTF-8 and an AIGER file is not.  Lower case, no separators, two characters per
byte -- what `od -t x1` and `xxd -p` produce. -/

/-- Value of one hex digit, upper or lower case. -/
def hexVal (c : UInt8) : Option Nat :=
  let n := c.toNat
  if 48 ≤ n ∧ n ≤ 57 then some (n - 48)        -- '0'-'9'
  else if 97 ≤ n ∧ n ≤ 102 then some (n - 87)  -- 'a'-'f'
  else if 65 ≤ n ∧ n ≤ 70 then some (n - 55)   -- 'A'-'F'
  else none

private def hexGo (a : ByteArray) : Nat → Nat → ByteArray → Option ByteArray
  | 0, i, acc => if i == a.size then some acc else none
  | fuel + 1, i, acc =>
    if i == a.size then some acc
    else if i + 1 < a.size then
      match hexVal a[i]!, hexVal a[i + 1]! with
      | some h, some l => hexGo a fuel (i + 2) (acc.push (UInt8.ofNat (h * 16 + l)))
      | _, _ => none
    else none

/-- Decode a hex string.  Odd length, or any character that is not a hex
    digit, is a failure rather than a silent truncation. -/
def hexDecode (s : String) : Option ByteArray :=
  let a := s.toUTF8
  hexGo a (a.size + 1) 0 (ByteArray.emptyWithCapacity (a.size / 2))

/-! ### The binary format

    aig M I L O A '\n'
    <O output literals, one decimal per line>
    <A AND nodes, two deltas each>
    [symbol table] [comment section]

An AND node's `lhs` is implicit: `2*(I+L+1)` for the first and two more for
each after it.  Its two fanins are stored as the differences `lhs - rhs0` and
`rhs0 - rhs1`, each in the seven-bits-per-byte encoding `aiger_read_delta`
reads (`includes/aiger.c:2287`). -/

/-- One byte, if there is one and it is the one expected. -/
private def expect (b : ByteArray) (i : Nat) (c : Nat) : Option Nat :=
  if h : i < b.size then (if b[i].toNat = c then some (i + 1) else none) else none

private def digitsGo (b : ByteArray) : Nat → Nat → Nat → Bool → Option (Nat × Nat)
  | 0, i, acc, seen => if seen then some (acc, i) else none
  | fuel + 1, i, acc, seen =>
    if h : i < b.size then
      let n := b[i].toNat
      if 48 ≤ n ∧ n ≤ 57 then digitsGo b fuel (i + 1) (acc * 10 + (n - 48)) true
      else if seen then some (acc, i) else none
    else if seen then some (acc, i) else none

/-- A decimal number, and the index just past it.  At least one digit. -/
private def readNat (b : ByteArray) (i : Nat) : Option (Nat × Nat) :=
  digitsGo b (b.size + 1) i 0 false

/-- `aig M I L O A` and the newline that ends it.

    A header with more counts than these five is an AIGER 1.9 file with bad
    state, constraint, justice or fairness properties; the trailing `expect`
    rejects it, because the sections that follow are not read here. -/
private def parseHeader (b : ByteArray) : Option (Nat × Nat × Nat × Nat × Nat × Nat) := do
  let i ← expect b 0 97   -- 'a'
  let i ← expect b i 105  -- 'i'
  let i ← expect b i 103  -- 'g'
  let i ← expect b i 32
  let (m,  i) ← readNat b i
  let i ← expect b i 32
  let (ni, i) ← readNat b i
  let i ← expect b i 32
  let (nl, i) ← readNat b i
  let i ← expect b i 32
  let (no, i) ← readNat b i
  let i ← expect b i 32
  let (na, i) ← readNat b i
  let i ← expect b i 10   -- '\n'
  some (m, ni, nl, no, na, i)

private def readOutputs (b : ByteArray) :
    Nat → Nat → Array Nat → Option (Array Nat × Nat)
  | 0, i, acc => some (acc, i)
  | n + 1, i, acc => do
    let (v, i) ← readNat b i
    let i ← expect b i 10
    readOutputs b n i (acc.push v)

/-- One delta: seven bits per byte, least significant group first, the high
    bit marking continuation.  Six bytes is the most `aiger.c` will write. -/
private def readDelta (b : ByteArray) : Nat → Nat → Nat → Nat → Option (Nat × Nat)
  | 0, _, _, _ => none
  | fuel + 1, i, k, acc =>
    if h : i < b.size then
      let c := b[i].toNat
      if 128 ≤ c then readDelta b fuel (i + 1) (k + 1) (acc + (c - 128) * 2 ^ (7 * k))
      else some (acc + c * 2 ^ (7 * k), i + 1)
    else none

private def readAnds (b : ByteArray) :
    Nat → Nat → Nat → Array (Nat × Nat) → Option (Array (Nat × Nat) × Nat)
  | 0, i, _, acc => some (acc, i)
  | n + 1, i, lhs, acc => do
    let lhs := lhs + 2
    let (d0, i) ← readDelta b 6 i 0 0
    if lhs < d0 then none
    else
      let rhs0 := lhs - d0
      let (d1, i) ← readDelta b 6 i 0 0
      if rhs0 < d1 then none
      else readAnds b n i lhs (acc.push (rhs0, rhs0 - d1))

/-- Read a binary AIGER file. -/
def parseAiger (b : ByteArray) : Option Aiger := do
  let (m, ni, nl, no, na, i) ← parseHeader b
  let (outs, i) ← readOutputs b no i #[]
  let (ands, _) ← readAnds b na i (2 * (ni + nl)) (Array.emptyWithCapacity na)
  some { maxvar := m, ninputs := ni, nlatches := nl, noutputs := no, nands := na,
         outputs := outs, ands := ands }

/-! ### From a file to an `Aig` -/

/-- The `Aig` a binary AIGER file denotes, given the operand layout -- the one
    thing AIGER does not record, which AMulet works out and carries across
    (`layoutOk` checks it is a sane one, and `checkSpec` requires that).

    The guards are what makes `Aig`'s numbering the file's numbering:
    combinational, every variable above the inputs an AND node, and the header
    counts matching the sections that follow. -/
def aigerAig (f : Aiger) (aBits bBits : Array Nat) : Option Aig :=
  if f.nlatches = 0 ∧ f.maxvar = f.ninputs + f.nands ∧
     f.nands = f.ands.size ∧ f.noutputs = f.outputs.size then
    some { ninputs := f.ninputs, ands := f.ands, outputs := f.outputs,
           aBits := aBits, bBits := bBits }
  else none

/-- The circuit a hex-encoded binary AIGER file describes.  A file that cannot
    be read gives the empty `Aig`, which fails every check downstream. -/
def fromFile (hex : String) (aBits bBits : Array Nat) : Aig :=
  match hexDecode hex >>= parseAiger >>= (aigerAig · aBits bBits) with
  | some c => c
  | none   => default

/-! ### Closing the transcription

The generated file names two circuits by construction -- `parseAig` of a
numeric string AMulet's emitter wrote out from its own internal model.  That
the string is a faithful rendering of the file `amulet` was actually pointed
at was, until here, simply assumed.

`aigEq` decides whether two `Aig`s are the same circuit, and `aigEq_sound`
turns that into `Eq`, which is what lets a theorem about one of them be
transported to the other -- so a proof about `original` (or `circuit`, when
there was no rewrite to name `original` for) becomes a proof about
`fromFile fileHex ...`, where `fileHex` is the input file's own bytes and
nothing else. -/

/-- Same circuit: same inputs, same AND network, same outputs, same operand
    layout. -/
def aigEq (a b : Aig) : Bool :=
  (a.ninputs == b.ninputs) && (a.ands == b.ands) && (a.outputs == b.outputs) &&
  (a.aBits == b.aBits) && (a.bBits == b.bBits)

theorem aigEq_sound {a b : Aig} (h : aigEq a b = true) : a = b := by
  simp only [aigEq, Bool.and_eq_true, beq_iff_eq] at h
  obtain ⟨⟨⟨⟨hni, hand⟩, hout⟩, haB⟩, hbB⟩ := h
  cases a; cases b
  simp_all

end PacSat
