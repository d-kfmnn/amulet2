/-
Reflective checker for AMulet's LPAC certificates (`-lean-reflect`).

Where the replay backend elaborates every polynomial as a Lean *term* -- 23,031
`β` applications for an 8-bit design, which measurements put at ~70% of total
elaboration time -- this backend elaborates one string literal and does the work
as computation.

Signals are Boolean, so a monomial is a *set* of variables rather than a
multiset: `sortMono` dedupes on insert, which is `x^2 = x` built into the
representation instead of applied as a rewrite.

Everything here is structurally recursive (fuel where the recursion is not on a
constructor) so that the soundness theorem can induct on it directly.

STATUS: the checking algorithm only.  `checkCert = true` is not yet connected to
a semantics -- the soundness theorem is the actual contribution and is next.
-/
namespace PacSat

abbrev Mono := List Nat            -- sorted, deduped
abbrev Poly := List (Int × Mono)

structure Step where
  idx      : Nat
  summands : List (Nat × Poly)     -- premise index, cofactor
  concl    : Poly
  deriving Inhabited

/-! ### Monomial and polynomial arithmetic -/

def insertSorted (x : Nat) : List Nat → List Nat
  | [] => [x]
  | y :: ys =>
    if x < y then x :: y :: ys
    else if x == y then y :: ys
    else y :: insertSorted x ys

/-- Strictly ascending.  Recursion on the tail, so that it is structural. -/
def ascending : List Nat → Bool
  | [] => true
  | x :: xs =>
    match xs with
    | [] => true
    | y :: _ => x < y && ascending xs

/-- Strictly descending. -/
def descending : List Nat → Bool
  | [] => true
  | x :: xs =>
    match xs with
    | [] => true
    | y :: _ => y < x && descending xs

/-- Sorted and deduplicated.  AMulet writes the variables of a monomial in
    descending order, the worst case for the insertion sort, so a monomial that
    is already strictly monotone is only checked, and reversed if needed. -/
def sortMono (m : Mono) : Mono :=
  if ascending m then m
  else if descending m then m.reverse
  else m.foldr insertSorted []

/-- Merges two sorted monomials in one pass; a variable occurring in both is
    kept once, which is `x^2 = x`.  The fuel makes it structural, as for
    `mergeAddFuel`; `a.length + b.length` is enough. -/
def monMergeFuel : Nat → Mono → Mono → Mono
  | 0, as, bs => as ++ bs
  | _+1, [], bs => bs
  | _+1, as, [] => as
  | f+1, x :: xs, y :: ys =>
    if x < y then x :: monMergeFuel f xs (y :: ys)
    else if y < x then y :: monMergeFuel f (x :: xs) ys
    else x :: monMergeFuel f xs ys

/-- The product of two monomials.  Sorted if both are; any other input still
    gives the right value, and `normalize` sorts its monomials anyway. -/
def monMul (a b : Mono) : Mono := monMergeFuel (a.length + b.length) a b

def monLt : Mono → Mono → Bool
  | [], [] => false
  | [], _ :: _ => true
  | _ :: _, [] => false
  | x :: xs, y :: ys => if x != y then x < y else monLt xs ys

/-- `combineAdjacent` from the current run `(c, m)` on, with the finished terms
    in `acc`, last first.  Tail recursive: a recursion per term overflowed the
    interpreter's stack on a product of a TalisMan certificate. -/
def combineGo : List (Int × Mono) → Int → Mono → List (Int × Mono) → List (Int × Mono)
  | [], c, m, acc => (if c == 0 then acc else (c, m) :: acc).reverse
  | (c2, m2) :: rest, c, m, acc =>
    if m2 == m then combineGo rest (c + c2) m acc
    else combineGo rest c2 m2 (if c == 0 then acc else (c, m) :: acc)

/-- Merge adjacent equal monomials in a sorted term list, dropping cancellations. -/
def combineAdjacent : List (Int × Mono) → List (Int × Mono)
  | [] => []
  | (c, m) :: rest => combineGo rest c m []

/-! ### Sorting

`List.mergeSort` is defined by well-founded recursion, which the kernel will not
unfold: `decide` on `checkCert` gets stuck there before any arithmetic happens.
`msort` is the same algorithm carried on fuel, which is structural: the same
split into the first `⌈n/2⌉` elements and the rest, and the same stable merge.
With fuel `l.length` it therefore computes exactly `List.mergeSort`
(`msort_eq_msortImpl`), so the kernel reduces `msort` while compiled code runs
the library's sort, which is part of the Lean binary.  Sortedness is not needed
for soundness -- `normalize` has only to permute -- but it is needed for the
checker to *accept*. -/

/-- `List.merge`, carried on fuel; `xs.length + ys.length` is enough. -/
def mergeLe {α : Type} (le : α → α → Bool) : Nat → List α → List α → List α
  | 0, xs, ys => xs ++ ys
  | _+1, [], ys => ys
  | _+1, x :: xs, [] => x :: xs
  | f+1, x :: xs, y :: ys =>
    if le x y then x :: mergeLe le f xs (y :: ys)
    else y :: mergeLe le f (x :: xs) ys

/-- `List.mergeSort`, carried on fuel. -/
def msortFuel {α : Type} (le : α → α → Bool) : Nat → List α → List α
  | 0, l => l
  | _+1, [] => []
  | _+1, [a] => [a]
  | f+1, a :: b :: rest =>
    let n := ((a :: b :: rest).length + 1) / 2
    let xs := msortFuel le f ((a :: b :: rest).take n)
    let ys := msortFuel le f ((a :: b :: rest).drop n)
    mergeLe le (xs.length + ys.length) xs ys

def msort {α : Type} (le : α → α → Bool) (l : List α) : List α :=
  msortFuel le l.length l

/-- What compiled code runs in place of `msort`. -/
def msortImpl {α : Type} (le : α → α → Bool) (l : List α) : List α :=
  l.mergeSort le

theorem mergeLe_eq_merge {α : Type} (le : α → α → Bool) :
    ∀ (f : Nat) (xs ys : List α), xs.length + ys.length ≤ f →
      mergeLe le f xs ys = List.merge xs ys le
  | 0, xs, ys, h => by
    have hx : xs = [] := List.eq_nil_of_length_eq_zero (by omega)
    have hy : ys = [] := List.eq_nil_of_length_eq_zero (by omega)
    subst hx; subst hy; simp [mergeLe]
  | _+1, [], ys, _ => by simp [mergeLe]
  | _+1, x :: xs, [], _ => by simp [mergeLe]
  | f+1, x :: xs, y :: ys, h => by
    rw [mergeLe, List.cons_merge_cons]
    split
    · rw [mergeLe_eq_merge le f xs (y :: ys) (by simp at h ⊢; omega)]
    · rw [mergeLe_eq_merge le f (x :: xs) ys (by simp at h ⊢; omega)]

theorem msortFuel_eq_mergeSort {α : Type} (le : α → α → Bool) :
    ∀ (f : Nat) (l : List α), l.length ≤ f → msortFuel le f l = l.mergeSort le
  | 0, l, h => by
    have hl : l = [] := List.eq_nil_of_length_eq_zero (by omega)
    subst hl; simp [msortFuel]
  | _+1, [], _ => by simp [msortFuel]
  | _+1, [a], _ => by simp [msortFuel]
  | f+1, a :: b :: rest, h => by
    have h1 : ((a :: b :: rest).take (((a :: b :: rest).length + 1) / 2)).length ≤ f := by
      simp at h ⊢; omega
    have h2 : ((a :: b :: rest).drop (((a :: b :: rest).length + 1) / 2)).length ≤ f := by
      simp at h ⊢; omega
    simp only [msortFuel]
    rw [msortFuel_eq_mergeSort le f _ h1, msortFuel_eq_mergeSort le f _ h2,
      mergeLe_eq_merge le _ _ _ (Nat.le_refl _), List.mergeSort]
    simp only [List.MergeSort.Internal.splitInTwo_fst, List.MergeSort.Internal.splitInTwo_snd]

@[csimp] theorem msort_eq_msortImpl : @msort = @msortImpl := by
  funext α le l
  exact msortFuel_eq_mergeSort le l.length l (Nat.le_refl _)

def normalize (p : Poly) : Poly :=
  combineAdjacent (msort (fun a b => !monLt b.2 a.2) (p.map (fun t => (t.1, sortMono t.2))))

/-- Both operands are already normalised, so a linear merge is correct and is
    cheaper than renormalising -- this is the checker's hot loop.

    Consuming from whichever side is behind is not structural recursion on
    either argument, so Lean compiles it by well-founded recursion and the
    kernel will not unfold it.  The fuel makes it structural; one element is
    consumed per step, so `a.length + b.length` is exactly enough and the
    out-of-fuel case is unreachable.  It returns `as ++ bs` all the same, which
    has the same value -- `evalPoly_append` -- so the soundness proof needs no
    argument that the fuel suffices.  The merged terms are collected in `acc`,
    last first, so that the recursion is a loop: one call per term exhausted
    the interpreter's stack on long polynomials, as for `combineAdjacent`. -/
def mergeAddFuel : Nat → Poly → Poly → Poly → Poly
  | 0, as, bs, acc => acc.reverseAux (as ++ bs)
  | _+1, [], bs, acc => acc.reverseAux bs
  | _+1, as, [], acc => acc.reverseAux as
  | f+1, (c1, m1) :: as, (c2, m2) :: bs, acc =>
    if monLt m1 m2 then mergeAddFuel f as ((c2, m2) :: bs) ((c1, m1) :: acc)
    else if monLt m2 m1 then mergeAddFuel f ((c1, m1) :: as) bs ((c2, m2) :: acc)
    else
      let c := c1 + c2
      if c == 0 then mergeAddFuel f as bs acc else mergeAddFuel f as bs ((c, m1) :: acc)

def mergeAdd (a b : Poly) : Poly := mergeAddFuel (a.length + b.length) a b []

/-- Sorts the monomials of a polynomial, not its terms. -/
def sortTerms (p : Poly) : Poly := p.map (fun t => (t.1, sortMono t.2))

/-- The monomials of both factors are sorted once, so that each of the
    `a.length * b.length` products is a linear merge. -/
def polyMul (a b : Poly) : Poly :=
  let b' := sortTerms b
  normalize ((sortTerms a).foldr
    (fun t acc => b'.map (fun u => (t.1 * u.1, monMul t.2 u.2)) ++ acc) [])

def polyEq (a b : Poly) : Bool := normalize a == normalize b

/-- The comparison of a step: the combination `v` that `evalCombo` computes is
    normalised already (`polyMul` normalises, `mergeAdd` preserves it), so only
    the stated conclusion is.  Sound for any `v`; normalising `v` again, as
    `polyEq` would, only costs a sort per step. -/
def stepEq (v c : Poly) : Bool := v == normalize c

/-! ### Parsing -/

/-- `String.splitOn` is well-founded-recursive too, and equally opaque to the
    kernel.  This scans the literal's characters instead: structural recursion on
    `s.data`, which the kernel *does* expand for a string literal.

    Any character that is neither a digit nor `-` separates, where the previous
    version separated on `' '` alone and dropped whatever did not parse as an
    `Int`.  The two agree on every certificate AMulet and TalisMan emit, which
    `tokenize_agrees` checks on the benchmark suite.

    A left fold, collecting the tokens newest first: `native_decide` runs this
    in the interpreter, which gives up at around 1.3 million nested calls, and a
    certificate has more tokens than that from 16 bits on (`bp-ar-rc-16`;
    AMulet's 48-bit `r48`). -/
def tokStep : Option (Bool × Nat) × List Int → Char → Option (Bool × Nat) × List Int
  | (cur, acc), c =>
    let d := c.toNat
    if d == 45 then (some (true, 0), acc)
    else if Nat.ble 48 d && Nat.ble d 57 then
      match cur with
      | none => (some (false, d - 48), acc)
      | some (neg, n) => (some (neg, n * 10 + (d - 48)), acc)
    else
      match cur with
      | none => (none, acc)
      | some (neg, n) => (none, (if neg then -(n : Int) else (n : Int)) :: acc)

def tokFinish : Option (Bool × Nat) × List Int → List Int
  | (none, acc) => acc.reverse
  | (some (neg, n), acc) => ((if neg then -(n : Int) else (n : Int)) :: acc).reverse

def tokenize (s : String) : List Int := tokFinish (s.toList.foldl tokStep (none, []))

/-- What compiled code runs in place of `tokenize`: the same fold, over the
    string rather than its character list, which `s.toList` would build in full
    first -- 24 bytes per character, 84 GB for the largest certificate. -/
def tokenizeImpl (s : String) : List Int := tokFinish (s.foldl tokStep (none, []))

@[csimp] theorem tokenize_eq_tokenizeImpl : @tokenize = @tokenizeImpl := by
  funext s
  simp [tokenize, tokenizeImpl, String.foldl_eq_foldl_toList]

def parseMono : Nat → List Int → Mono × List Int
  | 0, ts => ([], ts)
  | n+1, v :: ts => let (m, r) := parseMono n ts; (v.toNat :: m, r)
  | _+1, [] => ([], [])

def parseTerms : Nat → List Int → Poly × List Int
  | 0, ts => ([], ts)
  | n+1, c :: k :: ts =>
    let (m, r)  := parseMono k.toNat ts
    let (p, r') := parseTerms n r
    ((c, m) :: p, r')
  | _+1, ts => ([], ts)

def parsePoly : List Int → Poly × List Int
  | n :: ts => parseTerms n.toNat ts
  | [] => ([], [])

def parseSummands : Nat → List Int → List (Nat × Poly) × List Int
  | 0, ts => ([], ts)
  | n+1, i :: ts =>
    let (c, r)  := parsePoly ts
    let (ss, r') := parseSummands n r
    ((i.toNat, c) :: ss, r')
  | _+1, [] => ([], [])

/-- `1 <idx> <poly>` repeated, terminated by `0`. -/
def parseAxioms : Nat → List Int → List (Nat × Poly) × List Int
  | 0, ts => ([], ts)
  | _+1, 0 :: ts => ([], ts)
  | f+1, 1 :: i :: ts =>
    let (p, r)   := parsePoly ts
    let (as, r') := parseAxioms f r
    ((i.toNat, p) :: as, r')
  | _+1, ts => ([], ts)

/-- `1 <idx> <n> [<premise> <cofactor>]* <conclusion>` repeated, terminated by `0`. -/
def parseSteps : Nat → List Int → List Step × List Int
  | 0, ts => ([], ts)
  | _+1, 0 :: ts => ([], ts)
  | f+1, 1 :: i :: n :: ts =>
    let (ss, r)  := parseSummands n.toNat ts
    let (c, r')  := parsePoly r
    let (st, r'') := parseSteps f r'
    ({ idx := i.toNat, summands := ss, concl := c } :: st, r'')
  | _+1, ts => ([], ts)

/-! ### Checking -/

/-- Slots are `none` until installed.  Citing an index that was never
    established is a hard failure rather than silently reading as the zero
    polynomial -- sound either way, but strictness catches pipeline bugs. -/
def emptyEnv (n : Nat) : Array (Option Poly) := Array.replicate n none

def install (env : Array (Option Poly)) : List (Nat × Poly) → Array (Option Poly)
  | [] => env
  | (i, p) :: rest => install (if i < env.size then env.set! i (some p) else env) rest

/-- One round of pairwise sums: `[a, b, c, d, e]` becomes `[a+b, c+d, e]`. -/
def mergePairs : List Poly → List Poly
  | a :: b :: rest => mergeAdd a b :: mergePairs rest
  | ps => ps

/-- The sum of a list of polynomials as a balanced tree of `mergeAdd`s, so
    that each term takes part in about `log₂ n` merges.  Adding the products
    one by one to a running sum merges each of them with all the terms
    accumulated so far: a TalisMan step adds 1,024 small products whose
    running sum grows to thousands of terms, which took 17 of the 38 s that
    checking `bp-wt-ks` took.  Each round halves the list, so a fuel of its
    length suffices; running out sums the rest one by one, which has the same
    value. -/
def mergeAllFuel : Nat → List Poly → Poly
  | _, [] => []
  | _, [p] => p
  | 0, ps => ps.foldr mergeAdd []
  | f+1, ps => mergeAllFuel f (mergePairs ps)

def mergeAll (ps : List Poly) : Poly := mergeAllFuel ps.length ps

/-- The product of each summand's cofactor with the polynomial it cites, or
    `none` if one cites an index that was never established. -/
def products (env : Array (Option Poly)) :
    List (Nat × Poly) → Option (List Poly)
  | [] => some []
  | s :: rest =>
    match env.getD s.1 none, products env rest with
    | some q, some ps => some (polyMul s.2 q :: ps)
    | _, _ => none

def evalCombo (env : Array (Option Poly)) (ss : List (Nat × Poly)) : Option Poly :=
  (products env ss).map mergeAll

def checkSteps (env : Array (Option Poly)) : List Step → Option (Array (Option Poly))
  | [] => some env
  | s :: rest =>
    match evalCombo env s.summands with
    | none => none
    | some v =>
      if stepEq v s.concl && s.idx < env.size
      then checkSteps (env.set! s.idx (some s.concl)) rest
      else none

/-- A certificate, parsed. -/
structure Cert where
  axioms : List (Nat × Poly)
  steps  : List Step
  target : Poly

/-- Parses a certificate with a given tokenizer.  Soundness does not depend on
    the tokenizer: axioms, steps and target all come from the same token list,
    and the checks relate them to the circuit and the specification. -/
def parseCertWith (tok : String → List Int) (cert : String) : Cert :=
  let ts    := tok cert
  let fuel  := ts.length
  let axs   := parseAxioms fuel ts
  let stps  := parseSteps fuel axs.2
  { axioms := axs.1, steps := stps.1, target := (parsePoly stps.2).1 }

/-- The tokenizer of the compiled checker: the library's splitting and number
    parsing, which run as part of the Lean binary instead of one interpreted
    call per character -- 2.5 s instead of 24 s on a 59 MB certificate.  It
    agrees with `tokenize` on the certificates AMulet and TalisMan emit, which
    consist of numbers separated by single spaces; on other strings the two may
    differ, which affects only which certificates are accepted. -/
def tokenizeFast (s : String) : List Int := (s.splitOn " ").filterMap String.toInt?

/-- Tokenizes the certificate once.  Callers that need several of its parts
    (`checkAll`, `checkSpec`) parse once and pass the result on. -/
def parseCert (cert : String) : Cert := parseCertWith tokenizeFast cert

/-- The same with the structural `tokenize`, which the kernel can reduce
    (`String.splitOn` is defined by well-founded recursion). -/
def parseCertK (cert : String) : Cert := parseCertWith tokenize cert

/-- The target must be the conclusion of the **last** step, not merely equal to
    something in the environment.

    Scanning the environment would accept a target that coincides with an axiom,
    i.e. that was never derived at all -- sound, since axioms vanish too, but not
    the statement wanted for a multiplier, which is that the specification
    *follows from* the gate constraints.  It is also the whole cost of the final
    phase: the scan renormalises every accumulated polynomial (22k of them at
    32 bits) where this is one comparison.

    Verified to hold for every certificate AMulet emits, at all three
    granularities -- including `-p3`, whose proof is a single step. -/
def checkParsed (pc : Cert) : Bool :=
  match pc.steps.getLast? with
  | none => false
  | some last =>
    if !polyEq last.concl pc.target then false else
    match checkSteps (install (emptyEnv ((pc.steps.foldl (fun a s => max a s.idx)
            (pc.axioms.foldl (fun a x => max a x.1) 0)) + 1)) pc.axioms) pc.steps with
    | none => false
    | some _ => true

def checkCert (cert : String) : Bool := checkParsed (parseCert cert)

/-- `checkCert` for kernel reduction (`decide`). -/
def checkCertK (cert : String) : Bool := checkParsed (parseCertK cert)

end PacSat
