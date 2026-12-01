/-
R2 -- the bridge from "a polynomial vanishes" to "the circuit multiplies".

`spec_vanishes` (Encode.lean) says the certificate's target polynomial vanishes
at the circuit's valuation, in `ZMod (2^NN)`.  Three things stand between that
and a multiplier statement:

  * the target is opaque data, so it has to be pinned to a *known* polynomial;
  * the identity is modular, so it has to be lifted to `Nat`;
  * the weighted sums have to become bit vector values.

The first is another decidable check (`polyEq (certTarget cert) (specPoly c)`),
in the same style as the axiom match.  The second is a range argument: both
sides are `< 2^NN`, which 2.4 guarantees structurally.  The third is Horner
form -- `specPoly`, `wval` and `BitVec.ofBoolListLE` all recurse the same way,
so the induction lines up and nothing is ever `2^n`-cased.
-/
import PacSat.Encode

namespace PacSat

variable {S : Type} [CommRing S] {σ : Nat → S}

/-! ### Horner values -/

/-- The natural number a list of signal indices denotes, LSB first. -/
def bitsVal (f : Nat → Bool) : List Nat → Nat
  | [] => 0
  | x :: xs => (if f x then 1 else 0) + 2 * bitsVal f xs

/-- The same weighted sum, in the coefficient ring. -/
def wval (σ : Nat → S) : List Nat → S
  | [] => 0
  | x :: xs => σ x + 2 * wval σ xs

theorem bitsVal_lt (f : Nat → Bool) (l : List Nat) : bitsVal f l < 2 ^ l.length := by
  induction l with
  | nil => simp [bitsVal]
  | cons x xs ih =>
    have h2 : (2 : Nat) ^ (x :: xs).length = 2 * 2 ^ xs.length := by
      simp [List.length_cons, pow_succ]; ring
    rw [bitsVal, h2]
    split <;> omega

/-! ### The specification polynomial

Built in Horner form rather than as the flat weighted sum AMulet emits.  It does
not have to match syntactically: `polyEq` normalises, and the check that it
*does* match is `native_decide`'s job. -/

def polyScale (k : Int) (p : Poly) : Poly := p.map (fun t => (k * t.1, t.2))

/-- `x0 + 2*(x1 + 2*(…))`, as a polynomial. -/
def wpoly : List Nat → Poly
  | [] => []
  | x :: xs => (1, [x]) :: polyScale 2 (wpoly xs)

/-- Signal indices of the outputs, LSB first (`lean_sig_idx`: output `j` is
    `2*M + j`). -/
def outIdx (c : Aig) : List Nat := (List.range c.outputs.size).map (fun j => 2 * c.M + j)

/-- `-(output word) + (operand A)*(operand B)` — `build_spec_poly` in `nss.cpp`,
    up to normalisation. -/
def specPoly (c : Aig) : Poly :=
  polyScale (-1) (wpoly (outIdx c)) ++
    polyMul (wpoly c.aBits.toList) (wpoly c.bBits.toList)

theorem evalPoly_polyScale (k : Int) (p : Poly) :
    evalPoly σ (polyScale k p) = (k : S) * evalPoly σ p := by
  induction p with
  | nil => simp [polyScale, evalPoly]
  | cons t ts ih =>
    obtain ⟨cf, m⟩ := t
    simp only [polyScale, List.map_cons, evalPoly_cons'] at *
    rw [ih]
    push_cast
    ring

theorem evalPoly_wpoly (l : List Nat) : evalPoly σ (wpoly l) = wval σ l := by
  induction l with
  | nil => simp [wpoly, wval, evalPoly]
  | cons x xs ih =>
    rw [wpoly, evalPoly_cons', evalPoly_polyScale, ih, wval]
    simp [evalMono]

theorem evalPoly_specPoly (h : Idem σ) (c : Aig) :
    evalPoly σ (specPoly c)
      = - wval σ (outIdx c) + wval σ c.aBits.toList * wval σ c.bBits.toList := by
  rw [specPoly, evalPoly_append, evalPoly_polyScale, evalPoly_polyMul h,
      evalPoly_wpoly, evalPoly_wpoly, evalPoly_wpoly]
  push_cast
  ring

theorem beta_natCast (b : Bool) : (β b : S) = ((if b then 1 else 0 : Nat) : S) := by
  cases b <;> simp [β]

theorem wval_βsig (c : Aig) (i : Nat → Bool) (l : List Nat) :
    wval (βsig (S := S) c i) l = ((bitsVal (c.sig i) l : Nat) : S) := by
  induction l with
  | nil => simp [wval, bitsVal]
  | cons x xs ih =>
    rw [wval, ih, bitsVal, βsig, beta_natCast]
    push_cast
    ring

/-! ### The multiplier statement -/

/-- The output word, as a natural number. -/
def outVal (c : Aig) (i : Nat → Bool) : Nat := bitsVal (c.sig i) (outIdx c)
/-- Operand A, as a natural number. -/
def aVal (c : Aig) (i : Nat → Bool) : Nat := bitsVal (c.sig i) c.aBits.toList
/-- Operand B, as a natural number. -/
def bVal (c : Aig) (i : Nat → Bool) : Nat := bitsVal (c.sig i) c.bBits.toList

/-- Everything the reflective backend checks, plus the two facts that make the
    result a multiplier statement: that the operand layout is sane, and that the
    certificate's target really is the multiplier specification. -/
def checkSpecP (c : Aig) (pc : Cert) (n : Nat) : Bool :=
  checkAllP c pc n && layoutOk c && polyEq pc.target (specPoly c)

/-- Parses the certificate once for all three of its uses. -/
def checkSpec (c : Aig) (cert : String) (n : Nat) : Bool :=
  checkSpecP c (parseCert cert) n

theorem checkSpec_eq (c : Aig) (cert : String) (n : Nat) :
    checkSpec c cert n =
      (checkAll c cert n && layoutOk c && polyEq (certTarget cert) (specPoly c)) := rfl

/-- **The circuit multiplies.**  For every input assignment, the output word is
    the product of the two operands, as natural numbers. -/
theorem is_multiplier_alg (c : Aig) (cert : String) (n : Nat)
    (hchk : checkSpec c cert n = true) (i : Nat → Bool) :
    outVal c i = aVal c i * bVal c i := by
  rw [checkSpec_eq, Bool.and_eq_true, Bool.and_eq_true] at hchk
  obtain ⟨⟨hall, hlay⟩, hpe⟩ := hchk
  -- the layout facts
  rw [layoutOk, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at hlay
  obtain ⟨⟨⟨hab, hn2⟩, hout⟩, -⟩ := hlay
  rw [beq_iff_eq] at hab hn2 hout
  have hnn : c.ninputs = n := by
    rw [checkAll_eq, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at hall
    simpa using hall.1.1.1
  -- the modular identity
  have hvan : evalPoly (βsig (S := ZMod (2 ^ n)) c i) (certTarget cert) = 0 :=
    spec_vanishes c i cert n (two_pow_eq_zero n) hall
  rw [polyEq_sound (idem_βsig c i) hpe, evalPoly_specPoly (idem_βsig c i),
      wval_βsig, wval_βsig, wval_βsig] at hvan
  have hcast : ((aVal c i * bVal c i : Nat) : ZMod (2 ^ n)) = ((outVal c i : Nat) : ZMod (2 ^ n)) := by
    rw [outVal, aVal, bVal]
    push_cast
    linear_combination hvan
  -- the range argument
  have hlen : (outIdx c).length = n := by
    simp [outIdx, hout, hnn]
  have hO : outVal c i < 2 ^ n := by
    rw [outVal, ← hlen]; exact bitsVal_lt _ _
  have hAB : aVal c i * bVal c i < 2 ^ n := by
    have hA := bitsVal_lt (c.sig i) c.aBits.toList
    have hB := bitsVal_lt (c.sig i) c.bBits.toList
    have hsum : c.aBits.toList.length + c.bBits.toList.length = n := by
      simp only [Array.length_toList]; omega
    calc aVal c i * bVal c i
        < 2 ^ c.aBits.toList.length * 2 ^ c.bBits.toList.length :=
          Nat.mul_lt_mul'' hA hB
      _ = 2 ^ n := by rw [← pow_add, hsum]
  have hmod : aVal c i * bVal c i ≡ outVal c i [MOD 2 ^ n] :=
    (ZMod.natCast_eq_natCast_iff _ _ _).1 hcast
  exact (hmod.eq_of_lt_of_lt hAB hO).symm

/-! ### Signed multipliers

`-signed` negates the MSB coefficient of each operand and of the output
(`nss.cpp:24-42`).  In Horner form that is a change to one end of each list:
the recursion is unchanged except at the last (most significant) element, which
flips sign.  Everything downstream follows: the value becomes an `Int`, the
range argument becomes two-sided, and the bit vector form becomes `toInt`. -/

/-- Two's complement value of a list of signal indices, LSB first. -/
def bitsValS (f : Nat → Bool) : List Nat → Int
  | [] => 0
  | [x] => -(if f x then 1 else 0)
  | x :: xs => (if f x then 1 else 0) + 2 * bitsValS f xs

/-- The same, in the coefficient ring. -/
def wvalS (σ : Nat → S) : List Nat → S
  | [] => 0
  | [x] => -σ x
  | x :: xs => σ x + 2 * wvalS σ xs

def wpolyS : List Nat → Poly
  | [] => []
  | [x] => [(-1, [x])]
  | x :: xs => (1, [x]) :: polyScale 2 (wpolyS xs)

/-- `build_spec_poly` with `signed_mult` set, up to normalisation. -/
def specPolyS (c : Aig) : Poly :=
  polyScale (-1) (wpolyS (outIdx c)) ++
    polyMul (wpolyS c.aBits.toList) (wpolyS c.bBits.toList)

/-- Stated for `length = k + 1` rather than `2 ^ (length - 1)`: truncated
    subtraction in the exponent makes every later step harder. -/
theorem bitsValS_bounds (f : Nat → Bool) :
    ∀ (l : List Nat) (k : Nat), l.length = k + 1 →
      -2 ^ k ≤ bitsValS f l ∧ bitsValS f l < 2 ^ k := by
  intro l
  induction l with
  | nil => intro k h; simp at h
  | cons x xs ih =>
    cases xs with
    | nil =>
      intro k h
      simp only [List.length_cons, List.length_nil] at h
      have hk : k = 0 := by omega
      subst hk
      rw [show bitsValS f [x] = -(if f x then 1 else 0) from rfl]
      split <;> norm_num
    | cons y ys =>
      intro k h
      simp only [List.length_cons] at h
      obtain ⟨k', rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
      obtain ⟨hlo, hhi⟩ := ih k' (by simp only [List.length_cons]; omega)
      rw [show bitsValS f (x :: y :: ys)
            = (if f x then 1 else 0) + 2 * bitsValS f (y :: ys) from rfl]
      have hp : (2 : Int) ^ (k' + 1) = 2 * 2 ^ k' := by ring
      split <;> omega

theorem evalPoly_wpolyS (l : List Nat) : evalPoly σ (wpolyS l) = wvalS σ l := by
  induction l with
  | nil => simp [wpolyS, wvalS, evalPoly]
  | cons x xs ih =>
    cases xs with
    | nil => simp [wpolyS, wvalS, evalMono]
    | cons y ys =>
      rw [show wpolyS (x :: y :: ys) = (1, [x]) :: polyScale 2 (wpolyS (y :: ys)) from rfl,
          evalPoly_cons', evalPoly_polyScale, ih,
          show wvalS σ (x :: y :: ys) = σ x + 2 * wvalS σ (y :: ys) from rfl]
      simp [evalMono]

theorem evalPoly_specPolyS (h : Idem σ) (c : Aig) :
    evalPoly σ (specPolyS c)
      = - wvalS σ (outIdx c) + wvalS σ c.aBits.toList * wvalS σ c.bBits.toList := by
  rw [specPolyS, evalPoly_append, evalPoly_polyScale, evalPoly_polyMul h,
      evalPoly_wpolyS, evalPoly_wpolyS, evalPoly_wpolyS]
  push_cast
  ring

theorem wvalS_βsig (c : Aig) (i : Nat → Bool) (l : List Nat) :
    wvalS (βsig (S := S) c i) l = ((bitsValS (c.sig i) l : Int) : S) := by
  induction l with
  | nil => simp [wvalS, bitsValS]
  | cons x xs ih =>
    cases xs with
    | nil =>
      rw [show wvalS (βsig (S := S) c i) [x] = -(βsig (S := S) c i x) from rfl,
          show bitsValS (c.sig i) [x] = -(if c.sig i x then 1 else 0) from rfl, βsig,
          beta_natCast]
      push_cast
      ring
    | cons y ys =>
      rw [show wvalS (βsig (S := S) c i) (x :: y :: ys)
            = βsig (S := S) c i x + 2 * wvalS (βsig (S := S) c i) (y :: ys) from rfl, ih,
          show bitsValS (c.sig i) (x :: y :: ys)
            = (if c.sig i x then 1 else 0) + 2 * bitsValS (c.sig i) (y :: ys) from rfl,
          βsig, beta_natCast]
      push_cast
      ring

/-- The signed output word, as an integer. -/
def outValS (c : Aig) (i : Nat → Bool) : Int := bitsValS (c.sig i) (outIdx c)
/-- Signed operand A. -/
def aValS (c : Aig) (i : Nat → Bool) : Int := bitsValS (c.sig i) c.aBits.toList
/-- Signed operand B. -/
def bValS (c : Aig) (i : Nat → Bool) : Int := bitsValS (c.sig i) c.bBits.toList

/-- The signed counterpart of `checkSpec`.  Also requires a nonempty operand:
    a zero-width signed number has no sign bit. -/
def checkSpecSP (c : Aig) (pc : Cert) (n : Nat) : Bool :=
  checkAllP c pc n && layoutOk c && (0 < c.aBits.size) &&
    polyEq pc.target (specPolyS c)

/-- Parses the certificate once for all three of its uses. -/
def checkSpecS (c : Aig) (cert : String) (n : Nat) : Bool :=
  checkSpecSP c (parseCert cert) n

theorem checkSpecS_eq (c : Aig) (cert : String) (n : Nat) :
    checkSpecS c cert n =
      (checkAll c cert n && layoutOk c && (0 < c.aBits.size) &&
        polyEq (certTarget cert) (specPolyS c)) := rfl

/-- **The circuit multiplies, signed.**  Both sides land in an interval of
    length `2^NN`, so the congruence is again the equation -- but two-sided:
    `|A*B| ≤ 2^(NN-2)` and `|O| ≤ 2^(NN-1)`, and `3 * 2^(NN-2) < 2^NN`. -/
theorem is_multiplier_signed (c : Aig) (cert : String) (n : Nat)
    (hchk : checkSpecS c cert n = true) (i : Nat → Bool) :
    outValS c i = aValS c i * bValS c i := by
  rw [checkSpecS_eq, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at hchk
  obtain ⟨⟨⟨hall, hlay⟩, hpos⟩, hpe⟩ := hchk
  rw [layoutOk, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at hlay
  obtain ⟨⟨⟨hab, hn2⟩, hout⟩, -⟩ := hlay
  rw [beq_iff_eq] at hab hn2 hout
  rw [decide_eq_true_eq] at hpos
  have hnn : c.ninputs = n := by
    rw [checkAll_eq, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at hall
    simpa using hall.1.1.1
  -- widths
  obtain ⟨p, hp⟩ : ∃ p, c.aBits.size = p + 1 := ⟨c.aBits.size - 1, by omega⟩
  have hqa : c.aBits.toList.length = p + 1 := by simpa using hp
  have hqb : c.bBits.toList.length = p + 1 := by simp [← hab, hp]
  have hlen : (outIdx c).length = 2 * p + 2 := by
    simp only [outIdx, List.length_map, List.length_range]
    omega
  have hn : n = 2 * p + 2 := by omega
  -- work in `bitsValS` terms throughout, so the product stays one atom
  simp only [outValS, aValS, bValS]
  -- the modular identity
  have hvan : evalPoly (βsig (S := ZMod (2 ^ n)) c i) (certTarget cert) = 0 :=
    spec_vanishes c i cert n (two_pow_eq_zero n) hall
  rw [polyEq_sound (idem_βsig c i) hpe, evalPoly_specPolyS (idem_βsig c i),
      wvalS_βsig, wvalS_βsig, wvalS_βsig] at hvan
  have hcast : ((bitsValS (c.sig i) c.aBits.toList * bitsValS (c.sig i) c.bBits.toList : Int)
        : ZMod (2 ^ n))
      = ((bitsValS (c.sig i) (outIdx c) : Int) : ZMod (2 ^ n)) := by
    push_cast
    linear_combination hvan
  -- two-sided ranges
  obtain ⟨hAlo, hAhi⟩ := bitsValS_bounds (c.sig i) c.aBits.toList p hqa
  obtain ⟨hBlo, hBhi⟩ := bitsValS_bounds (c.sig i) c.bBits.toList p hqb
  obtain ⟨hOlo, hOhi⟩ := bitsValS_bounds (c.sig i) (outIdx c) (2 * p + 1) (by omega)
  have habs : |bitsValS (c.sig i) c.aBits.toList * bitsValS (c.sig i) c.bBits.toList|
      ≤ 2 ^ p * 2 ^ p := by
    rw [abs_mul]
    exact Int.mul_le_mul (by rw [abs_le]; exact ⟨hAlo, le_of_lt hAhi⟩)
      (by rw [abs_le]; exact ⟨hBlo, le_of_lt hBhi⟩) (abs_nonneg _) (by positivity)
  rw [abs_le] at habs
  -- congruent, and closer together than the modulus
  have hdvd : ((2 ^ n : Nat) : Int) ∣
      (bitsValS (c.sig i) (outIdx c)
        - bitsValS (c.sig i) c.aBits.toList * bitsValS (c.sig i) c.bBits.toList) :=
    (ZMod.intCast_eq_intCast_iff_dvd_sub _ _ _).1 hcast
  have hpow : ((2 ^ n : Nat) : Int) = 2 ^ p * 2 ^ p * 4 := by
    rw [hn]; push_cast
    rw [show 2 * p + 2 = p + p + 2 by ring, pow_add, pow_add]
    ring
  have hO2 : (2 : Int) ^ (2 * p + 1) = 2 ^ p * 2 ^ p * 2 := by
    rw [show 2 * p + 1 = p + p + 1 by ring, pow_add, pow_add]
    ring
  have hzero : bitsValS (c.sig i) (outIdx c)
      - bitsValS (c.sig i) c.aBits.toList * bitsValS (c.sig i) c.bBits.toList = 0 := by
    refine Int.eq_zero_of_abs_lt_dvd hdvd ?_
    rw [abs_lt, hpow]
    have h2 : (0 : Int) < 2 ^ p * 2 ^ p := by positivity
    rw [hO2] at hOlo hOhi
    omega
  omega

/-! ### The `BitVec` presentation

`BitVec.ofBoolListLE` recurses by `concat`, and `toNat_concat` is
`toNat (concat x b) = 2 * x.toNat + b.toNat` — the same Horner step as
`bitsVal`.  So the bridge is one induction, linear in the width.  The naive
route, case-splitting per bit, is `2^n` and dies around 16 bits. -/

theorem toNat_ofBoolListLE_map (f : Nat → Bool) (idx : List Nat) :
    (BitVec.ofBoolListLE (idx.map f)).toNat = bitsVal f idx := by
  induction idx with
  | nil => simp [BitVec.ofBoolListLE, bitsVal]
  | cons x xs ih =>
    rw [List.map_cons, BitVec.ofBoolListLE, BitVec.toNat_concat, ih, bitsVal]
    cases f x <;> simp <;> omega

/-- **The circuit multiplies**, as bit vectors.  The widths are those of the
    operand and output index lists, so no casts are involved. -/
theorem is_multiplier_bv (c : Aig) (cert : String) (n : Nat)
    (hchk : checkSpec c cert n = true) (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx c).map (c.sig i))).toNat
      = (BitVec.ofBoolListLE (c.aBits.toList.map (c.sig i))).toNat
        * (BitVec.ofBoolListLE (c.bBits.toList.map (c.sig i))).toNat := by
  rw [toNat_ofBoolListLE_map, toNat_ofBoolListLE_map, toNat_ofBoolListLE_map]
  exact is_multiplier_alg c cert n hchk i

/-! ### The signed `BitVec` presentation

`toInt` differs from `toNat` by `2^w` exactly when the msb is set, and the msb
of an `ofBoolListLE` is the last element of the list — so the signed bridge is
the unsigned one plus one correction term. -/

theorem bitsValS_eq_bitsVal (f : Nat → Bool) (l : List Nat) (h : l ≠ []) :
    bitsValS f l = (bitsVal f l : Int) - (if f (l.getLast h) then 2 ^ l.length else 0) := by
  induction l with
  | nil => simp at h
  | cons x xs ih =>
    cases xs with
    | nil =>
      rw [show bitsValS f [x] = -(if f x then 1 else 0) from rfl]
      simp only [bitsVal, List.getLast_singleton, List.length_cons, List.length_nil]
      split_ifs <;> norm_num
    | cons y ys =>
      have hne : (y :: ys) ≠ [] := by simp
      rw [show bitsValS f (x :: y :: ys)
            = (if f x then 1 else 0) + 2 * bitsValS f (y :: ys) from rfl, ih hne,
          show bitsVal f (x :: y :: ys)
            = (if f x then 1 else 0) + 2 * bitsVal f (y :: ys) from rfl,
          List.getLast_cons hne]
      simp only [List.length_cons, pow_succ]
      push_cast
      split_ifs <;> ring

theorem msb_ofBoolListLE_map (f : Nat → Bool) (idx : List Nat) (h : idx ≠ []) :
    (BitVec.ofBoolListLE (idx.map f)).msb = f (idx.getLast h) := by
  have hlen : 0 < idx.length := List.length_pos_of_ne_nil h
  rw [BitVec.msb_eq_getLsbD_last, BitVec.getLsbD_ofBoolListLE,
      List.getD_eq_getElem?_getD, List.getElem?_map]
  simp only [List.length_map]
  rw [List.getElem?_eq_getElem (by omega), List.getLast_eq_getElem]
  simp

theorem toInt_ofBoolListLE_map (f : Nat → Bool) (idx : List Nat) (h : idx ≠ []) :
    (BitVec.ofBoolListLE (idx.map f)).toInt = bitsValS f idx := by
  rw [BitVec.toInt_eq_msb_cond, toNat_ofBoolListLE_map, msb_ofBoolListLE_map f idx h,
      bitsValS_eq_bitsVal f idx h]
  simp only [List.length_map]
  split <;> simp

/-- The three lists are nonempty — needed for the signed bridge, since a
    zero-width number has no sign bit.  `checkSpecS` already implies it. -/
theorem checkSpecS_ne_nil (c : Aig) (cert : String) (n : Nat)
    (hchk : checkSpecS c cert n = true) :
    outIdx c ≠ [] ∧ c.aBits.toList ≠ [] ∧ c.bBits.toList ≠ [] := by
  rw [checkSpecS_eq, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at hchk
  obtain ⟨⟨⟨-, hlay⟩, hpos⟩, -⟩ := hchk
  rw [layoutOk, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at hlay
  obtain ⟨⟨⟨hab, hn2⟩, hout⟩, -⟩ := hlay
  rw [beq_iff_eq] at hab hn2 hout
  rw [decide_eq_true_eq] at hpos
  refine ⟨?_, ?_, ?_⟩
  · apply List.ne_nil_of_length_pos
    simp only [outIdx, List.length_map, List.length_range]
    omega
  · apply List.ne_nil_of_length_pos; simpa using hpos
  · apply List.ne_nil_of_length_pos; simp only [Array.length_toList]; omega

/-- **The circuit multiplies, signed**, as bit vectors. -/
theorem is_multiplier_signed_bv (c : Aig) (cert : String) (n : Nat)
    (hchk : checkSpecS c cert n = true) (i : Nat → Bool) :
    (BitVec.ofBoolListLE ((outIdx c).map (c.sig i))).toInt
      = (BitVec.ofBoolListLE (c.aBits.toList.map (c.sig i))).toInt
        * (BitVec.ofBoolListLE (c.bBits.toList.map (c.sig i))).toInt := by
  obtain ⟨hout, ha, hb⟩ := checkSpecS_ne_nil c cert n hchk
  rw [toInt_ofBoolListLE_map _ _ hout, toInt_ofBoolListLE_map _ _ ha,
      toInt_ofBoolListLE_map _ _ hb]
  exact is_multiplier_signed c cert n hchk i

end PacSat
