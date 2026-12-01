/-
Soundness of the reflective checker.

The argument is exactly the informal one:

  * the polynomial encoding matches the AIG, so every axiom vanishes under the
    assignment induced by evaluating the circuit;
  * each checked step's conclusion is a linear combination -- with polynomial
    cofactors -- of polynomials that vanish, so it vanishes too;
  * the specification is the conclusion of the last step, so it vanishes.

Only the middle bullet is proved here; the first is the encoding layer
(`gate_<i>` in the replay backend) and the last is `checkCert`'s last-step
anchor.

The Booleanness of circuit signals enters at exactly one point: `sortMono`
dedupes, so `normalize` preserves evaluation only for valuations satisfying
`Idem`, i.e. `σ v * σ v = σ v`.  For `σ v = β (signal v)` that is `beta_mul_self`.
-/
import PacSat.Basic
import PacSat.Reflect
import Mathlib.Algebra.BigOperators.Group.List.Basic

namespace PacSat

variable {S : Type} [CommRing S] {σ : Nat → S}

/-- Value of a monomial: the product of its variables. -/
def evalMono (σ : Nat → S) (m : Mono) : S := (m.map σ).prod

/-- Value of a polynomial. -/
def evalPoly (σ : Nat → S) (p : Poly) : S :=
  (p.map (fun t => (t.1 : S) * evalMono σ t.2)).sum

/-- The valuation takes idempotent values.  True of `fun v => β (signal v)`;
    this is where the Booleanness of circuit signals is used. -/
def Idem (σ : Nat → S) : Prop := ∀ v, σ v * σ v = σ v

/-- Any valuation that factors through `β` is idempotent — the general form of
    the one Boolean fact the pipeline needs. -/
theorem idem_beta (f : Nat → Bool) : Idem (fun v => (β (f v) : S)) := by
  intro v
  cases h : f v <;> simp [h, β]

@[simp] theorem evalMono_nil : evalMono σ [] = 1 := rfl
@[simp] theorem evalMono_cons (x m) : evalMono σ (x :: m) = σ x * evalMono σ m := rfl
@[simp] theorem evalPoly_nil : evalPoly σ [] = 0 := rfl
@[simp] theorem evalPoly_cons (t p) :
    evalPoly σ (t :: p) = (t.1 : S) * evalMono σ t.2 + evalPoly σ p := rfl

/-- Component-wise variant: avoids leaving `(c, m).1` projections behind. -/
theorem evalPoly_cons' (c : Int) (m : Mono) (p : Poly) :
    evalPoly σ ((c, m) :: p) = (c : S) * evalMono σ m + evalPoly σ p := rfl

theorem evalMono_append (a b : Mono) :
    evalMono σ (a ++ b) = evalMono σ a * evalMono σ b := by
  induction a with
  | nil => simp
  | cons x xs ih => simp [ih, mul_assoc]

/-! ### Normalisation preserves value -/

theorem evalMono_insertSorted (h : Idem σ) (x : Nat) (m : Mono) :
    evalMono σ (insertSorted x m) = σ x * evalMono σ m := by
  induction m with
  | nil => simp [insertSorted]
  | cons y ys ih =>
    by_cases hxy : x < y
    · simp [insertSorted, hxy]
    · by_cases hxy' : x == y
      · have : x = y := by simpa using hxy'
        subst this
        simp [insertSorted, ← mul_assoc, h x]
      · simp only [insertSorted, if_neg hxy, if_neg hxy', evalMono_cons, ih]
        ring

theorem evalMono_foldr_insertSorted (h : Idem σ) (m : Mono) :
    evalMono σ (m.foldr insertSorted []) = evalMono σ m := by
  induction m with
  | nil => rfl
  | cons x xs ih =>
    show evalMono σ (insertSorted x (List.foldr insertSorted [] xs)) = _
    rw [evalMono_insertSorted h]
    exact congrArg _ ih

theorem evalMono_reverse (m : Mono) : evalMono σ m.reverse = evalMono σ m := by
  simp [evalMono, List.map_reverse, List.prod_reverse]

theorem evalMono_sortMono (h : Idem σ) (m : Mono) :
    evalMono σ (sortMono m) = evalMono σ m := by
  unfold sortMono
  split
  · rfl
  · split
    · exact evalMono_reverse m
    · exact evalMono_foldr_insertSorted h m

/-- A variable kept once where both monomials have it: `x * x = x`. -/
theorem evalMono_monMergeFuel (h : Idem σ) :
    ∀ (f : Nat) (a b : Mono),
      evalMono σ (monMergeFuel f a b) = evalMono σ a * evalMono σ b
  | 0, a, b => by simp [monMergeFuel, evalMono_append]
  | _+1, [], b => by simp [monMergeFuel]
  | _+1, x :: xs, [] => by simp [monMergeFuel]
  | f+1, x :: xs, y :: ys => by
    have ih := evalMono_monMergeFuel h f
    by_cases hxy : x < y
    · simp only [monMergeFuel, if_pos hxy, evalMono_cons, ih]; ring
    · by_cases hyx : y < x
      · simp only [monMergeFuel, if_neg hxy, if_pos hyx, evalMono_cons, ih]; ring
      · have hxy' : x = y := by omega
        subst hxy'
        simp only [monMergeFuel, if_neg hxy, evalMono_cons, ih]
        linear_combination (-(evalMono σ xs * evalMono σ ys)) * h x

theorem evalMono_monMul (h : Idem σ) (a b : Mono) :
    evalMono σ (monMul a b) = evalMono σ a * evalMono σ b :=
  evalMono_monMergeFuel h _ a b

theorem evalPoly_append (a b : Poly) :
    evalPoly σ (a ++ b) = evalPoly σ a + evalPoly σ b := by
  induction a with
  | nil => simp
  | cons t ts ih => simp [ih, add_assoc]

theorem evalPoly_perm {p q : Poly} (hpq : p.Perm q) :
    evalPoly σ p = evalPoly σ q :=
  (hpq.map _).sum_eq

theorem evalPoly_combineGo : ∀ (l : Poly) (c : Int) (m : Mono) (acc : Poly),
    evalPoly σ (combineGo l c m acc)
      = evalPoly σ acc + (c : S) * evalMono σ m + evalPoly σ l
  | [], c, m, acc => by
    rw [combineGo, evalPoly_perm (List.reverse_perm _)]
    by_cases h0 : c == 0
    · have hc : c = 0 := by simpa using h0
      simp [hc]
    · simp only [h0, Bool.false_eq_true, if_false, evalPoly_cons', evalPoly_nil]; ring
  | (c2, m2) :: rest, c, m, acc => by
    rw [combineGo]
    by_cases hm : m2 == m
    · have hmm : m2 = m := by simpa using hm
      subst hmm
      simp only [hm, if_true, evalPoly_combineGo rest, evalPoly_cons']; push_cast; ring
    · simp only [hm, Bool.false_eq_true, if_false, evalPoly_combineGo rest, evalPoly_cons']
      by_cases h0 : c == 0
      · have hc : c = 0 := by simpa using h0
        simp only [hc, beq_self_eq_true, if_true]; push_cast; ring
      · simp only [h0, Bool.false_eq_true, if_false, evalPoly_cons']; ring

theorem evalPoly_combineAdjacent (p : Poly) :
    evalPoly σ (combineAdjacent p) = evalPoly σ p := by
  cases p with
  | nil => rfl
  | cons t ts =>
    obtain ⟨c, m⟩ := t
    rw [combineAdjacent, evalPoly_combineGo, evalPoly_nil, zero_add, evalPoly_cons']

theorem evalPoly_map_sortMono (h : Idem σ) (p : Poly) :
    evalPoly σ (p.map (fun t => (t.1, sortMono t.2))) = evalPoly σ p := by
  induction p with
  | nil => rfl
  | cons t ts ih => simp [evalMono_sortMono h, ih]

/-! ### The merge sort permutes

`msort` computes `List.mergeSort` (`msort_eq_msortImpl`), so the library's
permutation lemma applies. -/

theorem msort_perm {α : Type} (le : α → α → Bool) (l : List α) : (msort le l).Perm l := by
  rw [show msort le l = l.mergeSort le from congrFun (congrFun (congrFun msort_eq_msortImpl α) le) l]
  exact List.mergeSort_perm l le

theorem evalPoly_normalize (h : Idem σ) (p : Poly) :
    evalPoly σ (normalize p) = evalPoly σ p := by
  rw [normalize, evalPoly_combineAdjacent,
      evalPoly_perm (msort_perm _ _), evalPoly_map_sortMono h]

/-! ### The polynomial operations are ring operations on values -/

/-- `monLt` is a strict total order on monomials, so two monomials neither of
    which precedes the other are equal.  `mergeAdd` needs this: when it merges
    two head terms it must know their monomials agree. -/
theorem monLt_eq_of_not_lt : ∀ {a b : Mono}, monLt a b = false → monLt b a = false → a = b
  | [], [], _, _ => rfl
  | [], _ :: _, h, _ => by simp [monLt] at h
  | _ :: _, [], _, h => by simp [monLt] at h
  | x :: xs, y :: ys, h1, h2 => by
    by_cases hxy : x = y
    · subst hxy
      simp [monLt] at h1 h2
      exact congrArg _ (monLt_eq_of_not_lt h1 h2)
    · exfalso
      simp [monLt, hxy, Ne.symm hxy] at h1 h2
      omega

/-- `mergeAdd` carries fuel so that it is structural (and so the kernel can
    unfold it).  The fuel it is given is always enough, but the proof never has
    to say so: running out returns `as ++ bs`, whose value is exactly the sum
    the lemma claims. -/
theorem evalPoly_reverseAux (a b : Poly) :
    evalPoly σ (a.reverseAux b) = evalPoly σ a + evalPoly σ b := by
  rw [List.reverseAux_eq, evalPoly_append, evalPoly_perm (List.reverse_perm _)]

theorem evalPoly_mergeAddFuel : ∀ (f : Nat) (a b acc : Poly),
    evalPoly σ (mergeAddFuel f a b acc) = evalPoly σ acc + evalPoly σ a + evalPoly σ b
  | 0, a, b, acc => by rw [mergeAddFuel, evalPoly_reverseAux, evalPoly_append, add_assoc]
  | n+1, [], bs, acc => by
    rw [show mergeAddFuel (n+1) [] bs acc = acc.reverseAux bs from rfl, evalPoly_reverseAux]
    simp
  | n+1, (c1, m1) :: as, [], acc => by
    rw [show mergeAddFuel (n+1) ((c1, m1) :: as) [] acc = acc.reverseAux ((c1, m1) :: as)
      from rfl, evalPoly_reverseAux]
    simp
  | f+1, (c1, m1) :: as, (c2, m2) :: bs, acc => by
    have ih : ∀ x y z : Poly,
        evalPoly σ (mergeAddFuel f x y z) = evalPoly σ z + evalPoly σ x + evalPoly σ y :=
      fun x y z => evalPoly_mergeAddFuel f x y z
    by_cases h1 : monLt m1 m2
    · simp only [mergeAddFuel, h1, if_true, ih, evalPoly_cons']; ring
    · have h1' : monLt m1 m2 = false := by simpa using h1
      by_cases h2 : monLt m2 m1
      · simp only [mergeAddFuel, h1', h2, Bool.false_eq_true, if_false, if_true, ih,
          evalPoly_cons']; ring
      · have h2' : monLt m2 m1 = false := by simpa using h2
        have hm : m1 = m2 := monLt_eq_of_not_lt h1' h2'
        subst hm
        by_cases h0 : c1 + c2 = 0
        · have hc : (c1 : S) + (c2 : S) = 0 := by
            exact_mod_cast congrArg (fun z : Int => (z : S)) h0
          simp only [mergeAddFuel, h1', h2', h0, Bool.false_eq_true, if_false, beq_self_eq_true,
            if_true, ih, evalPoly_cons']
          linear_combination (-(evalMono σ m1)) * hc
        · have h0' : (c1 + c2 == 0) = false := by simpa using h0
          simp only [mergeAddFuel, h1', h2', h0', Bool.false_eq_true, if_false, ih,
            evalPoly_cons']
          push_cast; ring

theorem evalPoly_mergeAdd (a b : Poly) :
    evalPoly σ (mergeAdd a b) = evalPoly σ a + evalPoly σ b := by
  rw [mergeAdd, evalPoly_mergeAddFuel, evalPoly_nil, zero_add]

theorem evalPoly_map_scale (h : Idem σ) (c : Int) (m : Mono) (b : Poly) :
    evalPoly σ (b.map (fun u => (c * u.1, monMul m u.2)))
      = (c : S) * evalMono σ m * evalPoly σ b := by
  induction b with
  | nil => simp
  | cons u us ihb =>
    obtain ⟨d, n⟩ := u
    simp only [List.map_cons, evalPoly_cons', ihb, evalMono_monMul h]
    push_cast; ring

theorem evalPoly_sortTerms (h : Idem σ) (p : Poly) :
    evalPoly σ (sortTerms p) = evalPoly σ p := evalPoly_map_sortMono h p

theorem evalPoly_products (h : Idem σ) (a b : Poly) :
    evalPoly σ (a.foldr (fun t acc => b.map (fun u => (t.1 * u.1, monMul t.2 u.2)) ++ acc) [])
      = evalPoly σ a * evalPoly σ b := by
  induction a with
  | nil => simp
  | cons t ts ih =>
    obtain ⟨c, m⟩ := t
    simp only [List.foldr_cons, evalPoly_append, ih, evalPoly_cons',
               evalPoly_map_scale h]
    ring

theorem evalPoly_polyMul (h : Idem σ) (a b : Poly) :
    evalPoly σ (polyMul a b) = evalPoly σ a * evalPoly σ b := by
  rw [polyMul, evalPoly_normalize h, evalPoly_products h, evalPoly_sortTerms h,
    evalPoly_sortTerms h]

theorem polyEq_sound (h : Idem σ) {a b : Poly} (hab : polyEq a b = true) :
    evalPoly σ a = evalPoly σ b := by
  have : normalize a = normalize b := by simpa [polyEq] using hab
  rw [← evalPoly_normalize h a, ← evalPoly_normalize h b, this]

theorem stepEq_sound (h : Idem σ) {v c : Poly} (hvc : stepEq v c = true) :
    evalPoly σ v = evalPoly σ c := by
  have : v = normalize c := by simpa [stepEq] using hvc
  rw [this, evalPoly_normalize h c]

/-! ### Soundness of the step replay

The invariant: every polynomial installed in the environment vanishes at `σ`.
Axioms establish it, each checked step preserves it, and the specification is
the conclusion of the last step. -/

/-- Every polynomial recorded in the environment vanishes at `σ`. -/
def EnvVanishes (σ : Nat → S) (env : Array (Option Poly)) : Prop :=
  ∀ i q, env.getD i none = some q → evalPoly σ q = 0

theorem products_sound (h : Idem σ) {env : Array (Option Poly)}
    (hv : EnvVanishes σ env) :
    ∀ (ss : List (Nat × Poly)) (ps : List Poly), products env ss = some ps →
      ∀ p ∈ ps, evalPoly σ p = 0 := by
  intro ss
  induction ss with
  | nil => intro ps hps; simp only [products, Option.some.injEq] at hps; subst hps; simp
  | cons s rest ih =>
    intro ps hps
    rcases hq : env.getD s.1 none with _ | q
    · rw [products, hq] at hps; simp at hps
    · rcases hr : products env rest with _ | qs
      · rw [products, hq, hr] at hps; simp at hps
      · rw [products, hq, hr] at hps
        simp only [Option.some.injEq] at hps
        subst hps
        intro p hp
        rcases List.mem_cons.1 hp with rfl | hp
        · rw [evalPoly_polyMul h, hv _ _ hq, mul_zero]
        · exact ih _ hr p hp

theorem mergePairs_vanish :
    ∀ ps : List Poly, (∀ p ∈ ps, evalPoly σ p = 0) → ∀ p ∈ mergePairs ps, evalPoly σ p = 0
  | a :: b :: rest, hps, p, hp => by
    rw [mergePairs] at hp
    rcases List.mem_cons.1 hp with rfl | hp
    · rw [evalPoly_mergeAdd, hps a (by simp), hps b (by simp), add_zero]
    · exact mergePairs_vanish rest (fun q hq => hps q (by simp [hq])) p hp
  | [], hps, p, hp => by simp [mergePairs] at hp
  | [a], hps, p, hp => hps p (by simpa [mergePairs] using hp)

theorem foldr_mergeAdd_vanish :
    ∀ ps : List Poly, (∀ p ∈ ps, evalPoly σ p = 0) → evalPoly σ (ps.foldr mergeAdd []) = 0
  | [], _ => by simp
  | q :: qs, hps => by
    rw [List.foldr_cons, evalPoly_mergeAdd, hps q (by simp),
      foldr_mergeAdd_vanish qs (fun r hr => hps r (by simp [hr])), add_zero]

theorem mergeAllFuel_vanish :
    ∀ (f : Nat) (ps : List Poly), (∀ p ∈ ps, evalPoly σ p = 0) →
      evalPoly σ (mergeAllFuel f ps) = 0
  | _, [], _ => by simp [mergeAllFuel]
  | _, [p], hps => by simpa [mergeAllFuel] using hps p (by simp)
  | 0, a :: b :: rest, hps => by
    rw [show mergeAllFuel 0 (a :: b :: rest) = (a :: b :: rest).foldr mergeAdd [] from rfl]
    exact foldr_mergeAdd_vanish _ hps
  | f+1, a :: b :: rest, hps => by
    rw [show mergeAllFuel (f+1) (a :: b :: rest) = mergeAllFuel f (mergePairs (a :: b :: rest))
      from rfl]
    exact mergeAllFuel_vanish f _ (mergePairs_vanish _ hps)

theorem evalCombo_sound (h : Idem σ) {env : Array (Option Poly)}
    (hv : EnvVanishes σ env) :
    ∀ (ss : List (Nat × Poly)) (v : Poly), evalCombo env ss = some v →
      evalPoly σ v = 0 := by
  intro ss v hveq
  rcases hps : products env ss with _ | ps
  · simp [evalCombo, hps] at hveq
  · simp only [evalCombo, hps, Option.map_some, Option.some.injEq] at hveq
    subst hveq
    exact mergeAllFuel_vanish _ _ (products_sound h hv ss ps hps)

theorem envVanishes_set {env : Array (Option Poly)} (hv : EnvVanishes σ env)
    (i : Nat) (p : Poly) (hp : evalPoly σ p = 0) :
    EnvVanishes σ (env.set! i (some p)) := by
  intro j q hj
  by_cases hij : j = i
  · subst hij
    by_cases hlt : j < env.size
    · simp [Array.getD, hlt] at hj; subst hj; exact hp
    · exact hv j q (by simpa [Array.getD, hlt] using hj)
  · refine hv j q ?_
    by_cases hlt : j < env.size
    · simpa [Array.getD, hlt, hij, Ne.symm hij] using hj
    · simpa [Array.getD, hlt] using hj

theorem checkSteps_sound (h : Idem σ) :
    ∀ (steps : List Step) {env env' : Array (Option Poly)},
      EnvVanishes σ env → checkSteps env steps = some env' → EnvVanishes σ env' := by
  intro steps
  induction steps with
  | nil =>
      intro env env' hv hc
      simp only [checkSteps, Option.some.injEq] at hc
      subst hc; exact hv
  | cons s rest ih =>
      intro env env' hv hc
      rw [checkSteps] at hc
      split at hc
      · simp at hc
      · rename_i v hcb
        split at hc
        · rename_i hok
          rw [Bool.and_eq_true] at hok
          have hconcl : evalPoly σ s.concl = 0 := by
            rw [← stepEq_sound h hok.1]
            exact evalCombo_sound h hv _ _ hcb
          exact ih (envVanishes_set hv _ _ hconcl) hc
        · simp at hc

/-! ### Assembly -/

theorem envVanishes_empty (n : Nat) : EnvVanishes σ (emptyEnv n) := by
  intro i q hj
  simp [emptyEnv, Array.getD] at hj

theorem envVanishes_install {env : Array (Option Poly)} (hv : EnvVanishes σ env) :
    ∀ (axs : List (Nat × Poly)), (∀ i p, (i, p) ∈ axs → evalPoly σ p = 0) →
      EnvVanishes σ (install env axs) := by
  intro axs
  induction axs generalizing env with
  | nil => intro _; exact hv
  | cons a rest ih =>
      intro hax
      obtain ⟨i, p⟩ := a
      have hstep : EnvVanishes σ (if i < env.size then env.set! i (some p) else env) := by
        by_cases hlt : i < env.size
        · rw [if_pos hlt]; exact envVanishes_set hv i p (hax i p (by simp))
        · rw [if_neg hlt]; exact hv
      exact ih hstep (fun j q hq => hax j q (by simp [hq]))

theorem checkSteps_concl (h : Idem σ) :
    ∀ (steps : List Step) {env env' : Array (Option Poly)},
      EnvVanishes σ env → checkSteps env steps = some env' →
        ∀ s ∈ steps, evalPoly σ s.concl = 0 := by
  intro steps
  induction steps with
  | nil => intro _ _ _ _ s hs; simp at hs
  | cons s rest ih =>
      intro env env' hv hc t ht
      rw [checkSteps] at hc
      split at hc
      · simp at hc
      · rename_i v hcb
        split at hc
        · rename_i hok
          rw [Bool.and_eq_true] at hok
          have hconcl : evalPoly σ s.concl = 0 := by
            rw [← stepEq_sound h hok.1]
            exact evalCombo_sound h hv _ _ hcb
          rcases List.mem_cons.mp ht with rfl | ht'
          · exact hconcl
          · exact ih (envVanishes_set hv _ _ hconcl) hc t ht'
        · simp at hc

/-- The pieces `checkCert` parses out of a certificate. -/
def certAxioms (cert : String) : List (Nat × Poly) := (parseCert cert).axioms

def certSteps (cert : String) : List Step := (parseCert cert).steps

def certTarget (cert : String) : Poly := (parseCert cert).target

/-- **Soundness**, for a parsed certificate. -/
theorem checkParsed_sound (h : Idem σ) (pc : Cert)
    (hax : ∀ i p, (i, p) ∈ pc.axioms → evalPoly σ p = 0)
    (hchk : checkParsed pc = true) :
    evalPoly σ pc.target = 0 := by
  rw [checkParsed] at hchk
  split at hchk
  · simp at hchk
  · rename_i last hlast
    split at hchk
    · simp at hchk
    · rename_i hne
      split at hchk
      · simp at hchk
      · rename_i env' hcs
        have hpe : polyEq last.concl pc.target = true := by simpa using hne
        rw [← polyEq_sound h hpe]
        exact checkSteps_concl h _
          (envVanishes_install (envVanishes_empty _) _ hax) hcs last
          (List.mem_of_getLast? hlast)

/-- **Soundness.**  If the checker accepts, and every axiom polynomial vanishes
    at an idempotent valuation, then the target vanishes there too.

    Combined with the encoding layer -- which says the axioms are exactly the
    gate constraints, and that those vanish under the assignment induced by
    evaluating the circuit -- this says the specification polynomial vanishes on
    every input, which is what a multiplier proof needs. -/
theorem checkCert_sound (h : Idem σ) (cert : String)
    (hax : ∀ i p, (i, p) ∈ certAxioms cert → evalPoly σ p = 0)
    (hchk : checkCert cert = true) :
    evalPoly σ (certTarget cert) = 0 :=
  checkParsed_sound h (parseCert cert) hax hchk

/-- The same for the kernel variant, which tokenizes structurally. -/
theorem checkCertK_sound (h : Idem σ) (cert : String)
    (hax : ∀ i p, (i, p) ∈ (parseCertK cert).axioms → evalPoly σ p = 0)
    (hchk : checkCertK cert = true) :
    evalPoly σ (parseCertK cert).target = 0 :=
  checkParsed_sound h (parseCertK cert) hax hchk

end PacSat
