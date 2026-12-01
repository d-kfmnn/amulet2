/*------------------------------------------------------------------------*/
/*! \file lean.cpp
    \brief emits the LPAC certificate as a Lean 4 proof

  The emitted file has three layers:

    1. the circuit, transcribed from the AIG as Boolean definitions;
    2. `algebra`, whose hypotheses are the gate constraints and whose proof is
       the certificate replayed one `linear_combination` per rule;
    3. `gate_<i>`, one encoding lemma per AIG node discharging each of those
       hypotheses against the actual circuit, and `spec_holds`, composing them.

  Circuit signals are Boolean, so every polynomial variable appears as `β s`.
  Reducing `β s ^ 2` to `β s` is the only Boolean step a replayed rule needs:
  each rule is a sum of products of two multilinear polynomials, so no atom
  ever reaches exponent 3.  `bool_ring` does exactly that.

  Three axes are exposed for experimental evaluation, on top of the existing
  -p1/-p2/-p3 certificate granularity:

    -lean-steps   one theorem per proof rule, instead of one `have` chain
    -lean-char    discharge the modulus with `reduce_mod_char` (absorbs it into
                  the ring's characteristic) instead of `two_pow_eq_zero`

  Part of AMulet2 : AIG Multiplier Verification Tool.
*/
/*------------------------------------------------------------------------*/
#include "lean.h"

#include <stdio.h>
#include <stdlib.h>

#include <map>
#include <set>
#include <string>

#include "compose.h"
#include "nss.h"
#include "signal_statistics.h"
#include "substitution_engine.h"
/*------------------------------------------------------------------------*/
// ERROR CODES:
static int err_reopen = 74; // could not reopen the input file for the proof
/*------------------------------------------------------------------------*/
int lean_output = 0;
int lean_steps  = 0;
int lean_char   = 0;
int lean_reflect = 0;
/*------------------------------------------------------------------------*/
// Printing modes for polynomials.
static const int NAMED   = 0;  // `β l18`      -- inside `algebra`
static const int CIRCUIT = 1;  // `β (n18 i)`  -- inside the encoding lemmas

// Index of the last conclusion emitted; the algebraic lemma closes on it.
static int last_idx;

// In '-lean-steps' the rules become standalone theorems, so a rule has to
// restate the conclusions it cites rather than inheriting them from context.
// `live` keeps a copy of every conclusion still referable, freed on the
// deletion rules exactly where AMulet frees its own.
static std::map<int, Polynomial*> live;

// Applications of those theorems, buffered because they belong after every
// rule has been emitted but before the footer.
static FILE * assembly;

// Signals occurring in the rule currently being emitted.
static std::set<std::string> step_vars;
/*------------------------------------------------------------------------*/

// Output gates carry `M-i-1` as their number, which is <= 0; their position in
// the output word is the index in their name (`s3` -> 3).
static int lean_out_idx(const char * name) { return atoi(name+1); }

// A single injective index for every signal: the AIGER literal for inputs and
// internal gates, and 2*M + j for output j (whose `num` is <= 0).
static unsigned lean_sig_idx(const Var * v) {
  const char * n = v->get_name();
  if (n[0] == 's') return 2*M + lean_out_idx(n);
  return v->get_num();
}

// Numeric serialisation for the reflective checker.  A polynomial is
// `<nterms> [<coeff> <nvars> <var>*]*`; everything is a decimal integer, so the
// Lean side is a whitespace tokenizer and `String.toInt?`.
static void lean_write_poly(FILE * file, const Polynomial * p) {
  size_t n = 0;
  if (p) for (size_t i = 0; i < p->size(); i++)
    if (mpz_sgn(p->get_mon(i)->coeff)) n++;

  fprintf(file, " %zu", n);
  if (!p) return;
  for (size_t i = 0; i < p->size(); i++) {
    Monomial * m = p->get_mon(i);
    if (!mpz_sgn(m->coeff)) continue;
    fputs(" ", file);
    mpz_out_str(file, 10, m->coeff);

    unsigned k = 0;
    for (const Term * t = m->get_term(); t; t = t->get_rest()) k++;
    fprintf(file, " %u", k);
    for (const Term * t = m->get_term(); t; t = t->get_rest())
      fprintf(file, " %u", lean_sig_idx(t->get_var()));
  }
}

// The AIG itself, in the same numeric form:
//   <ninputs> <nands> [<rhs0> <rhs1>]* <nouts> <literal>*
// Emitting `#[(10,2), ...]` instead would put every AND node back into the
// elaborator as a term, which is the cost this backend exists to avoid.
static std::string lean_aig_string() {
  std::string res;
  char buf[64];

  #define APPEND(...) \
    do { snprintf(buf, sizeof buf, __VA_ARGS__); res += buf; } while (0)

  APPEND("%u %u", NN, M-1-NN);
  for (unsigned i = NN; i < M-1; i++) {
    Gate * n = gates[i];
    aiger_and * a = n ? is_model_and(n->get_var_num()) : 0;
    if (a) APPEND(" %u %u", a->rhs0, a->rhs1);
    else   res += " 0 0";   // never happens on a parsed AIGER; keeps the
                            // node numbering contiguous if it ever does
  }
  APPEND(" %u", NN);
  for (unsigned j = 0; j < NN; j++) APPEND(" %u", slit(j));

  // Operand layout.  AIGER does not record which inputs form which operand;
  // AMulet works it out (a0/ainc, b0/binc) because AOKI benchmarks interleave
  // them, so it has to be carried across explicitly.
  APPEND(" %u", NN/2);
  for (unsigned i = 0; i < NN/2; i++)
    APPEND(" %u", gates[a0+i*ainc]->get_var_num());
  APPEND(" %u", NN/2);
  for (unsigned j = 0; j < NN/2; j++)
    APPEND(" %u", gates[b0+j*binc]->get_var_num());

  #undef APPEND

  return res;
}

// The operand layout, as two Lean array literals.  AIGER records no notion of
// an operand, so this is the one thing about the circuit that cannot be
// recovered from the file's bytes and has to be carried across explicitly
// (FINDINGS.md, "The operand layout has to be carried across").
static void lean_write_layout(FILE * file) {
  fputs("/-! ### The operand layout, which the AIGER format does not record -/\n\n", file);
  fputs("def aBits : Array Nat := #[", file);
  for (unsigned i = 0; i < NN/2; i++)
    fprintf(file, "%s%u", i ? ", " : "", gates[a0+i*ainc]->get_var_num());
  fputs("]\n\n", file);
  fputs("def bBits : Array Nat := #[", file);
  for (unsigned j = 0; j < NN/2; j++)
    fprintf(file, "%s%u", j ? ", " : "", gates[b0+j*binc]->get_var_num());
  fputs("]\n\n", file);
}

// / The AIG that was read, kept across the substitution so that the generated
// / file can talk about it and not only about the rewritten one
static std::string original_aig;

void lean_capture_original_aig() {
  if (!lean_output || !lean_reflect) return;
  original_aig = lean_aig_string();
}

// / Raw bytes of the input AIGER file, as lower-case hex -- independent of
// / anything AMulet's parser made of it, so the generated proof can check the
// / two agree instead of taking the transcription on faith (R6).
static std::string input_file_hex;

void lean_capture_input_file(const char * input_name) {
  if (!lean_output || !lean_reflect) return;

  FILE * file = fopen(input_name, "rb");
  if (!file) die(err_reopen, "cannot reopen '%s' to capture it for the Lean certificate",
    input_name);

  std::string hex;
  int c;
  static const char digits[] = "0123456789abcdef";
  while ((c = fgetc(file)) != EOF) {
    hex += digits[(c >> 4) & 0xf];
    hex += digits[c & 0xf];
  }
  fclose(file);

  input_file_hex = hex;
}

static void lean_write_aig(FILE * file) {
  fputs(lean_aig_string().c_str(), file);
}

// A missing cofactor means 1, not 0.
static void lean_write_cofactor(FILE * file, const Polynomial * p) {
  if (!p) { fputs(" 1 1 0", file); return; }
  lean_write_poly(file, p);
}

static void lean_print_var(FILE * file, const Var * v, int mode) {
  const char * n = v->get_name();
  if (mode == NAMED) { fprintf(file, "\xce\xb2 %s", n); return; }

  if (n[0] == 'l')      fprintf(file, "\xce\xb2 (n%i i)", v->get_num());
  else if (n[0] == 's') fprintf(file, "\xce\xb2 (o%i i)", lean_out_idx(n));
  else                  fprintf(file, "\xce\xb2 (i %i)",  v->get_num());
}

/*------------------------------------------------------------------------*/

static void lean_print_term(FILE * file, const Term * t, int mode) {
  while (t) {
    lean_print_var(file, t->get_var(), mode);
    t = t->get_rest();
    if (t) fputs(" * ", file);
  }
}

/*------------------------------------------------------------------------*/

static void lean_print_mono(
    FILE * file, const Monomial * m, bool lead, int mode) {
  int sign = mpz_sgn(m->coeff);
  if (!sign) return;

  if (lead) { if (sign < 0) fputs("-", file);
  } else fputs(sign > 0 ? " + " : " - ", file);

  mpz_t a;
  mpz_init(a);
  mpz_abs(a, m->coeff);

  Term * t = m->get_term();
  if (t) {
    if (mpz_cmp_si(a, 1) != 0) { mpz_out_str(file, 10, a); fputs(" * ", file); }
    lean_print_term(file, t, mode);
  } else {
    mpz_out_str(file, 10, a);
  }
  mpz_clear(a);
}

/*------------------------------------------------------------------------*/

static void lean_print_poly(FILE * file, const Polynomial * p, int mode) {
  if (!p || p->size() == 0) { fputs("0", file); return; }

  bool lead = 1;
  for (size_t i = 0; i < p->size(); i++) {
    Monomial * m = p->get_mon(i);
    if (!mpz_sgn(m->coeff)) continue;
    lean_print_mono(file, m, lead, mode);
    lead = 0;
  }
  if (lead) fputs("0", file);
}

/*------------------------------------------------------------------------*/
// Bookkeeping for '-lean-steps'.

static void remember(int idx, const Polynomial * p) {
  if (!lean_steps || !p) return;
  std::map<int, Polynomial*>::iterator it = live.find(idx);
  if (it != live.end()) delete(it->second);
  live[idx] = p->copy();
}

static const Polynomial * recall(int idx) {
  std::map<int, Polynomial*>::const_iterator it = live.find(idx);
  return it == live.end() ? 0 : it->second;
}

void lean_forget(int idx) {
  if (!lean_steps) return;
  std::map<int, Polynomial*>::iterator it = live.find(idx);
  if (it == live.end()) return;
  delete(it->second);
  live.erase(it);
}

static void collect_vars(const Polynomial * p) {
  if (!p) return;
  for (size_t i = 0; i < p->size(); i++) {
    const Term * t = p->get_mon(i)->get_term();
    while (t) {
      step_vars.insert(std::string(t->get_var_name()));
      t = t->get_rest();
    }
  }
}

// The signals of the current rule, in canonical gate order so that the binder
// list of a step theorem and its application agree by construction.
static void emit_step_vars(FILE * file) {
  // gates[0..NN-1] inputs, gates[NN..M-2] internal, gates[M-1..] outputs --
  // i.e. plain array order, which is what lean_foreach_signal walks too.
  for (unsigned i = 0; i < num_gates; i++) {
    Gate * g = gates[i];
    if (!g) continue;
    if (!step_vars.count(std::string(g->get_var_name()))) continue;
    fprintf(file, " %s", g->get_var_name());
  }
}

/*------------------------------------------------------------------------*/
// A rule is a conclusion together with a list of (index, cofactor) summands.
// `mod_cof` is set instead when the rule is AMulet's modulo rule.

static void lean_summand(
    FILE * file, int idx, const Polynomial * cofactor, bool first) {
  if (!first) fputs(" + ", file);
  if (cofactor && !cofactor->is_constant_one_poly()) {
    fputs("(", file);
    lean_print_poly(file, cofactor, NAMED);
    fputs(") * ", file);
  }
  fprintf(file, "h%i", idx);
}

static void lean_combination(
    FILE * file, const std::vector<int> & idxs,
    const std::vector<const Polynomial*> & cofs,
    const Polynomial * mod_cof) {
  if (mod_cof) {
    fputs("(", file);
    lean_print_poly(file, mod_cof, NAMED);
    fprintf(file, ") * two_pow_eq_zero %u", NN);
    return;
  }
  for (size_t k = 0; k < idxs.size(); k++)
    lean_summand(file, idxs[k], k < cofs.size() ? cofs[k] : 0, k == 0);
}

static void lean_emit_rule(
    FILE * file, const std::vector<int> & idxs,
    const std::vector<const Polynomial*> & cofs,
    const Polynomial * mod_cof, Polynomial * p) {

  if (lean_reflect) {
    // `1 <idx> <nsummands> [<premise> <cofactor>]* <conclusion>`
    fprintf(file, " 1 %u %zu", poly_idx, idxs.size() + (mod_cof ? 1u : 0u));
    for (size_t k = 0; k < idxs.size(); k++) {
      fprintf(file, " %i", idxs[k]);
      lean_write_cofactor(file, k < cofs.size() ? cofs[k] : 0);
    }
    if (mod_cof) { fputs(" 1", file); lean_write_cofactor(file, mod_cof); }
    lean_write_poly(file, p);
    last_idx = poly_idx;
    p->set_idx(poly_idx++);
    return;
  }

  if (!lean_steps) {
    fprintf(file, "  have h%u : ", poly_idx);
    lean_print_poly(file, p, NAMED);
    fputs(" = (0 : R) := by\n", file);
    if (mod_cof && lean_char) {
      fputs("    reduce_mod_char\n", file);
    } else {
      fputs("    linear_combination (norm := bool_ring) ", file);
      lean_combination(file, idxs, cofs, mod_cof);
      fputs("\n", file);
    }
    last_idx = poly_idx;
    remember(poly_idx, p);
    p->set_idx(poly_idx++);
    return;
  }

  // -lean-steps: a standalone theorem, plus a buffered application of it.
  step_vars.clear();
  collect_vars(p);
  collect_vars(mod_cof);
  for (size_t k = 0; k < cofs.size(); k++) collect_vars(cofs[k]);
  for (size_t k = 0; k < idxs.size(); k++) collect_vars(recall(idxs[k]));

  fprintf(file, "theorem s%u", poly_idx);
  if (!step_vars.empty()) {
    fputs(" (", file);
    emit_step_vars(file);
    fputs(" : Bool)", file);
  }
  for (size_t k = 0; k < idxs.size(); k++) {
    const Polynomial * q = recall(idxs[k]);
    fprintf(file, "\n    (h%i : ", idxs[k]);
    lean_print_poly(file, q, NAMED);
    fputs(" = (0 : R))", file);
  }
  fputs(" :\n    ", file);
  lean_print_poly(file, p, NAMED);
  fputs(" = (0 : R) := by\n", file);
  if (mod_cof && lean_char) {
    fputs("  reduce_mod_char\n", file);
  } else {
    fputs("  linear_combination (norm := bool_ring) ", file);
    lean_combination(file, idxs, cofs, mod_cof);
    fputs("\n", file);
  }

  fprintf(assembly, "  have h%u := s%u", poly_idx, poly_idx);
  if (!step_vars.empty()) emit_step_vars(assembly);
  for (size_t k = 0; k < idxs.size(); k++) fprintf(assembly, " h%i", idxs[k]);
  fputs("\n", assembly);

  last_idx = poly_idx;
  remember(poly_idx, p);
  p->set_idx(poly_idx++);
}

/*------------------------------------------------------------------------*/
// The PAC rules, each reduced to (indices, cofactors, conclusion).

void lean_mod_rule(FILE * file, const Polynomial *p1, Polynomial *p) {
  std::vector<int> idxs;
  std::vector<const Polynomial*> cofs;
  lean_emit_rule(file, idxs, cofs, p1, p);
}

void lean_add_rule(
    FILE * file, const Polynomial *p1, const Polynomial *p2, Polynomial *p) {
  std::vector<int> idxs;
  std::vector<const Polynomial*> cofs;
  idxs.push_back(p1->get_idx()); cofs.push_back(0);
  idxs.push_back(p2->get_idx()); cofs.push_back(0);
  lean_emit_rule(file, idxs, cofs, 0, p);
}

void lean_vector_add_rule(
    FILE * file, std::vector<int> indices, Polynomial * p) {
  std::vector<int> idxs;
  std::vector<const Polynomial*> cofs;
  while (!indices.empty()) {
    idxs.push_back(indices.back()); cofs.push_back(0);
    indices.pop_back();
  }
  lean_emit_rule(file, idxs, cofs, 0, p);
}

void lean_combi_rule(
    FILE * file, const Polynomial *p1, const Polynomial *p2,
    const Polynomial *p3, const Polynomial *p4, Polynomial *p) {
  std::vector<int> idxs;
  std::vector<const Polynomial*> cofs;
  idxs.push_back(p1->get_idx()); cofs.push_back(p2);
  idxs.push_back(p3->get_idx()); cofs.push_back(p4);
  lean_emit_rule(file, idxs, cofs, 0, p);
}

void lean_vector_combi_rule(
    FILE * file, std::vector<int> indices,
    std::vector<const Polynomial*> co_factors, Polynomial * p) {
  std::vector<int> idxs;
  std::vector<const Polynomial*> cofs;
  while (!co_factors.empty()) {
    idxs.push_back(indices.back());   indices.pop_back();
    cofs.push_back(co_factors.back()); co_factors.pop_back();
  }
  lean_emit_rule(file, idxs, cofs, 0, p);
  for (size_t k = 0; k < cofs.size(); k++) delete(cofs[k]);  // owned, as in pac.cpp
}

void lean_mul_rule(
    FILE * file, const Polynomial *p1, const Polynomial *p2, Polynomial *p) {
  std::vector<int> idxs;
  std::vector<const Polynomial*> cofs;
  idxs.push_back(p1->get_idx()); cofs.push_back(p2);
  lean_emit_rule(file, idxs, cofs, 0, p);
}

void lean_nss_rule(
    FILE * file, std::vector<int> indices,
    std::vector<const Polynomial*> co_factors, Polynomial * p) {
  std::vector<int> idxs;
  std::vector<const Polynomial*> cofs;
  while (!co_factors.empty()) {
    idxs.push_back(indices.back());    indices.pop_back();
    cofs.push_back(co_factors.back()); co_factors.pop_back();
  }
  lean_emit_rule(file, idxs, cofs, 0, p);
}

/*------------------------------------------------------------------------*/
// The circuit, transcribed from the AIG.

// An AIGER literal as a Lean Boolean expression.  Even literals are signals,
// odd ones their negation; 0 and 1 are the constants.
static void lean_print_lit(FILE * file, unsigned l) {
  if (l == 0) { fputs("false", file); return; }
  if (l == 1) { fputs("true",  file); return; }

  unsigned even = l & ~1u;
  Gate * g = gate(even);
  bool neg = aiger_sign(l);

  if (neg) fputs("!(", file);
  if (g && g->get_input()) fprintf(file, "i %u", even);
  else                     fprintf(file, "n%u i", even);
  if (neg) fputs(")", file);
}

static void lean_print_circuit(FILE * file) {
  fputs("/-! ### Circuit, transcribed from the AIG -/\n\n", file);

  for (unsigned i = NN; i < M-1; i++) {
    Gate * n = gates[i];
    if (!n) continue;
    aiger_and * a = is_model_and(n->get_var_num());
    if (!a) continue;

    fprintf(file, "def n%i (i : Nat \xe2\x86\x92 Bool) : Bool := ", n->get_var_num());
    lean_print_lit(file, a->rhs0);
    fputs(" && ", file);
    lean_print_lit(file, a->rhs1);
    fputs("\n", file);
  }

  fputs("\n", file);
  for (unsigned j = 0; j < NN; j++) {
    fprintf(file, "def o%u (i : Nat \xe2\x86\x92 Bool) : Bool := ", j);
    lean_print_lit(file, slit(j));
    fputs("\n", file);
  }
  fputs("\n", file);
}

/*------------------------------------------------------------------------*/

static void lean_foreach_signal(FILE * file, void (*emit)(FILE *, Gate *)) {
  for (unsigned i = 0; i < NN; i++)
    if (gates[i]) emit(file, gates[i]);
  for (unsigned i = NN; i < M-1; i++)
    if (gates[i]) emit(file, gates[i]);
  for (unsigned j = 0; j < NN; j++)
    if (gates[j+M-1]) emit(file, gates[j+M-1]);
}

static void emit_binder(FILE * file, Gate * g) {
  fprintf(file, " %s", g->get_var_name());
}

static void emit_argument(FILE * file, Gate * g) {
  const char * n = g->get_var_name();
  if (n[0] == 'l')      fprintf(file, " (n%i i)", g->get_var_num());
  else if (n[0] == 's') fprintf(file, " (o%i i)", lean_out_idx(n));
  else                  fprintf(file, " (i %i)",  g->get_var_num());
}

/*------------------------------------------------------------------------*/
// The statement of `algebra`: every gate constraint as a hypothesis, the
// specification as the goal.

static void lean_print_algebra_header(FILE * file) {
  Polynomial * spec = build_spec_poly();

  fputs("/-! ### Algebra: the LPAC certificate, replayed -/\n\n", file);
  fputs("theorem algebra\n    (", file);
  lean_foreach_signal(file, emit_binder);
  fputs(" : Bool)\n", file);

  for (unsigned i = NN; i < num_gates; i++) {
    Polynomial * p = gen_gate_constraint(i);
    if (!p) continue;
    fprintf(file, "    (h%i : ", p->get_idx());
    lean_print_poly(file, p, NAMED);
    fputs(" = (0 : R))\n", file);
    remember(p->get_idx(), p);
    delete(p);
  }

  fputs("    : ", file);
  lean_print_poly(file, spec, NAMED);
  fputs(" = (0 : R) := by\n", file);
  delete(spec);
}

/*------------------------------------------------------------------------*/

// The adder substitution, when it ran: the AIG that was actually read, the
// alignment of the rewritten one onto it, and CaDiCaL's LRAT refutation of the
// two being different.  Without them the certificate would say that the
// *rewritten* circuit multiplies and leave the rewrite itself on trust.
//
// The proof goes in verbatim, newlines included -- Lean string literals may
// span lines, and the LRAT format has nothing in it that needs escaping.
static void lean_write_substitution(FILE * file) {
  if (original_aig.empty() || lrat_proof.empty()) return;

  fputs("/-! ### How the rewritten circuit sits on top of the original -/\n\n", file);
  fputs("def alignData : String :=\n  \"", file);
  fputs(alignment_string().c_str(), file);
  fputs("\"\n\n", file);
  fputs("def alignment : Array Nat := parseAlign alignData\n\n", file);

  fputs("/-! ### ... and CaDiCaL's refutation of the two differing -/\n\n", file);
  fputs("def compCert : String :=\n  \"", file);
  fputs(lrat_proof.c_str(), file);
  fputs("\"\n\n", file);
}

/*------------------------------------------------------------------------*/

void lean_print_prelude(FILE * file) {
  fputs("/-\n  Generated by AMulet2 -- do not edit.\n\n", file);
  if (lean_reflect)
    fputs("  The circuit is the AIGER file's own bytes; `cert` is the algebraic\n"
          "  certificate. `amulet` checks the two against each other and against\n"
          "  the multiplier specification, in one `native_decide`.\n-/\n", file);
  else
    fputs("  `algebra` replays the LPAC certificate; `gate_<i>` discharge its\n"
          "  hypotheses against the circuit; `spec_holds` composes them.\n-/\n", file);
  if (lean_reflect)
    fputs("import PacSat.Spec\nimport PacSat.AmuletSat\nimport PacSat.Aiger\n"
          "import PacSat.AmuletTactic\n\n"
          "open PacSat\n\n", file);
  else fputs("import PacSat.Basic\n\nopen PacSat\n\n", file);
  fputs("set_option linter.unusedSimpArgs false\n", file);
  fputs("set_option linter.unusedVariables false\n", file);
  fputs("set_option maxHeartbeats 0\n", file);
  fputs("set_option maxRecDepth 1000000\n\n", file);
  fputs("namespace Amulet\n\n", file);
  if (!lean_reflect)
    fprintf(file, "local notation \"R\" => ZMod (2 ^ %u)\n\n", NN);

  if (lean_reflect) {
    bool substituted = !(original_aig.empty() || lrat_proof.empty());

    fputs("/-! ### The bytes of the file that was read -/\n\n", file);
    fputs("def fileHex : String :=\n  \"", file);
    fputs(input_file_hex.c_str(), file);
    fputs("\"\n\n", file);

    lean_write_layout(file);

    if (!substituted) {
      // Nothing was rewritten, so the circuit the certificate is about *is*
      // the one the file describes.  Building it with `fromFile` rather than
      // transcribing it and checking the transcription with `aigEq` removes
      // both the transcription and its check: there is no `aigData` for a
      // reader to wonder about, and one `native_decide` instead of two.
      fputs("/-! ### The circuit the file describes -/\n\n", file);
      fputs("def circuit : Aig := fromFile fileHex aBits bBits\n\n", file);
    } else {
      // The rewritten circuit is in no file, so it still has to be written
      // out; the *original* is the file, and the theorem is about that.
      fputs("/-! ### The circuit the file describes -/\n\n", file);
      fputs("def original : Aig := fromFile fileHex aBits bBits\n\n", file);

      fputs("/-! ### ... the rewritten circuit, which is in no file -/\n\n", file);
      fputs("def aigData : String :=\n  \"", file);
      lean_write_aig(file);
      fputs("\"\n\n", file);
      fputs("def circuit : Aig := parseAig aigData\n\n", file);

      lean_write_substitution(file);
    }

    fputs("/-! ### Certificate, serialised for the reflective checker -/\n\n", file);
    fputs("def cert : String :=\n  \"", file);
    // axiom 1 is the modulus generator 2^NN
    fprintf(file, "1 1 1 ");
    mpz_out_str(file, 10, mod_coeff);
    fputs(" 0", file);
    for (unsigned i = NN; i < num_gates; i++) {
      Polynomial * q = gen_gate_constraint(i);
      if (!q) continue;
      fprintf(file, " 1 %i", q->get_idx());
      lean_write_poly(file, q);
      delete(q);
    }
    fputs(" 0", file);   // end of axioms
    poly_idx = M+1;
    last_idx = 0;
    return;
  }

  lean_print_circuit(file);

  poly_idx = M+1;
  last_idx = 0;

  if (lean_steps) {
    assembly = tmpfile();
    // the gate constraints are premises of the step theorems, so record them
    for (unsigned i = NN; i < num_gates; i++) {
      Polynomial * p = gen_gate_constraint(i);
      if (!p) continue;
      remember(p->get_idx(), p);
      delete(p);
    }
    fputs("/-! ### Proof rules, one theorem each -/\n\n", file);
  } else {
    lean_print_algebra_header(file);
  }
}

/*------------------------------------------------------------------------*/

void lean_print_footer(FILE * file) {
  Polynomial * spec = build_spec_poly();

  if (lean_reflect) {
    fputs(" 0", file);            // end of steps
    lean_write_poly(file, spec);  // target
    fputs("\"\n\n", file);
    // `-signed` changes only the *target*: the MSB coefficients of both
    // operands and of the output flip (`nss.cpp:24-42`).  Gate constraints and
    // the replay are identical, so only the specification layer differs -- and
    // which of the two it is, `amulet` reads off the goal, so the only thing
    // signedness changes here is `toNat` against `toInt`.
    const char * bit = signed_mult ? "toInt" : "toNat";
    const bool substituted = !(original_aig.empty() || lrat_proof.empty());
    const char * subject = substituted ? "original" : "circuit";

    // One theorem, and one `native_decide` inside the tactic that proves it.
    // Everything the older emitter wrote out as a named intermediate -- the
    // check itself, the `Nat`-valued form of the statement, the transcription
    // and its `aigEq` -- is either gone or inside `amulet`, so the file states
    // the claim once and a reader does not have to work out which of five
    // theorems is the one that matters.
    fprintf(file, "/-! ### The circuit in the file multiplies%s -/\n\n",
            signed_mult ? " (signed)" : "");
    fprintf(file,
      "theorem is_multiplier (i : Nat \xe2\x86\x92 Bool) :\n"
      "    (BitVec.ofBoolListLE ((outIdx %s).map (%s.sig i))).%s\n"
      "      = (BitVec.ofBoolListLE (%s.aBits.toList.map (%s.sig i))).%s\n"
      "        * (BitVec.ofBoolListLE (%s.bBits.toList.map (%s.sig i))).%s := by\n",
      subject, subject, bit, subject, subject, bit, subject, subject, bit);
    if (substituted)
      fputs("  amulet cert transfer circuit alignment compCert\n\n", file);
    else
      fputs("  amulet cert\n\n", file);

    fputs("#print axioms is_multiplier\n\n", file);

    fputs("end Amulet\n", file);
    delete(spec);
    return;
  }

  if (lean_steps) {
    fputs("\n", file);
    lean_print_algebra_header(file);
    rewind(assembly);
    int c;
    while ((c = fgetc(assembly)) != EOF) fputc(c, file);
    fclose(assembly);
    assembly = 0;
  }

  if (last_idx) fprintf(file, "  linear_combination (norm := bool_ring) h%i\n", last_idx);
  else fputs("  linear_combination (norm := bool_ring) 0\n", file);

  fputs("\n/-! ### Encoding: the gate constraints hold for the circuit -/\n\n", file);

  for (unsigned i = NN; i < num_gates; i++) {
    Polynomial * p = gen_gate_constraint(i);
    if (!p) continue;
    Gate * g = gates[i];

    fprintf(file, "theorem gate_%i (i : Nat \xe2\x86\x92 Bool) :\n    ", p->get_idx());
    lean_print_poly(file, p, CIRCUIT);
    fputs(" = (0 : R) := by\n  simp only [", file);
    if (g->get_output()) fprintf(file, "o%i", lean_out_idx(g->get_var_name()));
    else                 fprintf(file, "n%i", g->get_var_num());
    fputs(", beta_and, beta_not, beta_false, beta_true]; ring\n", file);
    delete(p);
  }

  fputs("\n/-! ### Composition -/\n\n", file);
  fputs("theorem spec_holds (i : Nat \xe2\x86\x92 Bool) :\n    ", file);
  lean_print_poly(file, spec, CIRCUIT);
  fprintf(file, " = (0 : R) :=\n  algebra");
  lean_foreach_signal(file, emit_argument);

  for (unsigned i = NN; i < num_gates; i++) {
    Polynomial * p = gen_gate_constraint(i);
    if (!p) continue;
    fprintf(file, "\n    (gate_%i i)", p->get_idx());
    delete(p);
  }
  fputs("\n\n#print axioms spec_holds\n\nend Amulet\n", file);

  delete(spec);

  for (std::map<int, Polynomial*>::iterator it = live.begin();
       it != live.end(); ++it) delete(it->second);
  live.clear();
}
