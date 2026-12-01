/*------------------------------------------------------------------------*/
/*! \file compose.cpp
    \brief composed equivalence check of the original and the rewritten AIG

  Part of AMulet2 : AIG Multiplier Verification Tool.
*/
/*------------------------------------------------------------------------*/
#include "compose.h"

#include <initializer_list>
#include <map>
#include <utility>
/*------------------------------------------------------------------------*/
// ERROR CODES:
static int err_compose = 73; // error building the composed miter
/*------------------------------------------------------------------------*/
std::vector<unsigned> alignment;
std::vector<bool> aligned_onto;
/*------------------------------------------------------------------------*/
namespace {

// / a literal of the rewritten AIG that denotes nothing in the original one
const unsigned unaligned_lit = ~0u;

// / the two fanins of an AND node, smaller first, so that the lookup does not
// / depend on the order aiger_reencode happened to leave them in
std::pair<unsigned, unsigned> fanin_key(unsigned a, unsigned b) {
  return a < b ? std::make_pair(a, b) : std::make_pair(b, a);
}

// / The literal of the original AIG that a literal of the rewritten AIG
// / denotes. The constant and the primary inputs denote themselves; an AND
// / node denotes what 'alignment' says, if anything.
unsigned align_lit(unsigned l) {
  unsigned v = aiger_lit2var(l);
  if (v <= NN) return l;
  unsigned w = alignment[v - NN - 1];
  if (!w) return unaligned_lit;
  return aiger_var2lit(w) + aiger_sign(l);
}

// / DIMACS literal of a literal of the original AIG: variable v becomes v + 1,
// / because DIMACS has no variable 0
int orig_dimacs(unsigned l) {
  int v = static_cast<int>(aiger_lit2var(l)) + 1;
  return aiger_sign(l) ? -v : v;
}

// / DIMACS literal of a literal of the rewritten AIG: an aligned one is the
// / original's, an unaligned AND node gets a variable of its own after them
int rewritten_dimacs(unsigned l) {
  unsigned m = align_lit(l);
  if (m != unaligned_lit) return orig_dimacs(m);
  int v = static_cast<int>(M + (aiger_lit2var(l) - NN - 1)) + 1;
  return aiger_sign(l) ? -v : v;
}

// / the two fanins of AND node k of the rewritten AIG, or (0,0) if it has none
void rewritten_and(unsigned k, unsigned * rhs0, unsigned * rhs1) {
  *rhs0 = rewritten->ands[k].rhs0;
  *rhs1 = rewritten->ands[k].rhs1;
}

// / the two fanins of variable v of the original AIG, or (0,0) if it has none;
// / (0,0) is what the Lean side reads for a variable that is not an AND node,
// / so the two agree on that case rather than one of them skipping it
void orig_and(unsigned v, unsigned * rhs0, unsigned * rhs1) {
  aiger_and * a = is_model_and(aiger_var2lit(v));
  *rhs0 = a ? a->rhs0 : 0;
  *rhs1 = a ? a->rhs1 : 0;
}

}  // namespace
/*------------------------------------------------------------------------*/

void compute_alignment() {
  if (!rewritten) die(err_compose, "no rewritten aig to align");
  msg("aligning the rewritten aig onto the original one");

  std::map<std::pair<unsigned, unsigned>, unsigned> table;
  // only onto nodes that the rewriting keeps: aligning a node of the new adder
  // onto one inside the replaced adder leaves that node without clauses, so
  // the two adders would be compared with a free signal inside one of them,
  // which makes the check much harder (e.g. 'bp-cn-cl') and can make it fail
  for (unsigned v = NN + 1; v < M; v++) {
    if (!kept_by_rewriting(v)) continue;
    unsigned rhs0, rhs1;
    orig_and(v, &rhs0, &rhs1);
    std::pair<unsigned, unsigned> key = fanin_key(rhs0, rhs1);
    if (!table.count(key)) table[key] = v;
  }

  alignment.assign(rewritten->num_ands, 0);
  aligned_onto.assign(M, false);

  unsigned hits = 0;
  for (unsigned k = 0; k < rewritten->num_ands; k++) {
    unsigned rhs0, rhs1;
    rewritten_and(k, &rhs0, &rhs1);
    unsigned m0 = align_lit(rhs0), m1 = align_lit(rhs1);
    if (m0 == unaligned_lit || m1 == unaligned_lit) continue;

    std::map<std::pair<unsigned, unsigned>, unsigned>::const_iterator it =
      table.find(fanin_key(m0, m1));
    if (it == table.end()) continue;

    alignment[k] = it->second;
    aligned_onto[it->second] = 1;
    hits++;
  }

  msg("%u of %u rewritten and nodes reproduce the original",
    hits, rewritten->num_ands);
}

/*------------------------------------------------------------------------*/

std::string alignment_string() {
  std::string res;
  char buf[32];

  snprintf(buf, sizeof buf, "%u", static_cast<unsigned>(alignment.size()));
  res += buf;
  for (unsigned k = 0; k < alignment.size(); k++) {
    snprintf(buf, sizeof buf, " %u", alignment[k]);
    res += buf;
  }

  return res;
}

/*------------------------------------------------------------------------*/

bool encode_composed_cnf(CnfSink & sink) {
  if (alignment.size() != rewritten->num_ands)
    die(err_compose, "alignment does not match the rewritten aig");
  if (rewritten->num_outputs != NN)
    die(err_compose, "rewritten aig has %u outputs, expected %u",
      rewritten->num_outputs, NN);

  msg("transform the composed equivalence check to cnf");

  unsigned bn = rewritten->num_ands;

  // The clauses are collected first so that tautologies can be left out: an
  // AND node with complementary fanins, which the substituted adder can
  // contain (e.g. 'bp-ba-rb'), has a tautological third clause.  'bv_decide'
  // drops tautologies when it numbers the clauses ('CNF.convertLRAT''),
  // whereas CaDiCaL numbers every clause of the file, so each one would shift
  // the clause ids of the refutation.  'composedCnf' leaves them out as well.
  std::vector<std::vector<int>> clauses;
  auto add = [&clauses](std::initializer_list<int> lits) {
    for (int l : lits)
      for (int k : lits)
        if (l == -k) return;
    clauses.push_back(std::vector<int>(lits));
  };

  // one flag per output pair, saying that the two circuits differ there
  int flag0 = static_cast<int>(M + bn) + 1;
  int m = flag0 + static_cast<int>(NN) - 1;

  // the constant, asserted as the true literal 1 of the aiger encoding
  add({orig_dimacs(1)});

  // the original's nodes that the rewritten aig does not reproduce
  for (unsigned v = NN + 1; v < M; v++) {
    if (aligned_onto[v]) continue;
    unsigned rhs0, rhs1;
    orig_and(v, &rhs0, &rhs1);
    int x = orig_dimacs(aiger_var2lit(v));
    int r0 = orig_dimacs(rhs0), r1 = orig_dimacs(rhs1);
    add({-x, r0});
    add({-x, r1});
    add({x, -r0, -r1});
  }

  // the rewritten aig's own nodes, that is the substituted adder
  for (unsigned k = 0; k < bn; k++) {
    if (alignment[k]) continue;
    unsigned rhs0, rhs1;
    rewritten_and(k, &rhs0, &rhs1);
    int x = rewritten_dimacs(aiger_var2lit(NN + 1 + k));
    int r0 = rewritten_dimacs(rhs0), r1 = rewritten_dimacs(rhs1);
    add({-x, r0});
    add({-x, r1});
    add({x, -r0, -r1});
  }

  // flag j holds only if output j differs
  for (unsigned j = 0; j < NN; j++) {
    int o = orig_dimacs(slit(j));
    int p = rewritten_dimacs(rewritten->outputs[j].lit);
    int d = flag0 + static_cast<int>(j);
    add({-d, o, p});
    add({-d, -o, -p});
  }

  // ... and some output does
  std::vector<int> last;
  for (unsigned j = 0; j < NN; j++) last.push_back(flag0 + static_cast<int>(j));
  clauses.push_back(last);

  int n = static_cast<int>(clauses.size());
  sink.header(m, n);
  if (verbose >= 2) msg("p cnf %i %i", m, n);
  for (const std::vector<int> & c : clauses)
    sink.clause(&c[0], static_cast<int>(c.size()));

  return 1;
}
