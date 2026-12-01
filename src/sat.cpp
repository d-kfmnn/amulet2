/*------------------------------------------------------------------------*/
/*! \file sat.cpp
    \brief built-in SAT solver, used to discharge the substitution miter

  Part of AMulet2 : AIG Multiplier Verification Tool.
  Copyright(C) 2020, 2021 Daniela Kaufmann, Johannes Kepler University Linz
*/
/*------------------------------------------------------------------------*/
#include "sat.h"

#include "cadical.hpp"
/*------------------------------------------------------------------------*/
// ERROR CODES:
static int err_lrat = 72; // could not obtain an LRAT refutation
/*------------------------------------------------------------------------*/
std::string lrat_proof;
/*------------------------------------------------------------------------*/
namespace {
// / CnfSink that adds the encoding to a CaDiCaL solver instead of a file
class SolverCnfSink : public CnfSink {
 public:
  explicit SolverCnfSink(CaDiCaL::Solver * s) : solver(s) {}

  void header(int vars, int clauses) {
    (void) clauses;
    solver->resize(vars);
  }

  void clause(const int * lits, int n) {
    for (int i = 0; i < n; i++) solver->add(lits[i]);
    solver->add(0);
  }

 private:
  CaDiCaL::Solver * solver;
};

// / Reads the whole of an open stream into a string, from its start
static std::string slurp(FILE * file) {
  std::string res;
  char buf[1 << 16];
  size_t n;

  rewind(file);
  while ((n = fread(buf, 1, sizeof buf, file))) res.append(buf, n);

  return res;
}
}  // namespace
/*------------------------------------------------------------------------*/

const char * sat_solver_version() { return CaDiCaL::Solver::version(); }

/*------------------------------------------------------------------------*/

static int solve(bool trace, bool composed) {
  double start = process_time();

  CaDiCaL::Solver solver;
  if (verbose < 3) solver.set("quiet", 1);
  else
    solver.set("verbose", verbose - 3);

  // The refutation is written by CaDiCaL's own LRAT tracer, so that it is the
  // format its command line produces and the one 'bv_decide's parser is built
  // for.  The file is unnamed and lives only for this call: the proof is read
  // straight back out and travels on inside the certificate, so there is no
  // intermediate file for the caller to manage.  Textual, not binary, because
  // it ends up as a Lean string literal.
  FILE * proof = 0;
  if (trace) {
    proof = tmpfile();
    if (!proof) die(err_lrat, "cannot open a temporary file for the LRAT proof");
    solver.set("lrat", 1);
    solver.set("binary", 0);
    solver.trace_proof(proof, "<lrat>");
  }

  if (trace) {
    // CaDiCaL numbers original clauses 1, 2, ... in file order only when its
    // own parser has seen the header ('Internal::reserve_ids'); clauses handed
    // to 'Solver::add' are numbered as they survive being added, so a clause
    // that is discarded on the way in silently shifts every id after it.  An
    // LRAT hint indexes clauses by position, so on the certified path the CNF
    // goes out through the DIMACS writer and comes back through the parser --
    // which is also what makes the ids in the proof mean what the Lean side
    // assumes they mean.  Same clauses either way: one encoder, two sinks.
    FILE * cnf = tmpfile();
    if (!cnf) die(err_lrat, "cannot open a temporary file for the cnf");

    FileCnfSink sink(cnf);
    if (composed) encode_composed_cnf(sink);
    else          encode_miter_cnf(sink);

    rewind(cnf);
    int vars = 0;
    const char * err = solver.read_dimacs(cnf, "<cnf>", vars, 1);
    if (err) die(err_lrat, "cannot read back the generated cnf: %s", err);
    fclose(cnf);
  } else {
    SolverCnfSink sink(&solver);
    if (composed) encode_composed_cnf(sink);
    else          encode_miter_cnf(sink);
  }

  msg("solving %s with CaDiCaL %s",
    composed ? "composed equivalence check" : "substitution miter",
    CaDiCaL::Solver::version());
  int res = solver.solve();

  if (proof) {
    solver.close_proof_trace();
    if (res == SAT_UNSATISFIABLE) {
      lrat_proof = slurp(proof);
      msg("LRAT refutation has %i bytes",
        static_cast<int>(lrat_proof.size()));
    }
    fclose(proof);
  }

  sat_conflicts = solver.get_statistic_value("conflicts");
  sat_time = process_time() - start;

  if (verbose >= 2)
    msg("SAT solver returned %d after %lld conflicts in %.2f seconds",
      res, static_cast<long long>(sat_conflicts), sat_time);

  return res;
}

/*------------------------------------------------------------------------*/

int solve_miter(bool trace) { return solve(trace, 0); }

int solve_composed(bool trace) { return solve(trace, 1); }
