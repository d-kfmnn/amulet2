/*------------------------------------------------------------------------*/
/*! \file substitution_engine.cpp
    \brief contains the substitution engine

  Part of AMulet2 : AIG Multiplier Verification Tool.
  Copyright(C) 2020, 2021 Daniela Kaufmann, Johannes Kepler University Linz
*/
/*------------------------------------------------------------------------*/
#include "substitution_engine.h"

/*------------------------------------------------------------------------*/
// ERROR CODES:
static int err_write_file  = 51; // error write to file
static int err_write_aig   = 52; // error write aig
/*------------------------------------------------------------------------*/
int composed_check = 0;
/*------------------------------------------------------------------------*/
void init_gate_substitution() {
  allocate_gates();
  mark_aig_outputs();
  set_parents_and_children(0);
  set_xor();
}

/*------------------------------------------------------------------------*/

bool substitution(const char * out_f1, const char * out_f2) {
  assert(out_f1);
  assert(out_f2);

  FILE * f1;
  if (!(f1 = fopen(out_f1, "w")))
      die(err_write_file, "can not write output to '%s'", out_f1);

  FILE *f2;
  if (!(f2 = fopen(out_f2, "w")))
      die(err_write_aig, "can not write output to '%s'", out_f2);

  init_aig_substitution();
  init_time = process_time();

  bool res;

  if (identify_final_stage_adder() && build_adder_miter()) {
    res = 1;

    if (!miter_to_file(f1))
      die(err_write_file, "failed to write miter to '%s'", out_f1);
    else
      msg("writing miter to %s", out_f1);

    generate_rewritten_aig();

    if (!aiger_write_to_file(rewritten, aiger_binary_mode, f2))
      die(err_write_aig, "failed to write rewritten aig to '%s'", out_f2);
    else
      msg("writing rewritten aig to '%s'", out_f2);


  } else {
    res = 0;

    if (!trivial_miter_to_file(f1))
      die(err_write_file, "failed to write trivial miter to '%s'", out_f1);
    else
      msg("writing trivial miter to %s", out_f1);

    if (!write_model(f2))
      die(err_write_aig, "failed to write original aig to '%s'", out_f2);
    else
      msg("writing original aig to '%s'", out_f2);
  }

  substitution_time = process_time();

  fclose(f1);
  fclose(f2);
  reset_aig_substitution();

  return res;
}
/*------------------------------------------------------------------------*/
// / The rewritten AIG is read back as the model to verify, so it has to be
// / well formed.  A final stage adder that is identified only in part can leave
// / an output referring to a removed gate (e.g. on a reprocessed copy of the
// / 64-bit AOKI multiplier 'bp-ar-bc'), which the composed check does not
// / notice and the gate allocation of the verification fails on.
static bool rewritten_aig_well_formed() {
  const char * err = aiger_check(rewritten);
  if (!err) return 1;
  msg("rewritten aig is malformed: %s", err);
  msg("discarding the substitution - verifying the original aig");
  reset_aig_substitution();
  substitution_time = process_time();
  return 0;
}
/*------------------------------------------------------------------------*/

bool substitute_and_check() {
  init_aig_substitution();

  if (!identify_final_stage_adder() || !build_adder_miter()) {
    msg("no final stage adder to substitute - verifying the original aig");
    reset_aig_substitution();
    substitution_time = process_time();
    return 0;
  }

  // The reflective Lean backend certifies the substitution, and what has to be
  // certified is that the *whole circuit* is unchanged, not only that the two
  // adders agree -- that is what composes with an algebraic certificate written
  // for the rewritten AIG.  The composed check says so outright, and because it
  // shares the partial product network between the two circuits rather than
  // encoding it twice, it is cheaper than the adder miter as well.  So on that
  // path it replaces the miter as the decision too.  '-composed' selects the
  // same check without a refutation, to measure solving apart from tracing.
  bool trace = lean_output && lean_reflect;
  if (trace || composed_check) {
    generate_rewritten_aig();
    if (!rewritten_aig_well_formed()) return 0;
    compute_alignment();

    int csat = solve_composed(trace);
    if (csat != SAT_UNSATISFIABLE) {
      if (csat == SAT_SATISFIABLE)
        msg("SUBSTITUTION CHANGES THE CIRCUIT");
      else
        msg("SAT SOLVER COULD NOT DECIDE THE COMPOSED EQUIVALENCE CHECK");
      msg("discarding the substitution - verifying the original aig");
      reset_aig_substitution();
      substitution_time = process_time();
      return 0;
    }

    msg("the rewritten circuit is equivalent to the original one");
    substitution_time = process_time();
    return 1;
  }

  int sat = solve_miter();

  if (sat != SAT_UNSATISFIABLE) {
    if (sat == SAT_SATISFIABLE)
      msg("SUBSTITUTED ADDER IS NOT EQUIVALENT");
    else
      msg("SAT SOLVER COULD NOT DECIDE THE SUBSTITUTION MITER");
    msg("discarding the substitution - verifying the original aig");
    reset_aig_substitution();
    substitution_time = process_time();
    return 0;
  }

  msg("substituted adder is equivalent to the original one");
  generate_rewritten_aig();
  if (!rewritten_aig_well_formed()) return 0;

  substitution_time = process_time();
  return 1;
}
