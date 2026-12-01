/*------------------------------------------------------------------------*/
/*! \file sat.h
    \brief built-in SAT solver, used to discharge the substitution miter

  Part of AMulet2 : AIG Multiplier Verification Tool.
  Copyright(C) 2020, 2021 Daniela Kaufmann, Johannes Kepler University Linz
*/
/*------------------------------------------------------------------------*/
#ifndef AMULET2_SRC_SAT_H_
#define AMULET2_SRC_SAT_H_
/*------------------------------------------------------------------------*/
#include <string>

#include "compose.h"
/*------------------------------------------------------------------------*/
// / Return values of solve_miter(), following the SAT competition convention
#define SAT_UNKNOWN        0
#define SAT_SATISFIABLE   10
#define SAT_UNSATISFIABLE 20

// / The measures 'sat_time' and 'sat_conflicts', which solve_miter() sets, are
// / declared next to the other statistics in signal_statistics.h

// / \brief
// / LRAT refutation of the miter, in the textual LRAT format. Non-empty only
// / after solve_miter(1) returned SAT_UNSATISFIABLE.
extern std::string lrat_proof;

/**
    Feeds the CNF encoding of 'aiger * miter' to the built-in SAT solver and
    solves it. The clauses are the ones encode_miter_cnf() defines, that is
    exactly the CNF that '-substitute' writes to its output file.

    The miter asserts that the identified final stage adder and its
    ripple-carry replacement differ, hence an unsatisfiable miter means that
    the adder substitution preserves the semantics of the circuit.

    @param trace if set, the solver emits an LRAT refutation into 'lrat_proof',
           which the Lean backend checks rather than trusting this call

    @return SAT_UNSATISFIABLE(the substitution is correct),
            SAT_SATISFIABLE(the substitution changes the circuit) or
            SAT_UNKNOWN
*/
int solve_miter(bool trace = 0);

/**
    Feeds the composed equivalence check of the original and the rewritten AIG
    to the built-in SAT solver and solves it, see encode_composed_cnf().

    An unsatisfiable formula means the substitution preserved the function of
    the whole circuit, not only of the adder -- which is what the algebraic
    certificate, written for the rewritten AIG, has to be composed with.

    @param trace if set, the solver emits an LRAT refutation into 'lrat_proof'

    @return SAT_UNSATISFIABLE(the two circuits agree), SAT_SATISFIABLE or
            SAT_UNKNOWN
*/
int solve_composed(bool trace = 0);

/**
    Returns the version string of the built-in SAT solver

    @return const char*
*/
const char * sat_solver_version();

#endif  // AMULET2_SRC_SAT_H_
