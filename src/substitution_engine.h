/*------------------------------------------------------------------------*/
/*! \file substitution_engine.h
    \brief contains the substitution engine

  Part of AMulet2 : AIG Multiplier Verification Tool.
  Copyright(C) 2020, 2021 Daniela Kaufmann, Johannes Kepler University Linz
*/
/*------------------------------------------------------------------------*/
#ifndef AMULET2_SRC_SUBSTITUTION_ENGINE_H_
#define AMULET2_SRC_SUBSTITUTION_ENGINE_H_
/*------------------------------------------------------------------------*/
#include "lean.h"
#include "sat.h"

// / if set, the substitution is decided by the composed equivalence check of
// / the whole circuit instead of by the adder miter; implied by '-lean-reflect'
extern int composed_check;
/*------------------------------------------------------------------------*/
/**
    Initializes the internal gate structure, with necessary informations
    for substitution.
    Uses the AIG module
*/
void init_gate_substitution();

/**
    Calls the substitution routine.
    We first detect the GP adder, then generate the equivalent miter
    and print the CNF miter and the rewritten AIG to the output files.

    @param out_f1 name of first output file
    @param out_f2 name of second output file

    @returns boolean whether substitution happened (1) or original is returned (0)
*/
bool substitution(const char * out_f1, const char * out_f2);

/**
    Applies adder substitution without writing any intermediate file.
    We detect the GP adder, generate the equivalent miter, and discharge it
    with the built-in SAT solver. Only if the miter is unsatisfiable, that is
    only if the replacement provably preserves the semantics of the circuit,
    the rewritten AIG is generated.

    The caller has to release the gate structure of the substitution phase and
    then call reparse_rewritten() before verifying, see main() in amulet.cpp.

    @returns boolean whether the rewritten AIG has been generated and proven
             equivalent(1), or the original AIG has to be verified(0)
*/
bool substitute_and_check();


#endif  // AMULET2_SRC_SUBSTITUTION_ENGINE_H_
