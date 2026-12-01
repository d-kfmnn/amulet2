/*------------------------------------------------------------------------*/
/*! \file compose.h
    \brief composed equivalence check of the original and the rewritten AIG

  Adder substitution replaces the final stage adder, and the algebraic
  certificate then describes the *rewritten* circuit. What connects that back
  to the circuit that was read is the claim that the two compute the same
  function, and this file is where that claim is discharged.

  It is one CNF over a *shared* variable space. Every node of the rewritten AIG
  that reproduces a node of the original -- which is all of them except the
  substituted adder -- becomes the very same CNF variable, so the partial
  product network is present once and never enters the refutation. What is left
  to refute is exactly the two adders, which is why this is no more expensive
  than the adder miter it replaces, and in fact cheaper.

  Part of AMulet2 : AIG Multiplier Verification Tool.
*/
/*------------------------------------------------------------------------*/
#ifndef AMULET2_SRC_COMPOSE_H_
#define AMULET2_SRC_COMPOSE_H_
/*------------------------------------------------------------------------*/
#include <string>
#include <vector>

#include "substitution.h"
/*------------------------------------------------------------------------*/
// / \brief
// / Which variable of the original AIG each AND node of the rewritten AIG
// / denotes: 'alignment[k]' is the original variable that rewritten variable
// / NN+1+k reproduces, or 0 when it reproduces none. The constant and the
// / primary inputs are not stored -- they always denote themselves.
extern std::vector<unsigned> alignment;

// / 'aligned_onto[v]' is set when some rewritten AND node aligns onto variable
// / v of the original AIG, that is when v is shared between the two circuits
extern std::vector<bool> aligned_onto;

/**
    Aligns the rewritten AIG onto the original one by structural hashing: a
    rewritten node whose fanins both align, and whose aligned definition occurs
    in the original, denotes that original node.

    Nothing rests on the alignment being right -- the Lean side rechecks that
    aligned nodes really have the same definition, and a wrong alignment makes
    the CNF differ from the one the solver saw, which makes the proof fail.

    Requires the rewritten AIG to be built and reencoded.
*/
void compute_alignment();

/**
    Serialises the alignment for the Lean certificate, as
    '<n> <alignment[0]> ... <alignment[n-1]>'.

    @return the serialised alignment
*/
std::string alignment_string();

/**
    Encodes "the original and the rewritten AIG differ on some output" as CNF,
    over the shared variable space described above.

    DIMACS variable 'v + 1' is variable v of the original AIG; the rewritten
    AIG's unaligned AND nodes follow, and one flag per output pair closes it.
    Definitions are emitted only for nodes the two circuits do *not* share --
    for the others the CNF variable already carries the value.

    @param sink receives the header and all clauses

    @return True if all checks succeeded
*/
bool encode_composed_cnf(CnfSink & sink);

#endif  // AMULET2_SRC_COMPOSE_H_
