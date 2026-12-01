/*------------------------------------------------------------------------*/
/*! \file lean.h
    \brief emits the LPAC certificate as a Lean 4 proof

  Part of AMulet2 : AIG Multiplier Verification Tool.
*/
/*------------------------------------------------------------------------*/
#ifndef AMULET2_SRC_LEAN_H_
#define AMULET2_SRC_LEAN_H_
/*------------------------------------------------------------------------*/
#include <vector>

#include "gate.h"
/*------------------------------------------------------------------------*/

// / if set, '-certify' writes a Lean 4 proof instead of a PAC certificate
extern int lean_output;

// / if set, each proof rule becomes a standalone theorem instead of a `have`
extern int lean_steps;

// / if set, the certificate is emitted as a numeric string for the reflective
// / checker instead of as Lean proof terms
extern int lean_reflect;

// / if set, the modulus is discharged by `reduce_mod_char` rather than by
// / `two_pow_eq_zero`; absorbs it into the characteristic of the coefficient
// / ring, at the cost of depending on Classical.choice
extern int lean_char;

/**
    Serialises the AIG that is currently loaded, for the Lean certificate.

    Called before adder substitution replaces the model, so that the generated
    file can name the circuit that was actually read as well as the rewritten
    one it verifies.  Does nothing unless a reflective Lean certificate is being
    written.
*/
void lean_capture_original_aig();

/**
    Reads the raw bytes of the input AIGER file, for the Lean certificate.

    Independent of `lean_capture_original_aig()`: that one serialises what
    AMulet's parser made of the file, this one is the file itself, so that the
    generated proof can check the two agree instead of taking the serialisation
    on faith (FINDINGS.md R6). Does nothing unless a reflective Lean
    certificate is being written.

    @param input_name the file `-certify` was given
*/
void lean_capture_input_file(const char * input_name);

/**
    Releases the stored conclusion of a deleted polynomial ('-lean-steps' only).

    @param idx proof index
*/
void lean_forget(int idx);

// / running proof index, shared with pac.cpp so both backends agree
extern int poly_idx;

/**
    Emits the header of the Lean file: the circuit definitions taken from the
    AIG, and the statement of the algebraic lemma whose proof the certificate
    rules will fill in.

    @param file output file
*/
void lean_print_prelude(FILE * file);

/**
    Closes the algebraic lemma, emits one gate-encoding lemma per AIG node,
    and composes both into the final specification theorem.

    @param file output file
*/
void lean_print_footer(FILE * file);

/*------------------------------------------------------------------------*/
// Lean twins of the PAC proof rules, dispatched from pac.cpp.

void lean_mod_rule(FILE * file, const Polynomial *p1, Polynomial *p);

void lean_add_rule(
  FILE * file, const Polynomial *p1, const Polynomial *p2, Polynomial *p);

void lean_vector_add_rule(
  FILE * file, std::vector<int> indices, Polynomial * p);

void lean_combi_rule(
  FILE * file, const Polynomial *p1, const Polynomial *p2,
  const Polynomial *p3, const Polynomial *p4, Polynomial *p);

void lean_vector_combi_rule(
  FILE * file, std::vector<int> indices,
  std::vector<const Polynomial*> co_factors, Polynomial * p);

void lean_mul_rule(
  FILE * file, const Polynomial *p1, const Polynomial *p2, Polynomial *p);

/**
    Emits the single Nullstellensatz-style combination used by '-p3'.

    @param file output file
    @param p    Polynomial*, the specification
*/
void lean_nss_rule(
  FILE * file, std::vector<int> indices,
  std::vector<const Polynomial*> co_factors, Polynomial * p);

#endif  // AMULET2_SRC_LEAN_H_
