/*------------------------------------------------------------------------*/
/*! \file amulet.cpp
    \brief main file of our tool AMulet2

  Part of AMulet2 : AIG Multiplier Verification Tool.
  Copyright(C) 2020, 2021 Daniela Kaufmann, Johannes Kepler University Linz
*/
/*------------------------------------------------------------------------*/
#define VERSION "2.3"
/*------------------------------------------------------------------------*/
// / Manual of AMulet2, will be printed with command line '-h'
static const char * USAGE =
"\n"
"### USAGE ###\n"
"usage : amulet2 <mode> <input.aig> <output files> [<option> ...] \n"
"\n"
"Depending on the <mode> the <output files> and <options> have to be set:"
"\n"
"\n"
"<mode> = -substitute:\n"
"    <output files> =  2 output files passed in the following order \n"
"      <out.cnf>:        CNF miter for correctness of adder substitution \n"
"      <out.aig>:        rewritten aiger is stored in this file \n"
"\n"
"    <option> = the following options are available \n"
"      -h | --help       print this command line summary \n"
"      -v<1,2,3,4>       different levels of verbosity(see below) \n"
"      -signed           option for non-negative integer multipliers \n"
"\n"
"    Combining '-substitute' with '-verify' or '-certify' runs the whole \n"
"    flow in one call, using the built-in SAT solver for the equivalence \n"
"    check. No output files are needed for the substitution then. \n"
"\n"
"\n"
"<mode> = -verify:\n"
"    <output files> =  no output files are required \n"
"     \n "
"    <option> = the following options are available \n"
"       -h | --help           print this command line summary \n"
"       -v<1,2,3,4>           different levels of verbosity(default -v1) \n"
"       -signed               option for non-negative integer multipliers \n"
"       -no-counter-examples  do not generate and write counter examples\n"
"       -substitute           apply adder substitution first and discharge\n"
"                             the equivalence with the built-in SAT solver,\n"
"                             instead of running '-substitute' and '-verify'\n"
"                             as two separate calls\n"
"       -composed             decide the substitution by the equivalence\n"
"                             check of the whole circuit, as with\n"
"                             '-certify -lean-reflect', instead of by the\n"
"                             adder miter(needs '-substitute')\n"
"     \n"
"     \n"
"<mode> = -certify:\n"
"    <output files> =  3 output files passed in the following order\n"
"      <out.polys>:      initial polynomial set \n"
"      <out.proof>:      proof rules \n"
"      <out.spec> :      spec which should be checked \n"
"     \n "
"    <option> = the following options are available \n"
"       -h | --help      print this command line summary \n"
"       -v<1,2,3,4>      different levels of verbosity(default -v1) \n"
"       -signed          option for non-negative integer multipliers \n"
"       -no-counter-examples  do not generate and write counter examples\n"
"       -substitute      apply adder substitution first, see '-verify'.\n"
"                        With '-lean-reflect' the certificate also carries\n"
"                        CaDiCaL's LRAT refutation of the two circuits\n"
"                        differing, so the result is a theorem about the\n"
"                        circuit that was read and not the rewritten one\n"
"\n"
"       -p1          expanded proof \n"
"       -p2          middle condensed proof(some linear combinations occur, default)\n"
"       -p3          condensed proof(one single linear combination)\n"
"\n"
"       -lean        write a Lean 4 proof to <out.proof> instead of\n"
"                    a PAC certificate(see lean/ for the support library)\n"
"       -lean-steps  emit one theorem per proof rule instead of one\n"
"                    have-chain(implies -lean)\n"
"       -lean-char   discharge the modulus via reduce_mod_char instead of\n"
"                    two_pow_eq_zero(implies -lean)\n"
"       -lean-reflect  emit the certificate as data for the reflective\n"
"                    checker instead of as proof terms(implies -lean)\n";
/*------------------------------------------------------------------------*/
#include "parser.h"
#include "substitution_engine.h"
#include "polynomial_solver.h"
#include "lean.h"
/*------------------------------------------------------------------------*/
// / Name of the input file
static const char * input_name = 0;

// / \brief
// / Name of first output file, which stores the CNF miter in '-substitute', and
// / the gate constraints in '-certify'.
static const char * output_name1 = 0;

// / \brief
// / Name of second output file, storing the rewritten AIG in '-substitute',
// / and the core proof in '-certify'.
static const char * output_name2 = 0;

// / Name of third output file. Stores the specification in '-certify'.
static const char * output_name3 = 0;

// / Selected mode, '-substitute' = 1, '-verify' = 2, '-certify' = 3
static int mode;

// / True when '-substitute' is combined with '-verify' or '-certify', that is
// / when adder substitution runs ahead of the verification in the same process
static bool do_substitution;
/*------------------------------------------------------------------------*/
// ERROR CODES:

static int err_no_file    = 10; // no input file given
static int err_mode_sel   = 11; // mode has already been selected/not selected
static int err_wrong_arg  = 12; // wrong number of arguments given
static int err_proof_form = 13; // too many proof formats selected


/*------------------------------------------------------------------------*/
/**
    Calls the deallocaters of the involved data types
    @see reset_all_signal_handlers()
    @see delete_gates()
    @see deallocate_terms()
    @see deallocate_mstack()
    @see clear_mpz()
*/
static void reset_all() {
  reset_all_signal_handlers();
  delete_gates();
  deallocate_terms();
  deallocate_mstack();
  clear_mpz();
}
/*------------------------------------------------------------------------*/
/**
    Main Function of AMulet2.
    Reads the given AIG and depending on the selected mode, either
    calls the substution engine or the polynomial solver.

    Prints statistics to stdout after finishing.
*/
int main(int argc, char ** argv) {
  msg("AMulet Version " VERSION);
  msg("Aiger multiplier examination tool");
  msg("Copyright(C) 2020, 2021, Daniela Kaufmann, Johannes Kepler University Linz");

  // the mode is only resolved after the whole command line has been seen, so
  // that '-substitute' and '-verify' can be given in either order
  bool f_sub = 0, f_ver = 0, f_cert = 0;

  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "-h") ||
    !strcmp(argv[i], "--help")) {
      fputs(USAGE, stdout);
      fflush(stdout);
      exit(0);
    } else if (!strcmp(argv[i], "-v0")) { verbose = 0;
    } else if (!strcmp(argv[i], "-v1")) { verbose = 1;
    } else if (!strcmp(argv[i], "-v2")) { verbose = 2;
    } else if (!strcmp(argv[i], "-v3")) { verbose = 3;
    } else if (!strcmp(argv[i], "-v4")) { verbose = 4;
    } else if (!strcmp(argv[i], "-substitute")) {
      if (f_sub) die(err_mode_sel, "'-substitute' given twice(try '-h')");
      f_sub = 1;
    } else if (!strcmp(argv[i], "-verify")) {
      if (f_ver) die(err_mode_sel, "'-verify' given twice(try '-h')");
      f_ver = 1;
    } else if (!strcmp(argv[i], "-certify")) {
      if (f_cert) die(err_mode_sel, "'-certify' given twice(try '-h')");
      f_cert = 1;
    } else if (!strcmp(argv[i], "-p1")) {
      if (proof) die(err_proof_form, "too many proof formats selected(try '-h')");
      proof = 1;
    } else if (!strcmp(argv[i], "-p2")) {
      if (proof) die(err_proof_form, "too many proof formats selected(try '-h')");
      proof = 2;
    } else if (!strcmp(argv[i], "-p3")) {
      if (proof) die(err_proof_form, "too many proof formats selected(try '-h')");
      proof = 3;
    } else if (!strcmp(argv[i], "-lean")) {
      lean_output = 1;
    } else if (!strcmp(argv[i], "-lean-steps")) {
      lean_output = 1; lean_steps = 1;
    } else if (!strcmp(argv[i], "-lean-char")) {
      lean_output = 1; lean_char = 1;
    } else if (!strcmp(argv[i], "-lean-reflect")) {
      lean_output = 1; lean_reflect = 1;
    } else if (!strcmp(argv[i], "-composed")) {
      composed_check = 1;
    } else if (!strcmp(argv[i], "-signed")) {
      signed_mult = 1;
    } else if (!strcmp(argv[i], "-no-counter-examples")) {
      gen_witness = 0;
    } else if (output_name3) {
      die(err_wrong_arg, "too many arguments '%s', '%s', '%s', '%s' and '%s'(try '-h')",
        input_name, output_name1, output_name2, output_name3, argv[i]);
    } else if (output_name2) { output_name3 = argv[i];
    } else if (output_name1) { output_name2 = argv[i];
    } else if (input_name) { output_name1 = argv[i];
    } else {
      input_name = argv[i];
    }
  }

  // resolve the mode: '-substitute' selects the substitution mode on its own,
  // and turns into an option of the verification when combined with it
  if (f_ver && f_cert)
    die(err_mode_sel, "both '-verify' and '-certify' selected(try '-h')");

  if (f_ver) {
    mode = 2;
    do_substitution = f_sub;
    msg("selected mode: verification");
  } else if (f_cert) {
    mode = 3;
    do_substitution = f_sub;
    msg("selected mode: verification + certificates");
  } else if (f_sub) {
    mode = 1;
    msg("selected mode: adder substitution");
  }
  if (do_substitution) msg("applying adder substitution before verifying");
  if (composed_check && !do_substitution) {
    msg("option -composed is only possible with -verify -substitute or");
    msg("-certify -substitute and will be ignored");
    composed_check = 0;
  }

  if (!mode) die(err_mode_sel, "select mode(try -h for more information)");
  if (!input_name)  die(err_no_file, "no input file given(try '-h')");
  if (mode == 1) {
    if (output_name3)
      die(err_wrong_arg, "too many arguments '%s', '%s', '%s' and '%s'(try '-h')",
    input_name, output_name1, output_name2, output_name3);
    if (!output_name2) die(err_wrong_arg, "too few arguments(try '-h')");
    if (proof) {
      msg("option -p1, -p2 or -p3 are only possible in -certify");
      msg("and will be ignored");
    }
    proof = 0;
    lean_output = lean_steps = lean_char = lean_reflect = 0;
  } else if (mode == 2) {
    if (output_name1) die(err_wrong_arg, "too many arguments(try '-h')");
    if (proof) {
      msg("option -p1, -p2 or -p3 are only possible in -certify");
      msg("and will be ignored");
    }
    proof = 0;
    lean_output = lean_steps = lean_char = lean_reflect = 0;
  } else if (mode == 3) {
    if (!output_name3) die(err_wrong_arg, "too few arguments(try '-h')");
    if (lean_output) msg("emitting a Lean 4 proof");
    if (!proof) proof = 2;
    if (proof == 3) msg("proof condensed level: high");
    else if (proof == 2) msg("proof condensed level: medium");
    else
      msg("proof condensed level: expanded");
  }

  init_all_signal_handers();
  init_nonces();

  parse_aig(input_name);
  lean_capture_input_file(input_name);
  // exit code: 0 = CORRECT MULTIPLIER (or -substitute finished),
  //            1 = INCORRECT MULTIPLIER, >= 10 = error (see die())
  int exit_code = 0;
  bool substituted = 0;
  if (mode == 1) {
    init_gate_substitution();
    // both outcomes (rewritten aig or trivial miter) write valid output
    substitution(output_name1, output_name2);
  } else {
    if (do_substitution) {
      init_gate_substitution();

      // the Lean certificate names the circuit that was read, and after the
      // substitution the model is the rewritten one
      lean_capture_original_aig();

      substituted = substitute_and_check();

      // the gate structure of the substitution phase is built for the input
      // AIG and has to be released before the rewritten AIG is set up
      delete_gates();
      if (substituted) reparse_rewritten();
      reset_aig_substitution();
    }
    init_gates_verify();
    bool correct =
      verify(input_name, output_name1, output_name2, output_name3, mode == 3);
    exit_code = correct ? 0 : 1;
  }

  reset_aig_parsing();
  reset_all();

  reset_time = process_time();
  print_statistics(mode, do_substitution);

  return exit_code;
}
