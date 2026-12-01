[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

AMulet 2.3 - AIG Multiplier Examination Tool
================================================================================

Our tool AMulet 2.3 is able to verify and certify unsigned and signed 
integer multipliers given as AIGs. Certificates can be written in the PAC
format or as Lean 4 proofs.

For further information we refer to the paper

Daniela Kaufmann, Armin Biere. 
 [`AMulet 2.0 for Verifying Multiplier Circuits.`](https://danielakaufmann.at/kaufmannbiere-tacas21/)
In Proc. 14th Intl. Conference on Tools and Algorithms for the Construction and Analysis of Systems (TACAS), 8 pages, 2021.

and the corresponding website http://fmv.jku.at/amulet2  
  
----------------------------------------------------------------  
  
Dependencies: `libgmp` (https://gmplib.org/) and `CaDiCaL 3.0.1`
(https://github.com/arminbiere/cadical), which is linked as a library and used
for the equivalence check of adder substitution.

Use `./configure.sh && make` to configure and build `AMulet 2.3`.

CaDiCaL is not shipped with AMulet. By default `configure.sh` uses a build of
CaDiCaL 3.0.1 in `../cadical`, which you can set up with

    git clone --branch rel-3.0.1 https://github.com/arminbiere/cadical.git ../cadical
    (cd ../cadical && ./configure && make)

Use `./configure.sh --cadical=DIR` (or set `$CADICAL`) for a build elsewhere, of
any version; a directory counts when it contains both `src/cadical.hpp` and
`build/libcadical.a`. Certificates written with `-substitute -lean-reflect`
contain CaDiCaL's LRAT proof, which differs between CaDiCaL versions.

Checking Lean certificates additionally needs Lean 4 and Mathlib, see
`Lean certificates` below. AMulet itself does not need them.


usage : `amulet <mode> <input.aig> <output files> [<option> ...]`

Depending on the `<mode>` the `<output files>` and `<options>` have to be set accordingly:


    <mode> = -substitute:
      <output files> =  2 output files need to be passed in the following order 
        <out.cnf>:        miter for checking the equivalence of the substituted adder 
        <out.aig>:        rewritten aiger is stored in this file` 

      <option> = the following options are available 
        -h | --help       print this command line summary 
        -v<1,2,3,4>       different levels of verbosity  (default -v1)
        -signed           option for signed integer multipliers 

      Combining `-substitute` with `-verify` or `-certify` runs the whole flow
      in a single call, see below.


    <mode> = -verify:
      <output files> =  no output files are required 
      
      <option> = the following options are available 
         -h | --help           print this command line summary 
         -v<1,2,3,4>           different levels of verbosity (default -v1) 
         -signed               option for signed integer multipliers    
         -no-counter-examples  do not generate and write counter examples
         -substitute           apply adder substitution first and discharge the
                               equivalence with the built-in SAT solver
         -composed             with -substitute: decide the substitution by an
                               equivalence check of the whole circuit instead
                               of the adder miter
     
     
    <mode> = -certify:
      <output files> =  3 output files need to be passed in the following order
        <out.polys>:      initial polynomial set 
        <out.proof>:      proof rules (depending whether PAC proof or NS proof is generated),
                          or the Lean 4 proof with -lean
        <out.spec> :      spec which should be checked 
      
      <option> = the following options are available 
         -h | --help           print this command line summary 
         -v<1,2,3,4>           different levels of verbosity (default -v1) 
         -signed               option for signed integer multipliers 
         -no-counter-examples  do not generate and write counter examples
         -substitute           apply adder substitution first, see -verify

         -p1          expanded proof (no linear combinations, only multiplication and addition)
         -p2          middle condensed proof(sequence of linear combinations, default)
         -p3          condensed proof(one single linear combination)

         -lean          write a Lean 4 proof to <out.proof> instead of a PAC proof
         -lean-steps    one Lean theorem per proof rule instead of one have-chain
                        (implies -lean)
         -lean-char     discharge the modulus via reduce_mod_char instead of
                        two_pow_eq_zero (implies -lean)
         -lean-reflect  write the circuit and the certificate as data for the
                        reflective checker instead of as proof terms
                        (implies -lean)


exit code:

    0      -verify / -certify: CORRECT MULTIPLIER
           -substitute: output files written (rewritten aig or trivial miter)
    1      -verify / -certify: INCORRECT MULTIPLIER
    >= 10  error (wrong arguments, parsing error, cannot write file, ...)
    26     operands of different width (e.g. a 16x12 multiplier), not supported


Integrated adder substitution
--------------------------------------------------

Multipliers with a non-trivial final stage adder (`cl`, `ks`, `bk`, `lf`, ...)
are out of reach for the algebraic method on its own. They are handled by adder
substitution, which replaces the final stage adder by a ripple-carry adder and
checks the two adders for equivalence with a SAT solver. Up to AMulet 2.2 this
took three calls and two intermediate files:

    amulet -substitute in.aig miter.cnf rewritten.aig
    cadical miter.cnf                                    # expect UNSAT
    amulet -verify rewritten.aig

Passing `-substitute` together with `-verify` or `-certify` does the same in one
call, with CaDiCaL linked in as a library, so neither the CNF miter nor the
rewritten AIG is ever written to disk:

    amulet -substitute -verify  in.aig
    amulet -substitute -certify in.aig out.polys out.proof out.spec

The clauses handed to the solver are exactly the ones `-substitute` writes to
its output file, and the certificate produced by the combined call is identical
to the one produced by certifying the rewritten AIG separately.

If no final stage adder can be identified, or if the miter turns out to be
satisfiable, the substitution is discarded and the original AIG is verified,
which is always sound.

The standalone `-substitute` mode is unchanged.


Lean certificates
--------------------------------------------------

With `-lean`, `-certify` writes a Lean 4 proof to `<out.proof>` instead of a PAC
proof. The Lean library that checks these files is in `lean/`
(see `lean/README.md`):

    amulet -certify in.aig out.polys out.lean out.spec -lean
    cd lean && lake build PacSat          # once
    cd lean && lake env lean /path/to/out.lean

There are two kinds of Lean certificates:

  * `-lean` (with `-lean-steps`, `-lean-char`): the certificate is replayed as
    Lean proof terms, one `linear_combination` per proof rule. The file ends in
    `#print axioms spec_holds`, which uses no axioms beyond Lean's kernel
    (`propext`, `Quot.sound`). Practical for small multipliers only.

  * `-lean-reflect`: the input file itself and the certificate are embedded as
    data and checked by a verified checker in one `native_decide`, which is
    much faster but puts the Lean compiler in the trusted base. The file ends in
    `theorem is_multiplier`: the output word of the circuit described by the
    bytes of `in.aig` is the product of its operands, as bit vectors (`toNat`,
    or `toInt` with `-signed`).

Together with `-substitute`, `-lean-reflect` also checks the substitution
instead of trusting it: CaDiCaL emits an LRAT refutation of the original and the
rewritten circuit differing, and the generated file carries it together with
the rewritten circuit and the correspondence between the two. The theorem is
then still about the circuit that was read, not the rewritten one:

    amulet -substitute -certify in.aig out.polys out.lean out.spec -lean-reflect

The two circuits are compared over a shared set of variables, so the partial
product network is encoded once and the refutation is about the two adders
only. On this path the substitution is decided by that check of the whole
circuit rather than by the adder miter (`-composed` selects the same check
without writing a certificate).


--------------------------------------------------
01.12.2026 AMulet 2.3:
  - Integrated adder substitution: `-substitute -verify` and
    `-substitute -certify` run the whole flow in one call, using CaDiCaL as a
    library. CaDiCaL (3.0.1 by default) is now a build dependency.
  - Lean 4 certificates (`-lean`, `-lean-steps`, `-lean-char`, `-lean-reflect`),
    with the checking library in `lean/`.
  - The exit code is now 0 for CORRECT and 1 for INCORRECT MULTIPLIER (it was
    inverted), and long input file names no longer overflow the name of the
    counter-example file.
  - Multipliers whose operands have different widths are rejected (exit code 26)
    instead of being verified as if they were square.
  - Gate constraints are no longer written into the proof file (issue #7).

28.10.2022 AMulet 2.2:
  - Several bugfixes in the slicing routine, described in our TAP'22 paper [`Fuzzing and Delta Debugging And-Inverter Graph Verification Tools.`](https://danielakaufmann.at/wp-content/uploads/2022/07/TAP_Kaufmann.pdf)

10.09.2021 AMulet 2.1:
  - Reducing memory usage by changing data structure of polynomials

17.02.2021 AMulet 2.1:  
  - Instead of PAC and NSS we now support LPAC on different abstraction levels
    See https://github.com/d-kfmnn/pacheck2 for a corresponding proof checker.
           
  - Optimized polynomial generation 

