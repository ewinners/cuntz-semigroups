# Exact verification materials

The full suite checks the complete physical positive two-bar boundary, the symbolic bar identity, the halved-to-ordinary Steenrod correction, the degree-33 $C_5$ calculation, the independent coefficient ranks the independent scalar Baer extension, and the CP7 endpoint finite comparisons. The [digest list](certificate-inputs.sha256) binds the thirteen original data and program files; the [input catalog](inputs.json) separately binds the new independent programs and witnesses. Run `python3 scripts/check_certificates.py --full` from the repository root. It executes seven checks, runs temporary certificate computations in fresh directories and writes results under `build/verification/`.

The physical replay uses six tuple/row datasets totaling 1,203,023 tuples. A zero residual concerns that specified primary and positive two-chain. The [physical-action proof](stage5/proofs/physical-action.md), [ordinary-operation lift](stage5/proofs/halved-lift.md) and [positive-primitive argument](stage5/proofs/positive-primitive.md) explain its algebraic interpretation. Geometric applications require their separate comparison and induction arguments.

| Check | Content | Executable |
|---|---|---|
| Full physical boundary | Applies the physical action to all rows and checks the exact final residual. | [JavaScript](stage5/physical/portable_verifier/verify_complete_physical_certificate.js) |
| Symbolic bar identity | Independently checks the normalized-bar algebra used by the compiler. | [Python](stage5/physical/portable_verifier/independent_symbolic_bar_audit.py) |
| Actual Adem lift | Checks the correction from halved-degree bars to ordinary Steenrod bars. | [Python](stage5/physical/portable_verifier/independent_halved_lift_audit.py) |
| Degree-33 $C_5$ | Reproduces the exact finite $A(2)$ linear-algebra certificate. | [Python](unitary-inclusion/verify_c5_a2_certificates.py) |
| Independent coefficient ranks | Reconstructs the invariant old81 ranks and intersections. | [Python](../scripts/check_old81_coefficient_ranks.py) |
| Independent Baer extension | Rechecks actual boundaries, complete detectors and their extensions. | [Python](../scripts/check_baer_extension.py) |

The [additional-input catalog](inputs.json) retains distinct numerical data, negative certificates and programs used by supplementary mathematics. The [dependency catalog](dependencies.json) links them to proof locations. Those computations are not all executed by this suite. Numerical summaries do not replace missing coefficients; conditional conclusions are identified in the text.

Some supplemental JSON records have private administrative locators removed or replaced by input basenames. Mathematical coefficients and numerical data are retained; the catalog distinguishes published and original digests when metadata changed. The thirteen essential files are unchanged. Repeated data and administrative checkpoint containers are excluded.

No Lean proof or general-purpose finite-algebraic-comparison implementation is claimed. The decision theorem is supported by its explicit finite construction and termination proof.

## Additional reproduced calculations

The [CP7 endpoint verifier](../scripts/check_cp7_endpoint.py) reconstructs the missing Thom module and relation table, reproduces the primary, local-repair and global torsion comparisons, and checks the finite data underlying the [multiplicity-three endpoint proof](../docs/CP7_ENDPOINT_RECONSTRUCTION.md). Run `python3 scripts/check_cp7_endpoint.py`. The isolated replay preserves archived bytes, compares mathematical payloads and records current input digests; it does not establish geometric realization or Adams permanence by computation.

The [local protection verifier](../scripts/check_local_eta_protection.py) reconstructs the finite representative module from the retained definitions and independently reproduces its degree-bounded resolution rows, multiplication maps and lifted sphere map. Run `python3 scripts/check_local_eta_protection.py --output build/verification/local-eta-protection.json`. Its six input digests and actual computed rows are recorded in the output. The result concerns the stated finite algebraic range and does not establish Adams permanence or the uncomputed geometric coefficient. The original auxiliary comparison driver was unavailable; this supplied replacement makes the specified calculation reproducible.

The [small spectral-probe verifier](../scripts/check_probe_examples.py) compiles and runs the retained C++17 examples, comparing their output with exhaustive finite checks. These examples exercise the finite combinatorial constructions without implementing the entire general decision theorem.

The [restored support and coordinate-count verifier](../scripts/check_restored_steenrod_counts.py) binds the two supplied stage-five coefficient files and checks all 489,184 tuple degrees, the exact 47,700-monomial support and six finite coordinate counts. Run `python3 scripts/check_restored_steenrod_counts.py`. The missing historical support-count report is unnecessary for this reproduced assertion. The separate unavailable diagonal-coinvariant table remains a conditional input where cited. This is a coefficient-support and dimension check, not an Adem-rank or geometric proof.

The [finite nonzero-eta checker](../scripts/check_mixed_c5_eta.py) binds the supplied coproduct/coaction and explicit dual-function certificate. It reconstructs the finite cobar differential and ranks, checks all 350 incoming columns for three cycles, and reproduces six Ext dimensions. Run `python3 scripts/check_mixed_c5_eta.py`. The [earlier driver filename](additional-inputs/mixed_c5_nonzero_eta_certificate.py) now forwards to the same checker because its original auxiliary helper was unavailable. The input catalog distinguishes the original driver digest from the replacement digest. This finite replay does not automate the separate permanence or unitary-group proofs.

The [bounded Cartan verifier](../scripts/check_cartan_boundary_inputs.py) makes twelve full mathematical-payload comparisons against retained outputs and checks one newly supplied six-cell calculation. It reconstructs the specified three-variable action from the displayed Cartan/binomial formulas, instead of importing the unavailable historical helper. The 13 jobs cover the multiplicity-four/even-multiplicity rows, specified recipient comparisons, halving calibrations and a normalized bar chain. Timing and explicitly named producer-provenance fields are excluded from output equality; all mathematical fields and input hashes are checked. Run `python3 scripts/check_cartan_boundary_inputs.py`. This is finite algebraic verification, not a proof of geometric realization or Adams permanence.

The [original-producer limitations](producer-limitations.json) distinguish unavailable construction programs or intermediate data from complete final witnesses that are supplied. The point-96 final witness has its direct portable check; three other literal-primary producer commands were not executed, and no new replay of their full numerical conclusions is claimed.

## Repository identity and historical records

The canonical collection is [ewinners/cuntz-semigroups](https://github.com/ewinners/cuntz-semigroups). Run the [repository and PDF navigation check](../scripts/check_repository_migration.py) with its PDF option, as shown in [BUILD.md](../BUILD.md). The [migration review](../docs/REPOSITORY_MIGRATION.md) explains the updated bindings and preserves the scope of earlier commit-specific receipts. The [historical expanded-bank record](historical-singer-bank.json) distinguishes an undistributed historical implementation from the supplied portable physical-seed replay.

## Independent calculations supplied with the mathematical repairs

`python3 scripts/check_old81_coefficient_ranks.py` independently reconstructs the old81 invariant coefficient ranks by ordinary polynomial Steenrod squares and exact elimination. It proves the quotient and intersection dimensions recorded in [old81-independent-ranks.json](old81-independent-ranks.json), while excluding the frozen coordinate names, chosen q28 programme and physical-chain assertions.

`python3 scripts/check_baer_extension.py` verifies the complete finite witnesses for the scalar Baer zero connecting map. The [proof](independent-baer/PROOF.md) explains the genuine Steenrod module, target completeness and extending-detector argument. The [reproduction receipt](baer-independent-verification.json) records the initial portable replay. Every subsequent run recomputes the checks into `build/verification/` without accepting saved status flags as proof or overwriting historical records. The new 51-degree lower cochain is distinguished from the unavailable historical 41-degree cochain.

The existing `python3 scripts/check_certificates.py --full` command also runs both independent checks and propagates any failure. The unchanged GitHub Actions workflow invokes that command.
