# Build and verification

PDFs are supplied alongside editable sources. Compilation uses XeLaTeX with TeX Live 2026, Noto Serif and Noto Sans, DejaVu Sans Mono, Latin Modern Math and the additional Noto symbol fonts declared in the Unicode sources. The build script uses Python 3.12 and its standard library. Each paper contains its own definitions; included TeX and figures are retained.

The canonical publication repository is [ewinners/cuntz-semigroups](https://github.com/ewinners/cuntz-semigroups). Obtain the sources with:

```sh
git clone https://github.com/ewinners/cuntz-semigroups.git
cd cuntz-semigroups
```

For an existing publication checkout, update its remote with `git remote set-url origin https://github.com/ewinners/cuntz-semigroups.git`. Access remains restricted while the repository is private.

Run from the repository root:

```sh
python3 scripts/test_publication_checks.py
python3 scripts/check_publication.py
python3 scripts/build.py --jobs 4
python3 scripts/check_publication.py --pdfs
python3 scripts/check_repository_migration.py --pdfs
python3 scripts/check_certificates.py --full
python3 scripts/check_probe_examples.py
python3 scripts/check_local_eta_protection.py --output build/verification/local-eta-protection.json
python3 scripts/check_restored_steenrod_counts.py
python3 scripts/check_mixed_c5_eta.py
python3 scripts/check_point96_actual_chain.py
python3 scripts/check_cartan_boundary_inputs.py
python3 scripts/check_cp7_endpoint.py
```

The PDF option requires PyMuPDF 1.26.5. The finite suite requires Python 3.12 and Node.js 24. Its wrapper checks thirteen exact input digests and works in a fresh temporary directory. The full physical replay permits a two-gigabyte Node heap. Without `--full`, the command binds physical inputs but does not replay the complete boundary; the three smaller checks still run.

Use `python3 scripts/build.py --only scalar-targets` to build one paper. Multiple `--only` arguments are supported. `--changed` skips only documents whose complete declared input fingerprint and PDF digest match a successful record. TeX runs until references and the auxiliary navigation files stabilize, with a four-pass cap. The build compares auxiliary-file digests as well as rerun warnings, so a table of contents that changes without a warning still triggers another pass. Missing glyphs, undefined references, unstable labels and errors fail the build.

The [build catalog](catalog/build.json) binds PDFs to top-level source, included TeX and figures. PDF byte hashes may differ across platforms or engine versions because of metadata; reproducibility is successful compilation of the same source and mathematical content, not bitwise identity across TeX distributions.

`scripts/check_publication.py` verifies result destinations, local links, input digests and source/PDF bindings. It recomputes the complete recursive input set and its fingerprint, requires exact publication-catalog coverage, and rejects duplicate build records and references outside the checkout. The regression tests cover those failure cases, including private relative paths in auxiliary programs/data, numeric link fragments and graphics found through `\graphicspath`. The checker also requires every cataloged missing numerical input to retain a conditional scope and an explicit notice at the affected statement. With `--pdfs`, it opens every PDF and checks cited named destinations. Visual examination is separately sampled and reported; automated parsing is not described as visual reading of every page.

Continuous integration repeats the integrity regression tests, publication checks, the full finite suite, the small spectral-probe examples, the finite local protection calculation, the restored support and coordinate counts, and the finite nonzero-eta certificate from a checkout. A successful workflow is not mathematical verification of the entire collection. The [additional input catalog](verification/inputs.json) distinguishes essential replay inputs from auxiliary material, which is not all claimed to have been rerun. See the [dependency catalog](verification/dependencies.json) and [deferred calculations](docs/DEFERRED_CALCULATIONS.md).

The local protection verifier independently reconstructs the retained finite representative module, the degree-bounded Steenrod resolution rows and the lifted sphere map. It checks stems 10 and 11 through filtration 12 and internal degree 22, with its input digests recorded in the output. It replaces an unavailable auxiliary comparison driver; it does not assert Adams permanence or an uncomputed geometric coefficient. The small spectral-probe examples use a C++17 compiler.

The restored-count verifier binds two supplied coefficient files, checks all 489,184 tuple degrees, reconstructs the 47,700-monomial coefficient support and independently computes six finite coordinate counts. It replaces the missing support-count report. This check does not compute an Adem matrix rank or prove the surrounding geometric statements.

The nonzero-eta verifier reconstructs the finite positive cobar differential from the supplied coproduct and coaction, checks three explicit dual-function certificates against all 350 incoming columns, and reproduces six stated Ext dimensions. It replaces an unavailable auxiliary helper. The original driver filename remains a compatibility entry point to this checker. Both commands write JSON to standard output; they do not overwrite the supplied certificate. Adams permanence and the passage to unitary groups remain separate written arguments.

The [auxiliary reproducibility record](verification/auxiliary-reproduction.json) identifies six retained entry points with unavailable inputs in their stated modes, and five formerly blocked CP7 entry points now reproduced. The still-blocked code is supplied for inspection, but successful execution is not claimed. Published input digests describe the supplied files; original digests are retained where only paths or metadata were normalized. The thirteen essential finite-certificate payloads are byte-identical to their original versions.

The point-96 checker verifies the boundary of the supplied complete 4,322-term positive two-chain directly, with all actual Steenrod faces. It checks internal degree 198, the 26-term primary target, zero full boundary residual, and zero primary module boundary. This avoids unavailable producer intermediates without claiming to reproduce their construction or prove the geometric application.

The [bounded Cartan verifier](scripts/check_cartan_boundary_inputs.py) makes twelve full mathematical-payload comparisons against retained outputs and checks one newly supplied six-cell calculation. It reconstructs the specified three-variable action from the displayed Cartan/binomial formulas, instead of importing the unavailable historical helper. The 13 jobs cover the multiplicity-four/even-multiplicity rows, specified recipient comparisons, halving calibrations and a normalized bar chain. Timing and explicitly named producer-provenance fields are excluded from output equality; all mathematical fields and input hashes are checked. Run `python3 scripts/check_cartan_boundary_inputs.py`. This is finite algebraic verification, not a proof of geometric realization or Adams permanence.

The [original-producer limitations](verification/producer-limitations.json) distinguish unavailable construction programs or intermediate data from complete final witnesses that are supplied. The point-96 final witness has its direct portable check; three other literal-primary producer commands were not executed, and no new replay of their full numerical conclusions is claimed.

## Bibliographic integrity

The main publication check calls `scripts/check_bibliography.py` unconditionally, so the existing CI entrypoint validates all document-level reference bindings. For an isolated bibliography check, run `python3 scripts/check_bibliography.py --root .`. The regression entrypoint `python3 scripts/test_publication_checks.py` also discovers the bibliography tests in `tests/`.

The portable registry records the numbered entries, consulted versions, exact document bindings and explicitly allowed navigation links. The check detects undefined citations, duplicate keys, missing document coverage, scholarly URLs without numbered citations, known plain-text reference labels, citation-command overrides and private locators. It validates bibliographic structure and recorded metadata; mathematical applicability remains a separate review.

## Approved attribution metadata

The [publication metadata](catalog/publication-metadata.json) records the approved curator/contact attribution and binds the common TeX statement, collection citation, methodology and license. With `--pdfs`, the checker requires the PDF author metadata to equal `Elijah Winners (project curator and corresponding contact)` in every document. A bare name, empty value, or stale source override fails the check. The regression suite also retains the earlier pending-approval behavior in isolated fixtures.

## The checked macOS C++ environment

The tested macOS installation required an explicit SDK and matching deployment target because its default SDK was incompatible with the installed linker. The successful probe command was:

```sh
CXXFLAGS="-isysroot /Library/Developer/CommandLineTools/SDKs/MacOSX15.4.sdk -mmacosx-version-min=15.4" python3 scripts/check_probe_examples.py
```

This is a machine-specific compiler selection. The Ubuntu CI job uses its installed C++17 compiler without these macOS flags.

## Revised-edition reproduction record

The December 12 revision was rebuilt and checked from a new clean checkout. Its [reproduction record](verification/revision-reproduction.json), [bound-file manifest](verification/revision-reproduced-files.sha256) and [sampled visual record](verification/revision-visual-review.json) identify the tested commit and exact coverage. All eleven command groups and 45 integrity regressions passed. The [revision report](docs/REVISION_NOTES.md) distinguishes these results from the earlier edition's retained receipts.

## Repository migration

The [repository migration review](docs/REPOSITORY_MIGRATION.md) records the canonical URL, embedded-PDF navigation repair, distribution notices and historical exposure findings. Run the repository migration check shown above in addition to the existing publication suite. Historical reproduced-file manifests must be evaluated at the tested commits named in their original receipts; the [historical integrity record](verification/migration-history-integrity.json) confirms those bindings without rewriting them.

## Mathematical repairs and independent certificates

The [mathematical repair report](docs/MATHEMATICAL_REPAIRS_2026-12-13.md) records the corrections to the December 13 audit findings and the exact scope retained after repair. The independently reconstructed old81 checker verifies invariant coefficient ranks without historical inverse-row labels or physical chains. The independent Baer checker verifies a complete new scalar target boundary bank and both extending detectors; its [written proof](verification/independent-baer/PROOF.md) supplies the genuine-module and connecting-map argument. Both are invoked by `python3 scripts/check_certificates.py --full`, which the unchanged continuous-integration workflow already runs. For an individual rerun, use `python3 scripts/check_old81_coefficient_ranks.py` or `python3 scripts/check_baer_extension.py`. Their outputs go to `build/verification/`; the retained historical receipts are unchanged.

The CP7 endpoint replay, also invoked by the existing full-certificate suite, independently reconstructs the finite Thom module and missing relation table; see [the endpoint proof and scope](docs/CP7_ENDPOINT_RECONSTRUCTION.md). It compares complete mathematical payloads in a temporary directory and does not replace the geometric arguments.
