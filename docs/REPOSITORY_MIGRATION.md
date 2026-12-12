# Repository migration and release review

The canonical publication repository is [ewinners/cuntz-semigroups](https://github.com/ewinners/cuntz-semigroups). The publication repository remains private. This migration does not publish a release or change repository visibility, and the original private research archive remains unchanged.

## Current references and preserved content

The former publication name was gardella-perera-publication. Active collection URLs now use the canonical name in the citation record, curator-credit document, shared LaTeX metadata, README citation and license guidance. The revision report's commit link uses the new repository path while retaining the exact original commit identifier. Local publication remotes that used the former GitHub URL have been updated; local verification checkouts that intentionally point to another local checkout retain those sources.

The approved attribution, AI-methodology disclosure, license grant and README section order are preserved. Principal results still precede the methodology statement. Mathematical statements and proofs are unchanged. The only manuscript prose change clarifies the distribution and execution instructions for a historical expanded Singer-bank implementation; its numerical statements and historical hashes remain intact.

Every publication includes the common metadata, so all 192 publication PDFs are rebuilt. Inspection of raw PDF annotations also identified 7,994 malformed cross-document named links in 105 baseline PDFs. The common LaTeX adapter now converts URI-style named-destination fragments into exact PDF destination names. The new [navigation check](../scripts/check_repository_migration.py) checks the actual annotation objects, including destination names, page arrays, repository paths and unsafe actions. It does not treat a malformed PDF destination as valid by normalizing it during verification.

A clean-build experiment identified a separate stale table-of-contents issue: a second TeX pass could finish without a rerun warning while the auxiliary navigation files were still changing. The build now requires both clear diagnostics and stable auxiliary-file digests before accepting the PDF, within the existing four-pass limit.

## Privacy and historical exposure

The [migration audit](../verification/migration-audit.json) records the reviewed baseline, scope and redacted findings. The full reachable baseline history consists of seven commits and 1,188 distinct blobs, including 387 historical PDF versions and 18,317 pages. The review found no confirmed credentials, private archival web links, unintended personal contacts or raw conversation transcripts. All four existing Actions runs and their three complete job logs were reviewed; the initial invalid workflow had no executed job. No existing artifacts, releases, issues or pull requests were returned by the audited GitHub endpoints.

Three earlier commits retain internal workspace references or operational paragraphs in earlier versions of geometric-comparison-methods, torsion-coherence-and-local-gauges and cp-colour-constructions-and-obstructions. These fragments were removed from the current edition but remain accessible in Git history. The audit identifies the exact affected commits and source/PDF locations without repeating the workspace locator. Historical Actions logs retain the former publication name as ordinary checkout provenance.

The repository therefore cannot be represented as containing no internal historical material. The historical fragments have been preserved, consistent with the instruction to retain evidence and integrity manifests. Resolving or explicitly accepting that exposure remains a public-release decision. This migration keeps the repository private and does not rewrite history or delete Actions evidence.

## Distribution rights and public dependencies

The [third-party notices](../THIRD_PARTY_NOTICES.md) distinguish original project material from physically incorporated font subsets, Pandoc template boilerplate and license texts. Complete applicable upstream notices are included under docs/licenses. No cited journal article or preprint, standalone font package or external software distribution was found bundled in the repository. The three project figure PDFs are retained with their applicable font notices. The rights assessment is based on the supplied project provenance and the inspected distribution; it is not a universal originality or plagiarism certification.

The principal manuscript sources, included proofs, build inputs and supplied verification instructions use files in this repository or identified external literature. No project-private archive, ChatGPT workspace or Google Drive access is required for the retained local proof/build closure. The repository itself requires authorized access while it remains private.

The [historical Singer-bank record](../verification/historical-singer-bank.json) preserves the original archive and decoded-bank hashes. Those historical artifacts are not distributed, and their expanded-bank counts are not claimed to have been rerun in this edition. The manuscript now points to the supplied complete physical-seed replay and the constructive positive-primitive argument, with their distinct scope made explicit.

The pre-existing 195 unavailable or ambiguous computational-input references span 79 indexed results and 122 distinct input labels in supplementary papers and notes. They are numerical dependencies, not missing bibliographic entries, and their conditional qualifications are unchanged. Comprehensive independent human mathematical verification remains unperformed, as disclosed throughout the collection.

## Verification and historical integrity

The [historical integrity check](../verification/migration-history-integrity.json) validates the older 464-file and 480-file manifests against their respective recorded tested commits. Their original receipts and manifests remain byte-identical; they are not reinterpreted as checks of the migrated files. The [citation validation](../verification/migration-citation-check.json) checks the migrated collection record against the official CFF 1.2.0 schema.

Current source/PDF bindings are recorded in [catalog/build.json](../catalog/build.json). The [build instructions](../BUILD.md) and [verification guide](../verification/README.md) give the reproducible checks. Successful integrity checks, finite computations and CI establish their stated execution scope; they do not certify every mathematical theorem or establish comprehensive novelty.
