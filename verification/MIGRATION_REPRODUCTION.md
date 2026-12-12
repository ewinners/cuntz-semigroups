# Migration reproduction

The migrated publication payload was tested at [commit 71c456409c201dbe1b8683e055bcf544dd46769d](https://github.com/ewinners/cuntz-semigroups/commit/71c456409c201dbe1b8683e055bcf544dd46769d). This record-only addition contains six new files and changes none of that commit's 795 tracked files. The [execution record](migration-reproduction.json) gives the exact commands, runtime, timings and log digests. The [manifest](migration-reproduced-files.sha256) binds every tracked file at the tested commit, including delivered PDFs, source inputs, catalogs, distribution notices and older verification evidence.

All thirteen command groups and all 67 integrity regressions passed. A new clean checkout rebuilt all 192 publications successfully, with stable auxiliary files and no missing-glyph, undefined-reference or unstable-reference failures. The [PDF comparison](migration-pdf-reproduction.json) records identical extracted page text and page rectangles for the 192 regenerated publication PDFs plus three unchanged figure PDFs, covering 195 files and 9,268 pages. Binary PDF hashes can differ because of timestamps and identifiers; both delivered and rebuilt digests are retained.

The delivered and rebuilt navigation checks each examined 41,441 link annotations. They validated exact named destinations, local file targets, explicit page destinations and the canonical repository links. The [sampled visual review](migration-visual-review.json) records inspection of eleven selected pages in seven PDFs. The [independent implementation review](migration-independent-review.json) records the frozen-file comparison, protected content, historical-manifest checks and independently retested corrections.

To rerun the commands, follow [BUILD.md](../BUILD.md) in a fresh checkout of the tested commit. To check the supplied manifest without changing the current checkout, run this from the repository root:

```sh
python3 - <<'PY'
from pathlib import Path
import hashlib, json, subprocess
record = json.loads(Path("verification/migration-reproduction.json").read_text())
manifest = Path("verification/migration-reproduced-files.sha256").read_bytes()
assert hashlib.sha256(manifest).hexdigest() == record["manifest"]["sha256"]
lines = manifest.decode().splitlines()
for line in lines:
    digest, path = line.split("  ", 1)
    data = subprocess.check_output(["git", "show", record["tested_commit"] + ":" + path])
    assert hashlib.sha256(data).hexdigest() == digest, path
assert len(lines) == record["manifest"]["file_count"]
print("Verified", len(lines), "files at", record["tested_commit"])
PY
```

The original reproduction receipts and their manifests remain unchanged and retain their original tested commits. This new manifest binds the migration implementation; it does not attempt to hash itself or the later receipt-only addition. The final commit's [GitHub Actions checks](https://github.com/ewinners/cuntz-semigroups/actions) provide the separately observable CI result.

The historical distribution check found no deleted-only assets and no font family beyond those covered by the [current notice bundle](../THIRD_PARTY_NOTICES.md). Old commit snapshots intentionally predate those added notices; a separately redistributed historical snapshot should be accompanied by the applicable current font and Pandoc notices.

The repository remains private. The [migration review](../docs/REPOSITORY_MIGRATION.md) describes preserved internal fragments in older reachable commits, the undistributed historical expanded Singer-bank run, the existing conditional computational-input references and the limits of mathematical review. Passing these finite and integrity checks does not remove those qualifications or authorize public release.
