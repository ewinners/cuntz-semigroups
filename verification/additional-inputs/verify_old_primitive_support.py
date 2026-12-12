#!/usr/bin/env python3
"""Read-only support audit of the exact inherited degree-122 primitive.

The [Sq1|Sq1] part of a least-bit normalizer homotopy is empty. In a
compiled positive Adem row it occurs only in the row A_(1,1). Consequently
the final [Sq1|Sq1] coefficient is exactly the symmetric difference below;
no expansion of the other millions of ordinary bars is needed.
"""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'verification/stage5/physical'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    base_path = SOURCE / 'base_ordinary_chain_F2.json'
    rows_path = SOURCE / 'final_selected_rows_F2.json'
    base = json.loads(base_path.read_text())
    rows = json.loads(rows_path.read_text())
    assert all(len(x) == 7 and sum(x) == 122 for x in base + rows)
    base11 = {tuple(x[2:]) for x in base if x[:2] == [1, 1]}
    rows11 = {tuple(x[2:]) for x in rows if x[:2] == [1, 1]}
    final11 = base11 ^ rows11
    outside = [x for x in sorted(final11) if x[1] == 0 or x[0] % 2]
    witness = (0, 0, 0, 4, 116)
    assert witness in final11
    assert witness[1] == 0
    result = {
        'statement': 'The exact accepted old primitive is not supported in the positive-y, even-x submodule.',
        'coefficient_order': ['x', 'y', 'z', 'w', 't'],
        'half_bar': [1, 1],
        'actual_bar_with_identical_coefficient': [2, 2],
        'base_11_count': len(base11),
        'selected_11_count': len(rows11),
        'final_11_count': len(final11),
        'outside_primary_submodule_count': len(outside),
        'y_zero_count': sum(x[1] == 0 for x in outside),
        'odd_x_count': sum(x[0] % 2 for x in outside),
        'witness': list(witness),
        'witness_in_base': witness in base11,
        'witness_in_selected_rows': witness in rows11,
        'final_11_coefficients': [list(x) for x in sorted(final11)],
        'source_paths': [str(p.relative_to(ROOT)) for p in (base_path, rows_path)],
        'source_sha256': [sha(p) for p in (base_path, rows_path)],
        'verifier_sha256': sha(Path(__file__)),
        'scope': 'This audits the specified accepted primitive. It does not prove that no different supported primitive exists.'
    }
    out = ROOT/'build/auxiliary/OLD_PRIMITIVE_SUPPORT_RECEIPT.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items()
                      if k != 'final_11_coefficients'}, indent=2))


if __name__ == '__main__':
    main()
