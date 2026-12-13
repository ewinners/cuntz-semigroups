#!/usr/bin/env python3
"""Verify the independent scalar Baer E4+N4 zero connecting-map certificate.

The mathematical reduction and genuine Steenrod-module construction are in
verification/independent-baer/PROOF.md. This checks the complete finite target
and both extending detectors; historical acceptance flags are not evidence.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / 'verification' / 'independent-baer'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', type=Path,
                    default=ROOT / 'build/verification/baer-extension.json')
args = parser.parse_args()
started = time.monotonic()
inputs = ['baer_scalar_engine.py', 'baer_adjoint_verification.py',
          'check_baer_target603_actual_bank.py',
          'baer_target603_candidate_certificate.json',
          'baer_extension_fresh_certificate.json',
          'baer_extension_fit_progress.json']
hashes = {name: hashlib.sha256((PACKAGE/name).read_bytes()).hexdigest()
          for name in inputs}

with tempfile.TemporaryDirectory(prefix='independent-baer-') as temp:
    work = Path(temp)
    for name in inputs:
        shutil.copy2(PACKAGE/name, work/name)
    sys.path.insert(0, str(work))
    from baer_scalar_engine import Normalizer, action, basis, eliminate, subsets
    from baer_adjoint_verification import transpose, check_relations

    target = json.loads((work/inputs[3]).read_text())
    extension = json.loads((work/inputs[4]).read_text())
    normalizer = Normalizer(603)
    assert target['coords'] == [list(c) for c in normalizer.coords]
    columns = [action(n, 603-n, j) for n, j in normalizer.coords]
    dimension = len(columns)
    differential_rank = len(eliminate(columns))
    assert (dimension, differential_rank) == (1168, 85)

    # Recompute the displayed cycles; do not trust saved cycle flags or rows.
    witnesses = []
    for n, r, v in [(256, 295, 52), (512, 91, 0)]:
        row = 0
        for k in subsets(r):
            if v+k < 177:
                row ^= 1 << normalizer.index[(n, r-k)]
        boundary = 0
        value = row
        while value:
            bit = value & -value
            boundary ^= columns[bit.bit_length()-1]
            value ^= bit
        assert boundary == 0
        witnesses.append(row)
    assert [int(v, 16) for v in target['witness_power_rows_hex']] == witnesses

    # This separate implementation expands all completed actual Adem bars,
    # including the odd-inner terms, and verifies their literal boundaries.
    completed = subprocess.run(
        [sys.executable, str(work/'check_baer_target603_actual_bank.py')],
        cwd=work, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if completed.returncode:
        raise RuntimeError(completed.stdout)
    bank = json.loads((work/'baer_target603_actual_bank_receipt.json').read_text())
    assert bank['passed'] and bank['independent_positive_rank'] == 1081

    def check_table(table, total):
        for raw_n, raw_mask in table.items():
            n, mask = int(raw_n), int(raw_mask, 16)
            assert 0 < n <= total and mask > 0
            allowed = sum(1 << j for j in basis(total-n))
            assert mask & ~allowed == 0

    tables = target['single_square_dual_tables']
    assert len(tables) == 2
    assert extension['upper_single_square_tables'] == tables
    target_checks, pairing = [], []
    for table in tables:
        check_table(table, 603)
        check = check_relations(603, transpose(table, 603))
        assert check['all_pairs_pass'], check
        target_checks.append(check)
        power_mask = sum(
            1 << i for i, (n, j) in enumerate(normalizer.coords)
            if (int(table.get(str(n), '0x0'), 16) >> j) & 1)
        pairing.append([(power_mask & w).bit_count() % 2 for w in witnesses])
    assert pairing == [[1, 0], [0, 1]]
    homology_dimension = dimension-differential_rank-bank['independent_positive_rank']
    assert homology_dimension == 2

    lower = extension['lower_single_square_table']
    check_table(lower, 607)
    first = check_relations(607, transpose(lower, 607),
                            transpose(tables[0], 603, selector=116, shift=4))
    second = check_relations(607, {},
                             transpose(tables[1], 603, selector=116, shift=4))
    assert first['all_pairs_pass'] and second['all_pairs_pass']

    # The supplementary five-plus-81 homogeneous-parameter assertion also
    # has complete retained masks. Recompute their relations and rank rather
    # than accepting the original receipt's dimension fields.
    lower_normalizer = Normalizer(607)
    lower_dimension = len(lower_normalizer.coords)
    assert lower_dimension == 1144
    lower_columns = [action(n, 607-n, j) for n, j in lower_normalizer.coords]
    lower_differential_rank = len(eliminate(lower_columns))
    gauges = [sum(1 << i for i, column in enumerate(lower_columns)
                  if (column >> j) & 1) for j in basis(607)]
    assert lower_differential_rank == len(eliminate(gauges)) == 81
    fit = json.loads((work/'baer_extension_fit_progress.json').read_text())
    assert fit['coords'] == [list(c) for c in lower_normalizer.coords]
    lower_rows = []
    for rec in fit['records']:
        a, b, j = rec['half_a'], rec['half_b'], rec['coefficient_t']
        assert 0 < a < 2*b and j in basis(607-a-b)
        assert rec['coefficient_v'] == 607-a-b-j
        row = lower_normalizer.row(a, b, j)
        assert row == int(rec['affine_normalized_row_hex'], 16) & ((1 << lower_dimension)-1)
        lower_rows.append(row)
    assert len(eliminate(lower_rows)) == 1058
    original_path = ROOT/'verification/additional-inputs/COMMON_HEAD_D607_INDEPENDENT_FULL_RECEIPT.json'
    original = json.loads(original_path.read_text())
    hashes[str(original_path.relative_to(ROOT))] = hashlib.sha256(original_path.read_bytes()).hexdigest()
    lower_checks, lower_duals = [], []
    for record in original['dualChecks']:
        table = record['originalVtMasks']
        check_table(table, 607)
        check = check_relations(607, transpose(table, 607))
        assert check['all_pairs_pass'], check
        lower_checks.append(check)
        mask = sum(1 << i for i, (n, j) in enumerate(lower_normalizer.coords)
                   if (int(table.get(str(n), '0x0'), 16) >> j) & 1)
        assert all((mask & row).bit_count() % 2 == 0 for row in lower_rows)
        lower_duals.append(mask)
    assert len(lower_duals) == 5 and len(eliminate(gauges+lower_duals)) == 86
    assert lower_dimension-lower_differential_rank-1058 == 5

receipt = {
    'status': 'PASS',
    'target_power_one_bar_dimension': dimension,
    'target_differential_rank': differential_rank,
    'target_actual_positive_boundary_rank': bank['independent_positive_rank'],
    'actual_positive_monomial_bars': bank['actual_monomial_bars'],
    'actual_odd_inner_bars': bank['actual_odd_inner_bars'],
    'target_homology_dimension': homology_dimension,
    'target_detector_checks': target_checks,
    'cycle_pairing_matrix': pairing,
    'first_detector_extension_check': first,
    'second_detector_extension_check': second,
    'lower_nonzero_single_square_degrees': len(lower),
    'lower_coefficient_terms': sum(int(v, 16).bit_count() for v in lower.values()),
    'lower_homogeneous_parameters': {
        'power_one_bar_dimension': lower_dimension,
        'differential_and_coboundary_rank': lower_differential_rank,
        'reconstructed_proper_boundary_rank': 1058,
        'full_detector_checks': lower_checks,
        'homology_dimension': 5,
        'homogeneous_cocycle_dimension': 86
    },
    'connecting_map_zero': True,
    'input_sha256': hashes,
    'verifier_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'seconds': time.monotonic()-started,
    'scope': ('Specified scalar Baer E4+N4 connecting map only, by the accompanying '
              'genuine-module and extending-detector proof. No reconstruction of '
              'the historical 41-degree cochain, frozen q28 programme, physical '
              'gauge exhaustion, or geometric continuation is asserted.')
}
args.output.parent.mkdir(parents=True, exist_ok=True)
args.output.write_text(json.dumps(receipt, indent=2)+'\n')
print(json.dumps(receipt, indent=2))
