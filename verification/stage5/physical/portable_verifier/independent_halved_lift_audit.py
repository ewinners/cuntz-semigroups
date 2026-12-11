"""Independent exhaustive audit of the halved-to-actual positive bar lift.

The operation-product identity is checked in the actual admissible basis.
Every coefficient-action term in an added odd correction is zero because
the physical coefficient module is even. This is not an algebra section.
"""
from math import comb
from pathlib import Path
import hashlib
import json
import time

HERE = Path(__file__).resolve().parent

def parity(n, k):
    return int(0 <= k <= n and comb(n, k) % 2 == 1)

def pair_product(a, b):
    if a >= 2*b:
        return {(a, b)}
    out = set()
    for j in range(a//2 + 1):
        if parity(b-j-1, a-2*j):
            out.add((a+b-j, j) if j else (a+b,))
    return out

start = time.time()
count = 0
corrected_pairs = 0
correction_terms = 0
max_terms = 0
audit_records = []
for total in range(2, 123):
    for a in range(1, total):
        b = total-a
        doubled = {tuple(2*k for k in w) for w in pair_product(a, b)}
        actual = pair_product(2*a, 2*b)
        corrections = set()
        if a < 2*b:
            for j in range((a-1)//2 + 1):
                if parity(b-j-1, a-2*j-1):
                    left, right = 2*a+2*b-2*j-1, 2*j+1
                    assert left >= 2*right and left > 0 and right > 0
                    assert left+right == 2*total
                    assert left % 2 == right % 2 == 1
                    corrections.add((left, right))
        assert actual ^ corrections == doubled, (a, b)
        count += 1
        corrected_pairs += bool(corrections)
        correction_terms += len(corrections)
        max_terms = max(max_terms, len(corrections))
        audit_records.append([a, b, sorted(corrections)])

canonical = json.dumps(audit_records, separators=(',', ':')).encode()
receipt = {
    'schema': 'independent-halved-to-actual-bar-lift-v1',
    'all_passed': True,
    'positive_pairs_checked': count,
    'max_half_total_degree': 122,
    'max_actual_total_degree': 244,
    'pairs_requiring_odd_correction': corrected_pairs,
    'odd_correction_terms_checked': correction_terms,
    'maximum_corrections_per_pair': max_terms,
    'canonical_pair_records_sha256': hashlib.sha256(canonical).hexdigest(),
    'verifier_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'seconds': time.time()-start,
    'method': 'Integer binomial Adem coefficients; actual admissible operation-product identity; positivity, parity, and degree checks for every correction.',
    'scope': 'Constructive full-A lift for all simple-square two-bar terms in the physical degree122 certificate. Requires an even actual coefficient module. Does not establish physical zero residual or any general higher-Tor isomorphism.'
}
assert count == 7381
(HERE/'INDEPENDENT_HALVED_LIFT_AUDIT_RECEIPT.json').write_text(json.dumps(receipt, indent=2)+'\n')
print(json.dumps(receipt, indent=2))
