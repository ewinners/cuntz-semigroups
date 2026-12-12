#!/usr/bin/env python3
"""Exact, scoped finite Laurent-slice detector for the literal (4,18,96).

Only one-variable first extensions and old-module indecomposable hit rows
are computed.  No full appended module or full new Ext computation occurs.
The old auxiliary cutoff t^27=0 makes (w+t)^96=w^96 exactly.
"""
from pathlib import Path
from functools import lru_cache
from math import comb
import hashlib
import json
import resource
import time

from first_extension_adem_constraints import FirstExtension, bits
from surface_first_extension_adem_constraints import SurfaceThomModule, polynomials

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "build/auxiliary/LITERAL_4_18_96_FINITE_LAURENT_SLICE_DETECTORS.json"


def binomial_parity(n, k):
    if k < 0:
        return 0
    if n >= 0:
        return int(k <= n and (k & ~n) == 0)
    return comb(k - n - 1, k) & 1


class LaurentSlice:
    """Shift of span(w^-97,...,w^-1), with bottom degree normalized to zero."""
    def __init__(self, a):
        self.L = 96
        self.top = 122 - a
        self.basis = [(e,) for e in range(97)]
        self.index = {z: i for i, z in enumerate(self.basis)}
        self.degrees = list(range(97))
        self.by_degree = {d: ([d] if d <= 96 else []) for d in range(self.top + 1)}

    @lru_cache(None)
    def square_column(self, n, j):
        if n == 0:
            return 1 << j
        if j + n > 96:
            return 0
        return (1 << (j + n)) if binomial_parity(j - 97, n) else 0

    def square(self, n, vector):
        out = 0
        for j in bits(vector):
            out ^= self.square_column(n, j)
        return out


def verify_admissible_module(module):
    checks = 0
    for j in range(97):
        for total in range(2, 97 - j):
            for a in range(1, total):
                b = total - a
                if a >= 2 * b:
                    continue
                lhs = module.square(a, module.square_column(b, j))
                rhs = 0
                for t in range(a // 2 + 1):
                    if comb(b - 1 - t, a - 2 * t) & 1:
                        rhs ^= module.square(total - t, module.square_column(t, j))
                assert lhs == rhs
                checks += 1
    return checks


def equation(extension, a, b, j):
    row = extension.functional(a, extension.module.square_column(b, j))
    for t in range(a // 2 + 1):
        if comb(b - 1 - t, a - 2 * t) & 1:
            row ^= extension.functional(a + b - t, extension.module.square_column(t, j))
    return row


def detect_cocycle(extension, functional, residual):
    free = residual.bit_length() - 1
    assert free not in extension.pivots
    vector = 1 << free
    for p in sorted(extension.pivots):
        row, _ = extension.pivots[p]
        if (row & vector).bit_count() & 1:
            vector ^= 1 << p
    assert all(not ((row & vector).bit_count() & 1)
               for row, _ in extension.pivots.values())
    assert (functional & vector).bit_count() & 1
    return vector


def reduce_hit(module, a, polynomial):
    pivots = {}
    rows = []
    for q in (1 << k for k in range(a.bit_length())):
        if q > a:
            continue
        for j in module.by_degree[a - q]:
            vector = module.square_column(q, j)
            if not vector:
                continue
            row_number = len(rows)
            rows.append((q, j, vector))
            certificate = 1 << row_number
            while vector:
                p = vector.bit_length() - 1
                if p not in pivots:
                    pivots[p] = (vector, certificate)
                    break
                old, witness = pivots[p]
                vector ^= old
                certificate ^= witness
    target = 0
    for monomial in polynomial:
        target ^= 1 << module.index[monomial]
    residual = target
    certificate = 0
    while residual:
        p = residual.bit_length() - 1
        if p not in pivots:
            break
        old, witness = pivots[p]
        residual ^= old
        certificate ^= witness
    data = {
        "degree": a,
        "homogeneous_dimension": len(module.by_degree[a]),
        "hit_generator_rows": len(rows),
        "hit_rank": len(pivots),
        "p_monomials": sorted(polynomial),
        "p_is_hit": residual == 0,
    }
    if not residual:
        check = 0
        witness = []
        for i in bits(certificate):
            q, j, vector = rows[i]
            check ^= vector
            witness.append({"Sq": q, "monomial": module.basis[j]})
        assert check == target
        data["hit_certificate"] = witness
    else:
        free = residual.bit_length() - 1
        functional = 1 << free
        for p in sorted(pivots):
            row, _ = pivots[p]
            if (row & functional).bit_count() & 1:
                functional ^= 1 << p
        assert all(not ((v & functional).bit_count() & 1) for _, _, v in rows)
        assert (target & functional).bit_count() & 1
        data["lambda_nonzero_monomials"] = [module.basis[j] for j in bits(functional)]
    return data


def save(report):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2) + "\n")


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (300, 300))
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    start = time.monotonic()
    report = {
        "scope": __doc__,
        "status": "running",
        "old_weights": [4, 18],
        "appended_weight": 96,
        "old_auxiliary_cutoff": 26,
        "new_primary_degree": 122,
        "slice_L": 96,
        "frobenius_binomials_1_through_26_zero":
            all(binomial_parity(96, j) == 0 for j in range(1, 27)),
        "coefficient_degrees_tested": list(range(26)),
        "degrees_26_through_51_reason": "The old primary has degree at most25 and F=w^-97, so E is exactly zero.",
        "recipients": [],
        "old_hits": [],
        "formal_witnesses": [],
    }
    assert report["frobenius_binomials_1_through_26_zero"]
    save(report)
    first = LaurentSlice(0)
    report["one_variable_full_Adem_action_checks"] = verify_admissible_module(first)
    V = [e for e in range(97) if comb(192 - e, e) & 1]
    report["V192_exponents"] = V
    possible = []
    for a in range(26):
        module = LaurentSlice(a)
        extension = FirstExtension(module)
        extension.impose_adem()
        functional = 0
        for e in V:
            functional ^= extension.functional_column(module.top - e, e)
        residual, witness = extension.reduce(functional)
        data = {
            "old_coefficient_degree": a,
            "Laurent_target_degree": 25 - a,
            "shifted_top_degree": module.top,
            "variables": [{"Sq": q, "w_exponent": j - 97}
                          for q, j in extension.variables],
            "constraint_count": extension.constraint_count,
            "constraint_rank": len(extension.pivots),
            "gauge_rank": extension.gauge_rank(),
            "Ext1_dimension": len(extension.variables) - len(extension.pivots),
            "functional_mask_hex": hex(functional),
            "residual_mask_hex": hex(residual),
            "slice_functional_nonzero": bool(residual),
        }
        if residual:
            cocycle = detect_cocycle(extension, functional, residual)
            data["detecting_cocycle"] = [
                {"Sq": extension.variables[k][0],
                 "w_exponent": extension.variables[k][1] - 97}
                for k in bits(cocycle)
            ]
            possible.append(a)
        else:
            check = 0
            certificate = []
            for k in bits(witness):
                p, q, j = extension.constraint_meta[k]
                check ^= equation(extension, p, q, j)
                certificate.append({"a": p, "b": q, "w_exponent": j - 97})
            assert check == functional
            data["Adem_boundary_certificate"] = certificate
        report["recipients"].append(data)
        save(report)
        print(json.dumps({"stage": "recipient", "a": a,
                          "Ext1": data["Ext1_dimension"],
                          "functional_nonzero": bool(residual)}), flush=True)
        extension.functional_column.cache_clear()
        module.square_column.cache_clear()
    report["recipient_nonzero_degrees"] = possible
    if possible:
        old = SurfaceThomModule((4, 18), 0)
        primary = polynomials(old)["primary_y1"]
        assert all(z[-1] == 0 for z in primary)
        assert max(map(sum, primary)) <= 25
        report["old_module_dimension_through26"] = len(old.basis)
        for a in possible:
            p = {z for z in primary if sum(z) == a}
            hit = reduce_hit(old, a, p)
            report["old_hits"].append(hit)
            if not hit["p_is_hit"]:
                recipient = next(v for v in report["recipients"]
                                 if v["old_coefficient_degree"] == a)
                report["formal_witnesses"].append({
                    "a": a,
                    "lambda_nonzero_monomials": hit["lambda_nonzero_monomials"],
                    "recipient_cocycle": recipient["detecting_cocycle"],
                })
            save(report)
            print(json.dumps({"stage": "old_hit", "a": a,
                              "p_is_hit": hit["p_is_hit"]}), flush=True)
    else:
        report["old_hits_reason"] = "Every recipient functional is zero; no old hit calculation is necessary."
    dependencies = [
        Path(__file__).resolve(),
        Path(__file__).resolve().with_name("first_extension_adem_constraints.py"),
        Path(__file__).resolve().with_name("surface_first_extension_adem_constraints.py"),
    ]
    report["dependencies"] = [
        {"path": str(p.relative_to(ROOT)), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
        for p in dependencies
    ]
    report["status"] = "complete"
    report["family_has_formal_detector"] = bool(report["formal_witnesses"])
    report["elapsed_seconds"] = time.monotonic() - start
    report["max_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    save(report)
    print(json.dumps({"path": str(OUT), "sha256": hashlib.sha256(OUT.read_bytes()).hexdigest(),
                      "elapsed_seconds": report["elapsed_seconds"],
                      "family_has_formal_detector": report["family_has_formal_detector"],
                      "recipient_nonzero_degrees": possible,
                      "witness_count": len(report["formal_witnesses"])}), flush=True)


if __name__ == "__main__":
    main()
