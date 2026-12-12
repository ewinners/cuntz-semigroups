"""Exact mod-two Thom-module data for the M=3 absolute choice quotient.

This verifies the stated total-Steenrod formulas, Adem identities, and the
hyperplane Gysin/cofiber maps. It does not compute Adams differentials,
hidden extensions, the stable choice groups, or the obstruction functional.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import comb
from pathlib import Path
import json


def choose_mod2(n: int, k: int) -> int:
    return 0 if k < 0 or k > n or n < 0 else comb(n, k) & 1


def xor_vectors(values):
    out = 0
    for value in values:
        out ^= value
    return out


def bits(v: int):
    while v:
        j = (v & -v).bit_length() - 1
        yield j
        v &= v - 1


@dataclass
class ThomModule:
    name: str
    xmax: int
    ymax: int
    shift: int
    twist_terms: tuple[tuple[int, int], ...]

    def __post_init__(self):
        self.basis = sorted(
            ((i, j) for i in range(self.xmax + 1)
             for j in range(self.ymax + 1)),
            key=lambda ij: (sum(ij), ij),
        )
        self.index = {ij: k for k, ij in enumerate(self.basis)}
        self.degrees = [self.shift + 2 * (i + j) for i, j in self.basis]
        self.squares = {
            k: [self.square_basis(k, ij) for ij in self.basis]
            for k in range(23)
        }

    def square_basis(self, degree: int, ij: tuple[int, int]) -> int:
        if degree & 1:
            return 0
        i, j = ij
        k = degree // 2
        out = 0
        for r, s in self.twist_terms:
            for a in range(k - r - s + 1):
                b = k - r - s - a
                if choose_mod2(i, a) and choose_mod2(j, b):
                    target = (i + a + r, j + b + s)
                    if target in self.index:
                        out ^= 1 << self.index[target]
        return out

    def apply(self, degree: int, v: int) -> int:
        if degree > 22:
            return 0
        return xor_vectors(self.squares[degree][j] for j in bits(v))

    def serialize(self):
        return {
            "name": self.name,
            "dimension": len(self.basis),
            "basis": [
                {"x_power": i, "y_power": j, "degree": d}
                for (i, j), d in zip(self.basis, self.degrees)
            ],
            "total_Thom_square_terms": [list(ij) for ij in self.twist_terms],
            "Steenrod_generator_columns": {
                str(k): [list(bits(v)) for v in self.squares[k]]
                for k in (1, 2, 4, 8, 16)
            },
        }


Y = ThomModule("H*(A_Y;F2)", 5, 6, 0,
               ((0, 0), (4, 0), (0, 4), (4, 4)))
B = ThomModule("H*(Sigma^2 A_B;F2)", 4, 6, 2,
               ((0, 0), (1, 0), (4, 0), (0, 4), (1, 4), (4, 4)))
P = ThomModule("H*(A_P;F2)", 0, 6, 0,
               ((0, 0), (0, 4)))


def map_vector(v, columns):
    return xor_vectors(columns[j] for j in bits(v))


gysin = [1 << Y.index[(i + 1, j)] for i, j in B.basis]
quotient = [1 << P.index[(0, j)] if i == 0 else 0 for i, j in Y.basis]

adem_checks = 0
for module in (Y, B, P):
    for j, d in enumerate(module.degrees):
        assert module.apply(0, 1 << j) == 1 << j
        for k in range(23):
            assert all(module.degrees[t] == d + k
                       for t in bits(module.apply(k, 1 << j)))
        for a in range(1, 23):
            for b in range(1, 23 - a):
                if a >= 2 * b:
                    continue
                left = module.apply(a, module.apply(b, 1 << j))
                right = xor_vectors(
                    module.apply(a + b - t, module.apply(t, 1 << j))
                    for t in range(a // 2 + 1)
                    if choose_mod2(b - t - 1, a - 2 * t)
                )
                assert left == right, (module.name, j, a, b)
                adem_checks += 1

map_checks = 0
for j in range(len(B.basis)):
    assert map_vector(gysin[j], quotient) == 0
    assert B.degrees[j] == Y.degrees[next(bits(gysin[j]))]
    for k in range(23):
        assert Y.apply(k, gysin[j]) == map_vector(B.apply(k, 1 << j), gysin)
        map_checks += 1
for j in range(len(Y.basis)):
    for k in range(23):
        assert P.apply(k, quotient[j]) == map_vector(Y.apply(k, 1 << j), quotient)
        map_checks += 1
assert len(set(gysin)) == len(B.basis) == 35
assert sum(v != 0 for v in quotient) == len(P.basis) == 7
assert len(Y.basis) == len(B.basis) + len(P.basis) == 42
assert {next(bits(v)) for v in gysin} == {j for j, v in enumerate(quotient) if v == 0}

report = {
    "status": "Exact finite Steenrod-module and map certificate only",
    "not_computed": "Adams differentials, hidden extensions, Q_eta, lambda_eta",
    "cofiber_sequence": "A_P -> A_Y -> Sigma^2 A_B -> Sigma A_P",
    "choice_group_degrees": {"A_P": 11, "A_Y": 11, "A_B": 9},
    "modules": [m.serialize() for m in (P, Y, B)],
    "gysin_columns_B_to_Y": [list(bits(v)) for v in gysin],
    "restriction_columns_Y_to_P": [list(bits(v)) for v in quotient],
    "verified_Adem_basis_identities": adem_checks,
    "verified_map_square_basis_identities": map_checks,
    "verified_short_exact_dimensions": [35, 42, 7],
}
output = Path(__file__).with_suffix(".json")
output.write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({
    "output": str(output),
    "bytes": output.stat().st_size,
    "Adem_checks": adem_checks,
    "map_checks": map_checks,
    "dimensions": [35, 42, 7],
    "scope": report["status"],
}, indent=2))
