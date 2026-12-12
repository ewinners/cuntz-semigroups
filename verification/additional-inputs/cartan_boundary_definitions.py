#!/usr/bin/env python3
"""Explicit three-variable Cartan definitions for the supplied boundary programs.

This is a replacement implementation, not the unavailable historical helper.
Variables x,y,t have degree two and their inclusive exponent caps are supplied
by each actual Thom-module constructor. The square formula is the Cartan
binomial action multiplied by the constructor's displayed total Thom class.
The single-weight constructor is exactly the repeated-line model; no
unavailable general split-weight implementation is inferred.
"""
from pathlib import Path
from math import comb
import ast
import importlib.util
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
CORE = HERE / "c7_a2_minimal_resolution.py"
ADAPTOR = HERE / "m3_absolute_adams_e2.py"
DRIVER = Path(__file__).resolve()
spec = importlib.util.spec_from_file_location("publication_cartan_resolution_core", CORE)
core = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = core
spec.loader.exec_module(core)
nodes = [n for n in ast.parse(ADAPTOR.read_text()).body
         if isinstance(n, (ast.ClassDef, ast.FunctionDef))
         and n.name in {"AdaptedModule", "verify_map", "map_profile"}]
if {n.name for n in nodes} != {"AdaptedModule", "verify_map", "map_profile"}:
    raise ValueError("Required supplied adapter definitions are absent")
exec(compile(ast.Module(body=nodes, type_ignores=[]), str(ADAPTOR), "exec"), globals())

def multiply(left, right, limits):
    """Polynomial multiplication over F2, with inclusive exponent caps."""
    out = set()
    for a in left:
        for b in right:
            c = tuple(x + y for x, y in zip(a, b))
            if len(c) != len(limits):
                raise ValueError("Exponent arity does not match its caps")
            if all(x <= cap for x, cap in zip(c, limits)):
                if c in out:
                    out.remove(c)
                else:
                    out.add(c)
    return out

class Thom:
    """Cartan action for a constructor supplying basis, index and twist."""
    def apply(self, n, value):
        if n < 0:
            raise ValueError("Negative square")
        if n % 2:
            return 0
        out = 0
        for index in core.bits(value):
            exponents = self.basis[index]
            if len(exponents) != 3:
                raise ValueError("This adapter covers three variables only")
            for w in self.twist:
                remaining = n // 2 - sum(w)
                if remaining < 0:
                    continue
                for a in range(remaining + 1):
                    for b in range(remaining - a + 1):
                        shifts = (a, b, remaining - a - b)
                        if all(d <= e and comb(e, d) % 2
                               for e, d in zip(exponents, shifts)):
                            target = tuple(e + d + t
                                           for e, d, t in zip(exponents, shifts, w))
                            if target in self.index:
                                out ^= 1 << self.index[target]
        return out

class SplitThom(Thom):
    """The single-weight case used by the two declared halving calibrations."""
    def __init__(self, weights):
        if len(weights) != 1 or not isinstance(weights[0], int) or weights[0] < 1:
            raise ValueError("Only the stated positive single-weight case is supplied")
        m = weights[0]
        self.m = m
        self.length = 3
        self.n = 2 * m + 6
        self.limits = (5, 2 * m, m + 4)
        self.name = "Explicit single-weight repeated-line Thom module"
        self.basis = sorted(
            [(i, j, k) for i in range(6) for j in range(2 * m + 1)
             for k in range(m + 5) if i + j + k <= self.n // 2],
            key=lambda z: (sum(z), z))
        self.index = {z: i for i, z in enumerate(self.basis)}
        self.degrees = [2 * sum(z) for z in self.basis]
        base = {(0, 0, 0), (0, 0, 2), (2, 0, 2), (4, 0, 0)}
        numerator = {(0, a, b) for a in range(m + 1) for b in range(m + 1 - a)
                     if comb(m, a) * comb(m - a, b) % 2}
        inverse = {(0, j, 0) for j in range(2 * m + 1) if comb(2 * m + j, j) % 2}
        self.twist = multiply(multiply(base, numerator, self.limits),
                              inverse, self.limits)

def evaluate_relation(raw, module, resolution, wu):
    """Lift the displayed Wu relation and read its degree-n indecomposables."""
    P0, P1 = resolution[:2]
    degree = raw.n
    generators = [j for j, (d, _) in enumerate(P1.gens) if d == degree]
    relation = 0
    terms = []
    for monomial in sorted(wu):
        operation = degree - 2 * sum(monomial)
        if operation <= 0:
            continue
        value = 1 << module.index[raw.index[monomial]]
        lift = P0.lift(degree - operation, value)
        relation ^= P0.act(lift, core.AI[(operation, 0, 0, 0)])
        terms.append({"Sq": operation, "monomial": list(monomial)})
    image = P0.apply(relation)
    if image:
        raise ValueError("The displayed Wu relation has nonzero image")
    witness = P1.lift(degree, relation)
    row = [int(bool(witness & (1 << P1.index[(j, 0)]))) for j in generators]
    return {
        "terms": terms, "relation_image_zero": True, "image_support": [],
        "first_row": row, "first_row_mask": sum(v << i for i, v in enumerate(row)),
        "P0_relation": [[P0.names[k][0], list(core.MON[P0.names[k][1]])]
                        for k in core.bits(relation)]
    }

# Compatibility for the two existing calibration statements: split.defs/core.
defs = sys.modules[__name__]
