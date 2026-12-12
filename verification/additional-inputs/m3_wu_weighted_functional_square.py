"""The exact Ext^1 detector for the M=3 functional Sq^12.

This does not compute permanence or claim that the actual obstruction is nonzero.
The topological identification of this functional with lambda is in the companion
candidate manuscript and must be audited separately.
"""
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
from math import comb

HERE = Path(__file__).resolve().parent
DRIVER = HERE / "m3_absolute_adams_e2.py"
spec = importlib.util.spec_from_file_location("m3_detector_adams", DRIVER)
driver = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = driver
spec.loader.exec_module(driver)
core = driver.core
core.configure_algebra("full", 12)
module = driver.AdaptedModule(driver.thom.Y, 12)
P0, P1 = core.resolution(module, 1, 12, "Y-Wu-detector")


def monomial(i, j):
    return 1 << module.index[driver.thom.Y.index[(i, j)]]


def chi(n, k):
    return 0 if not 0 <= k <= n else comb(n, k) & 1


wu = {0: [(0, 0)], 2: [(0, 1)], 4: [(2, 0)],
      6: [(0, 3), (2, 1)], 10: [(2, 3)]}

# Independently recover the Wu coefficients from the defining Poincare pairing
# <Sq^k b,[Y]> = <v_k b,[Y]>, without using a tangent Thom formula.
wu_from_pairing = {}
for i in range(6):
    for j in range(7):
        k = 2 * (11 - i - j)
        if 0 <= k <= 12:
            value = chi(i, 5 - i) * chi(j, 6 - j)
            if value:
                wu_from_pairing.setdefault(k, []).append((5 - i, 6 - j))
assert {k: sorted(v) for k, v in wu.items()} == {
    k: sorted(v) for k, v in wu_from_pairing.items()
}

relation = 0
parts = []
for k, terms in sorted(wu.items()):
    value = core.xor_values(sum(monomial(i, j) for i, j in terms),
                            [1 << j for j in range(module.dim)])
    lifted = P0.lift(k, value)
    term = P0.act(lifted, core.AI[(12 - k, 0, 0, 0)])
    relation ^= term
    parts.append({"k": k, "Wu_monomials": terms,
                  "P0_relation_terms": [[g, list(core.MON[a])]
                                        for index in core.bits(term)
                                        for g, a in [P0.names[index]]]})
assert P0.apply(relation) == 0
lifted_relation = P1.lift(12, relation)
ext_generators = [j for j, (degree, _) in enumerate(P1.gens) if degree == 12]
functional = [int(bool(lifted_relation & (1 << P1.index[(j, 0)])))
              for j in ext_generators]


def extension_cocycle(operation, value, input_degree, ext_generator):
    assert input_degree + operation == 12
    lifted = P0.lift(input_degree, value)
    acted = P0.act(lifted, core.AI[(operation, 0, 0, 0)])
    image = module.act(value, core.AI[(operation, 0, 0, 0)])
    discrepancy = acted ^ P0.lift(12, image)
    assert P0.apply(discrepancy) == 0
    witness = P1.lift(12, discrepancy)
    return int(bool(witness & (1 << P1.index[(ext_generator, 0)])))


# Check the rigid-duality/co-evaluation expression directly against all
# projective monomials. This is the formula prior to collecting Wu classes.
trace_functional = []
for ext_generator in ext_generators:
    answer = 0
    for i in range(6):
        for j in range(7):
            k = 22 - 2 * (i + j)
            if not 0 <= k <= 12:
                continue
            top_coefficient = chi(i, 5 - i) * chi(j, 6 - j)
            if top_coefficient:
                answer ^= extension_cocycle(12 - k, monomial(5 - i, 6 - j),
                                             k, ext_generator)
    trace_functional.append(answer)
assert trace_functional == functional == [1, 0]

output = {
    "scope": "Exact Ext^1 functional only; topological identification is a separate theorem",
    "not_computed": "Permanence of the affine L=1 coset; actual nonzero lambda; other representatives",
    "Wu_class": "(1+x^2)(1+y+y^3)",
    "relation": "Sq12(U)+Sq10(yU)+Sq8(x^2U)+Sq6((y^3+x^2y)U)+Sq2(x^2y^3U)",
    "relation_is_zero_in_Thom_module": True,
    "Ext_bidegree": [1, 12],
    "Ext_dimension": len(ext_generators),
    "P1_generator_indices": ext_generators,
    "functional_in_recorded_Ext_basis": functional,
    "independent_coevaluation_trace": trace_functional,
    "Wu_class_verified_from_Poincare_pairing": True,
    "relation_parts": parts,
    "relation_P0_terms": [[g, list(core.MON[a])]
                          for index in core.bits(relation)
                          for g, a in [P0.names[index]]],
    "dependencies_sha256": {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (DRIVER, driver.THOM_PATH, driver.CORE_PATH,
                     core.PRIOR / "c5_cobar_probe.py")
    },
    "self_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
destination = Path(__file__).with_suffix(".json")
destination.write_text(json.dumps(output, indent=2) + "\n")
print(json.dumps({"output": str(destination), "bytes": destination.stat().st_size,
                  "functional": functional, "scope": output["scope"]}, indent=2))
