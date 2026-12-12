"""Only the two primary Sq12 functionals for M=3 on CP5 x CP7.

This resolves through s=1,t=14 and evaluates the two Wu/coevaluation
relations. It does not calculate the secondary H24 obstruction, Adams
differentials, actual stable classes, or arbitrary bundle representatives.
"""
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
from math import comb

HERE = Path(__file__).resolve().parent
DRIVER = HERE / "m3_absolute_adams_e2.py"
spec = importlib.util.spec_from_file_location("cp7_primary_driver", DRIVER)
driver = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = driver
spec.loader.exec_module(driver)
core = driver.core
core.configure_algebra("full", 14)
thom = driver.thom.ThomModule("H*(A7;F2)", 5, 7, 0,
                             tuple((i,j) for i in (0,4) for j in range(4)))
module = driver.AdaptedModule(thom, 14)
P0, P1 = core.resolution(module, 1, 14, "CP7-primary")
ext_generators = [j for j,(degree,_) in enumerate(P1.gens) if degree == 14]

# Independent naturality check: restriction of stable differences is the
# Thom-dual Gysin map A7 -> Sigma2 A6, whose cohomology map is times y.
shifted_thom6 = driver.thom.ThomModule("H*(Sigma2 A6;F2)",5,6,2,
                                     driver.thom.Y.twist_terms)
shifted6 = driver.AdaptedModule(shifted_thom6,14)
gysin = [1 << module.index[thom.index[(i,j+1)]]
         for old in shifted6.keep for i,j in [shifted_thom6.basis[old]]]
driver.verify_map(shifted6,module,gysin)
shifted6_resolution = core.resolution(shifted6,1,14,"Sigma2-CP6")
restriction_lifts = core.comparison(shifted6_resolution,[P0,P1],gysin)
restriction = driver.map_profile(shifted6_resolution,[P0,P1],restriction_lifts,1,14)["1,14"]
assert restriction["domain_dimension"] == restriction["codomain_dimension"] == 2
Q0,Q1 = shifted6_resolution
relation6 = 0
for operation, terms in [(12,[(0,0)]),(10,[(0,1)]),(8,[(2,0)]),
                         (6,[(0,3),(2,1)]),(2,[(2,3)])]:
    value = sum(1 << shifted6.index[shifted_thom6.index[ij]] for ij in terms)
    relation6 ^= Q0.act(Q0.lift(14-operation,value),core.AI[(operation,0,0,0)])
assert Q0.apply(relation6) == 0
witness6 = Q1.lift(14,relation6)
generators6 = [j for j,(degree,_) in enumerate(Q1.gens) if degree == 14]
functional6 = [int(bool(witness6 & (1 << Q1.index[(j,0)]))) for j in generators6]
assert functional6 == [1,0]
assert all((row & 1) == 0 for row in restriction["row_bitmasks"])


def monomial(i,j):
    return 1 << module.index[thom.index[(i,j)]]


def parity(n,k):
    return (comb(n,k) & 1) if 0 <= k <= n else 0


def evaluate_parts(parts):
    relation = 0
    for operation, terms in parts:
        value = sum(monomial(i,j) for i,j in terms)
        lifted = P0.lift(14-operation, value)
        relation ^= P0.act(lifted, core.AI[(operation,0,0,0)])
    assert P0.apply(relation) == 0
    witness = P1.lift(14,relation)
    functional = [int(bool(witness & (1 << P1.index[(j,0)])))
                  for j in ext_generators]
    return functional, relation, witness


def extension_cocycle(operation,value,ext_generator):
    lifted = P0.lift(14-operation,value)
    acted = P0.act(lifted,core.AI[(operation,0,0,0)])
    image = module.act(value,core.AI[(operation,0,0,0)])
    discrepancy = acted ^ P0.lift(14,image)
    assert P0.apply(discrepancy) == 0
    witness = P1.lift(14,discrepancy)
    return int(bool(witness & (1 << P1.index[(ext_generator,0)])))


parts_by_coordinate = {
    "x": [(12,[(1,0)]),(10,[(2,0)]),(8,[(3,0)])],
    "y": [(12,[(0,1)]),(10,[(0,2)]),(8,[(2,1)]),
          (6,[(0,4),(2,2)]),(2,[(2,4)])],
}
results = {}
for coordinate,(ax,ay) in {"x":(1,0),"y":(0,1)}.items():
    parts = parts_by_coordinate[coordinate]
    functional, relation, witness = evaluate_parts(parts)
    raw_pairing_terms = []
    for i in range(6):
        for j in range(8):
            k = 22-2*(i+j)
            if not 0 <= k <= 12:
                continue
            coefficient = parity(i,5-ax-i)*parity(j,7-ay-j)
            if coefficient:
                raw_pairing_terms.append((12-k,(5-i,7-j)))
    collected = sorted((op,tuple(sorted(terms))) for op,terms in parts)
    raw_collected = {}
    for operation,ij in raw_pairing_terms:
        raw_collected.setdefault(operation,[]).append(ij)
    assert collected == sorted((op,tuple(sorted(terms))) for op,terms in raw_collected.items())
    trace = []
    for ext_generator in ext_generators:
        value = 0
        for operation,ij in raw_pairing_terms:
            value ^= extension_cocycle(operation,monomial(*ij),ext_generator)
        trace.append(value)
    assert trace == functional
    results[coordinate] = {
        "paired_primary_coordinate": "x^4 y^7" if coordinate == "x" else "x^5 y^6",
        "relation_parts": parts,
        "relation_P0_terms": [[g,list(core.MON[a])]
                              for index in core.bits(relation)
                              for g,a in [P0.names[index]]],
        "relation_P1_terms": [[g,list(core.MON[a])]
                              for index in core.bits(witness)
                              for g,a in [P1.names[index]]],
        "functional": functional,
        "independent_coevaluation_functional": trace,
        "raw_pairing_terms": raw_pairing_terms,
    }
report = {
    "scope": "Two exact primary Ext1 functionals only; H24 secondary and all permanence are uncomputed",
    "base": "CP5 x CP7",
    "spectrum": "A7=Sigma12 Y^(eta_R-TY)",
    "twist_terms": list(thom.twist_terms),
    "module_dimension_through_14": module.dim,
    "Ext_bidegree": [1,14],
    "Ext_dimension": len(ext_generators),
    "Ext_generator_indices": ext_generators,
    "restriction_to_CP6_in_Ext1": restriction,
    "CP6_detector_in_shifted_basis": functional6,
    "CP6_detector_after_restriction": [row & 1 for row in restriction["row_bitmasks"]],
    "P0_generator_profile": {str(d):sum(degree==d for degree,_ in P0.gens)
                             for d in sorted({degree for degree,_ in P0.gens})},
    "P1_generator_profile": {str(d):sum(degree==d for degree,_ in P1.gens)
                             for d in sorted({degree for degree,_ in P1.gens})},
    "results": results,
    "dependencies_sha256": {str(path.relative_to(driver.ROOT)):hashlib.sha256(path.read_bytes()).hexdigest()
                            for path in (DRIVER,driver.THOM_PATH,driver.CORE_PATH,
                                         core.PRIOR / "c5_cobar_probe.py")},
    "self_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
output=Path(__file__).with_suffix(".json")
output.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps({"output":str(output),"Ext_dimension":len(ext_generators),
                  "functionals":{key:value["functional"] for key,value in results.items()}},indent=2))
