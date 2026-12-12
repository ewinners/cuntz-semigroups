#!/usr/bin/env python3
"""Check the actual CP6 tmf normal class and its eta coordinate.

This is only the A(2) primitive and first-product comparison needed to turn
the geometric tmf orientation into the precise global b=0 constraint.
The orientation itself and Adams permanence are separate mathematical inputs.
"""
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
import time

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
DRIVER=Path(__file__).with_name("repeated_line_boundary_primary_functionals.py")
spec = importlib.util.spec_from_file_location("m4_cp6_eta_defs", DRIVER)
driver = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = driver
spec.loader.exec_module(driver)
core, defs = driver.core, driver.defs
start = time.monotonic()
TMAX = 14
core.configure_algebra("a2", TMAX)
raw = driver.BoundaryThom(4)
B2 = defs.AdaptedModule(raw, TMAX)
R2 = core.resolution(B2, 1, TMAX, "CP6 actual tmf eta coordinate")

# The CP6 map is x=0, y=t=h, and its mod-two Thom orientation is a unit.
values = [int(raw.basis[j][0] == 0 and sum(raw.basis[j]) == 6) for j in B2.keep]
def evaluate(v):
    return sum(values[j] for j in core.bits(v)) % 2

for j in range(B2.dim):
    for a in range(1, core.NA):
        assert evaluate(B2.act(1 << j, a)) == 0
primitive_values = [evaluate(v) if d == 12 else 0 for d, v in R2[0].gens]
first2 = [j for j, (d, v) in enumerate(R2[1].gens) if d == 14]
sq2 = core.AI[(2, 0, 0, 0)]
eta = []
for j in first2:
    eta.append(sum(primitive_values[R2[0].names[k][0]]
                   for k in core.bits(R2[1].gens[j][1])
                   if R2[0].names[k][1] == sq2) % 2)

# Freeze the A(2) differential in operation coordinates before changing the
# common algebra registry.  Then lift its first comparison into the full-A
# free resolution.  This is the canonical restriction map on Ext.
a2_p0 = list(R2[0].gens)
a2_d1 = [(d, [(R2[0].names[k][0], core.MON[R2[0].names[k][1]])
                 for k in core.bits(v)]) for d, v in R2[1].gens]
a2_p0_record = [{"index": j, "degree": d,
                "support": [raw.basis[B2.keep[k]] for k in core.bits(v)],
                "cp6_value": primitive_values[j]}
               for j, (d, v) in enumerate(a2_p0) if d == 12]
a2_d1_record = [{"index": j, "degree": a2_d1[j][0],
                 "differential": a2_d1[j][1]} for j in first2]
core.configure_algebra("full", TMAX)
B = defs.AdaptedModule(raw, TMAX)
assert B.keep == B2.keep
R = core.resolution(B, 1, TMAX, "full-A comparison for CP6 eta only")
frozen_path = Path(__file__).with_name("M4_CP8_PAIR_PRIMARY_FIRST_FUNCTIONAL.json")
frozen_hash = "aa990d852e08116a9da7e078359317feef91636070b18b11c18064b9b629f177"
assert hashlib.sha256(frozen_path.read_bytes()).hexdigest() == frozen_hash
frozen = json.loads(frozen_path.read_text())
for g in frozen["P0"]:
    d, v = R[0].gens[g["index"]]
    assert d == g["degree"]
    assert [list(raw.basis[B.keep[k]]) for k in core.bits(v)] == g["support"]
for g in frozen["first_generators"]:
    assert [[R[0].names[k][0], list(core.MON[R[0].names[k][1]])]
            for k in core.bits(R[1].gens[g["index"]][1])] == g["differential"]
f0 = [R[0].lift(d, v) for d, v in a2_p0]
f1 = []
for d, rel in a2_d1:
    target = 0
    for old, mon in rel:
        target ^= R[0].act(f0[old], core.AI[tuple(mon)])
    f1.append(R[1].lift(d, target))
first = [51, 52, 53]
restriction = []
for old in first:
    restriction.append([int(bool(f1[j] & (1 << R[1].index[(old, 0)])))
                        for j in first2])
assert len(first2) == 2
assert eta == restriction[1] and any(eta)
assert restriction[2] == [0, 0]
report = {
    "scope": __doc__,
    "map": "CP6 -> CP5_x x CP8_y x CP8_t with x=0, y=t=h",
    "geometric_orientation": "TM+f*ζ4 = 4H^2+2; normalized twist is 16(H-1) plus the String class 4H^2-16H+12",
    "A2_primitive_checked_on_all_positive_operations": True,
    "CP6_degree12_values": a2_p0_record,
    "A2_first_generator_order": first2,
    "A2_first_differentials": a2_d1_record,
    "eta_product_row": eta,
    "full_first_generator_order": first,
    "restriction_full_to_A2_rows": restriction,
    "eta_product_is_exactly_restriction_of_r2": True,
    "frozen_full_P0_and_first_generators_matched": True,
    "mathematical_conclusion_if_orientation_is_supplied": "The actual eta-product detects u(r2), forcing its outgoing d2 to vanish. The already checked nonzero u(T) then gives b=0.",
    "dependencies": [{"path": str(p.relative_to(ROOT)), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
                     for p in (DRIVER, defs.CORE, defs.ADAPTOR, frozen_path, Path(__file__))],
    "elapsed_seconds": time.monotonic() - start,
}
out=ROOT/"build/auxiliary/M4_CP6_TMF_ETA_ORIENTATION_COORDINATES.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({"out": str(out), "sha256": hashlib.sha256(out.read_bytes()).hexdigest(),
                  "eta": eta, "restriction": restriction,
                  "elapsed_seconds": report["elapsed_seconds"]}, indent=2))
