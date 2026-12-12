"""Exact finite algebra certificate for the M=3 Adams protection argument.

This checks the sphere-to-ko comparison at (s,t)=(6,16), the bottom-sphere
comparison into A_Y, and the complete previously computed stem-10 h0 module.
Topological permanence and the infinite h0 tail are proved in the companion
manuscript; this script makes no automatic spectral-sequence inference.
"""
from pathlib import Path
import hashlib
import importlib.util
import json
import sys

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("m3_ko_driver", HERE / "m3_absolute_adams_e2.py")
driver = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = driver
spec.loader.exec_module(driver)
core = driver.core


class KoCohomology:
    """H^*ko = A / (A Sq^1 + A Sq^2), as a right A^op module."""
    def __init__(self):
        self.name = "Hko"
        pivots = {}
        for square in (1, 2):
            generator = core.AI[(square, 0, 0, 0)]
            for a in range(core.NA):
                core.add_span(core.MUL[generator][a], pivots)
        self.pivots = pivots
        self.keep = [a for a in range(core.NA) if a not in pivots]
        self.index = {a: j for j, a in enumerate(self.keep)}
        self.degrees = [core.AD[a] for a in self.keep]
        self.dim = len(self.keep)

        def reduce_all(value):
            # Ordinary core.red stops at a nonpivot; full quotient normal
            # form must also reduce lower pivot coordinates.
            for p in sorted(pivots, reverse=True):
                if value & (1 << p):
                    value ^= pivots[p]
            assert all(a in self.index for a in core.bits(value))
            return sum(1 << self.index[a] for a in core.bits(value))

        self.action = [[reduce_all(core.MUL[a][b]) for b in range(core.NA)]
                       for a in self.keep]
        core.verify_algebra_and_module(self)

    def act(self, value, algebra_basis):
        return core.xor_values(value, [row[algebra_basis] for row in self.action])


def rank_rows(rows):
    pivots = {}
    for row in rows:
        core.add_span(row, pivots)
    return len(pivots)


def main():
    core.configure_algebra("full", 16)
    sphere = core.FiniteModule(0, 0)
    ko = KoCohomology()
    y = driver.AdaptedModule(driver.thom.Y, 12)
    ko_augmentation = [int(degree == 0) for degree in ko.degrees]
    y_augmentation = [int(degree == 0) for degree in y.degrees]
    driver.verify_map(ko, sphere, ko_augmentation)
    driver.verify_map(y, sphere, y_augmentation)
    resolutions = {
        "S": core.resolution(sphere, 6, 16, "sphere"),
        "ko": core.resolution(ko, 6, 16, "ko"),
        "Y": core.resolution(y, 6, 16, "Y"),
    }
    ko_comparison = core.comparison(resolutions["ko"], resolutions["S"], ko_augmentation)
    y_comparison = core.comparison(resolutions["Y"], resolutions["S"], y_augmentation)
    ko_map = driver.map_profile(resolutions["ko"], resolutions["S"], ko_comparison, 6, 16)
    y_map = driver.map_profile(resolutions["Y"], resolutions["S"], y_comparison, 6, 16)
    assert ko_map["6,16"] == {
        "domain_dimension": 1, "codomain_dimension": 1,
        "rank": 1, "row_bitmasks": [1]}
    assert y_map["6,16"] == {
        "domain_dimension": 1, "codomain_dimension": 7,
        "rank": 1, "row_bitmasks": [1]}
    sphere_ext = driver.ext_profile(resolutions["S"], 6, 16)
    sphere_incoming = {f"{s},{s + 11}": sphere_ext.get(f"{s},{s + 11}", 0)
                       for s in range(5)}
    assert all(value == 0 for value in sphere_incoming.values())

    original_path = HERE / "m3_absolute_adams_e2.json"
    original = json.loads(original_path.read_text())
    stem10 = {}
    for s in range(1, 12):
        key = f"{s},{s + 10}"
        entry = original["h0"]["Y"][key]
        rows = [sum(v << j for j, v in enumerate(row)) for row in entry["rows"]]
        assert rank_rows(rows) == entry["rank"]
        composite = list(rows)
        for step in range(s + 1, 7):
            nxt = original["h0"]["Y"][f"{step},{step + 10}"]["rows"]
            nxt_rows = [sum(v << j for j, v in enumerate(row)) for row in nxt]
            composite = [core.xor_values(row, nxt_rows) for row in composite]
        stem10[key] = dict(entry, row_bitmasks=rows)
        if s <= 6:
            stem10[key]["rank_to_filtration_7"] = rank_rows(composite)
            expected_nullity = int(s == 6)
            assert entry["source_dimension"] - rank_rows(composite) == expected_nullity
        if s >= 7:
            assert entry["source_dimension"] == entry["target_dimension"] == entry["rank"] == 6
    assert stem10["6,16"]["row_bitmasks"][0] == 0
    assert all(row for row in stem10["6,16"]["row_bitmasks"][1:])
    stem11 = {key: value for key, value in original["Ext"]["Y"].items()
              if int(key.split(",")[1]) - int(key.split(",")[0]) == 11}
    assert max(int(key.split(",")[0]) for key in stem11) == 7
    report = {
        "scope": "Exact E2 maps and finite h0 module; topological argument is separate",
        "ko_module": "A/(A Sq1 + A Sq2), represented as right A-op quotient",
        "ko_module_degrees_through_16": ko.degrees,
        "ko_Ext": driver.ext_profile(resolutions["ko"], 6, 16),
        "sphere_Ext": sphere_ext,
        "sphere_potential_incoming_to_6_16": sphere_incoming,
        "sphere_to_ko_at_6_16": ko_map["6,16"],
        "sphere_to_Y_at_6_16": y_map["6,16"],
        "stem10_h0_module": stem10,
        "stem11_Ext": stem11,
        "only_stem10_h0_torsion": {"bidegree": [6, 16], "basis_bitmask": 1,
                                  "annihilating_h0_power": 1},
        "infinite_tail_proof_required": "Degree-10 cell filtration plus sphere vanishing for s>=7",
        "spin_thom_orientation_required": "w1(xi)=w2(xi)=0 gives A_Y -> ko with unit on bottom",
        "dependencies_sha256": {
            str(path.relative_to(driver.ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (original_path, HERE / "m3_absolute_adams_e2.py", driver.CORE_PATH,
                         driver.THOM_PATH, core.PRIOR / "c5_cobar_probe.py")},
        "self_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    output = HERE / "m3_ko_torsion_protection.json"
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"output": str(output), "ko_unit": ko_map["6,16"],
                      "bottom_sphere": y_map["6,16"], "stem11": stem11}, indent=2))


if __name__ == "__main__":
    main()
