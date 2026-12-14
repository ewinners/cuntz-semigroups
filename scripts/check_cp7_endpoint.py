#!/usr/bin/env python3
"""Reproduce the finite CP7 endpoint inputs from the published Thom twist.

Run in an isolated directory; never overwrite the archived certificates.
The checks compare every mathematical field of the retained reports, not
only dimensions. Geometry, Adams differentials, and permanence remain
arguments in the manuscripts, not assertions of this program.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "verification/additional-inputs"
MODEL = "exploratory_cp7_transfer_model_first_invariants.py"
RELATIONS = "CP7_FIRST_RELATION_GENERATORS_EXTRACTED.json"
TWISTOR = "cp7_twistor_descent_first_invariant.json"
FRONTIER = "CP7_HIGHER_FILTRATION_EXT_FRONTIER.json"
TORSION = "CP7_GLOBAL_STEM_TWELVE_H0_TORSION.json"
NU = "LOCAL_NU_REPAIR_FIRST_RELATION_MAP.json"
TARGET = "LOCAL_REPAIR_D2_TARGET_NATURALITY.json"
REP = "LOCAL_REPRESENTATIVE_FIRST_RELATIONS_AND_POINT_MAP.json"
DIAG = "LOCAL_DIAGONAL_FIRST_RELATION_MAP.json"
U5 = "LOCAL_U5_PAIR_FIRST_RELATION_RESTRICTIONS.json"
SECOND = "cp7_secondary_feasibility_ext2.json"
PRODUCERS = [
    MODEL, "cp7_higher_filtration_frontier.py",
    "cp7_global_h0_torsion_target.py", "cp7_twistor_descent_first_invariant.py",
    "local_nu_repair_first_relation_map.py", "local_repair_d2_target_naturality.py",
    "local_representative_first_relations.py", "local_diagonal_first_relation_map.py",
    "local_u5_first_relation_restrictions.py", "cp7_fixed_representative_first_two_rows.py",
    "exploratory_cp7_transfer_model_hopf_products.py",
]
CORE = ["c7_a2_minimal_resolution.py", "c5_cobar_probe.py",
        "m3_absolute_adams_e2.py", "m3_absolute_steenrod_modules.py"]
CERTIFICATES = [RELATIONS, TWISTOR, FRONTIER, TORSION, NU, TARGET, REP, DIAG, U5, SECOND]
# Only the following exact provenance fields vary across machines or
# reconstructed input versions. All other keys and values must coincide.
PROVENANCE = {"dependencies", "driver_sha256", "source_driver_sha256",
              "self_sha256", "elapsed_seconds", "source_sha256", "core_sha256",
              "source", "source_hashes"}

def read(path):
    return json.loads(path.read_text())

def require(condition, message):
    if not condition:
        raise AssertionError(message)

def payload(report):
    return {k: v for k, v in report.items() if k not in PROVENANCE}

def compare(path, name):
    actual = payload(read(path))
    expected = payload(read(INPUT / name))
    require(actual == expected, f"mathematical payload mismatch: {name}")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "build/verification/cp7-endpoint.json")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Do not disable assertions in the underlying resolution drivers.")
    with tempfile.TemporaryDirectory(prefix="cp7-endpoint-") as directory:
        temp = Path(directory).resolve()
        data = temp / "verification/additional-inputs"
        data.mkdir(parents=True)
        aux = temp / "build/auxiliary"
        aux.mkdir(parents=True)
        legacy = temp / "research/implantation"
        legacy.mkdir(parents=True)
        # The relation producer and the torsion driver require the frontier
        # certificate. All other outputs must be generated, never copied.
        for name in PRODUCERS + CORE + [FRONTIER]:
            shutil.copy2(INPUT / name, data / name)
        def run(name):
            completed = subprocess.run([sys.executable, str(data / name)],
                                       cwd=temp, capture_output=True, text=True)
            if completed.returncode:
                raise RuntimeError(f"{name} failed:\n{completed.stdout}\n{completed.stderr}")
        run(MODEL)
        compare(data / RELATIONS, RELATIONS)
        run("cp7_higher_filtration_frontier.py")
        compare(aux / FRONTIER, FRONTIER)
        frontier = read(aux / FRONTIER)
        second = read(INPUT / SECOND)
        require(frontier["h0_near_stem13"]["1,14"] == second["h0_from_1_14"],
                "first-to-second filtration h0 comparison")
        require(second["h0_from_1_14"]["rows"] ==
                [[int(i == j) for j in range(4)] for i in range(4)],
                "h0 is not the identity")
        # Test torsion extraction on the fresh frontier, not the archived file.
        shutil.copy2(aux / FRONTIER, data / FRONTIER)
        run("cp7_global_h0_torsion_target.py")
        compare(aux / TORSION, TORSION)
        require(read(aux / TORSION)["torsion"]["basis_bitmask"] == 64,
                "global torsion coordinate")
        run("cp7_twistor_descent_first_invariant.py")
        compare(aux / TWISTOR, TWISTOR)
        primary = read(aux / TWISTOR)["results"]
        for name, row in [("primary_x", [0,0,0,1]), ("primary_y", [0,1,0,0]),
                          ("twistor_descent", [0,1,0,0])]:
            require(primary[name]["functional"] == row, f"{name} functional")
        for producer, certificate, location in [
            ("local_nu_repair_first_relation_map.py", NU, aux),
            ("local_repair_d2_target_naturality.py", TARGET, aux),
            ("local_representative_first_relations.py", REP, aux),
            ("local_diagonal_first_relation_map.py", DIAG, legacy),
            ("local_u5_first_relation_restrictions.py", U5, legacy),
        ]:
            run(producer)
            compare(location / certificate, certificate)
        nu = read(aux / NU)
        require(nu["global_relation_pullback_bitmasks"] ==
                {"50":1, "51":0, "52":2, "53":4}, "repair first comparison")
        require(nu["point_clutch_detector_bitmask"] == 2, "point detector")
        require(read(aux / TARGET)["repair_filtration3_h0_torsion_basis_and_images"] ==
                [{"source_mask":2, "global_mask":64, "local_mask":2}], "torsion naturality")
        run("cp7_fixed_representative_first_two_rows.py")
        fixed = read(data / "cp7_fixed_representative_first_two_rows.json")["rows"]
        require(fixed["1,14"]["row_bitmasks"] == [8,0], "fixed-path first row")
        require(fixed["2,15"]["row_bitmasks"] == [12,8,0], "fixed-path second row")
        run("exploratory_cp7_transfer_model_hopf_products.py")
        hopf = read(data / "exploratory_cp7_transfer_model_hopf_products.json")["results"]
        for name in ("sigma", "nu", "eta"):
            rows = hopf[name]["rows"]
            archived = second["products"][name]
            require(len(rows) == len(archived), f"{name} functional count")
            for new, old in zip(rows, archived):
                require(new["primitive_generator"] == old["primitive_generator"] and
                        new["functional_support"] == old["functional_support"] and
                        [sum(v << i for i,v in enumerate(new["image"]))] ==
                        old["Ext1_14"]["row_bitmasks"], f"{name} first product row")
        require([sum(v << i for i,v in enumerate(row["image"]))
                 for row in hopf["sigma"]["rows"]] == [0,0,2,8], "sigma calibration coordinates")
    result = {"success": True, "scope": "Finite algebra only; geometric proof separate.",
              "primary_coordinates": {"x": 8, "y": 2}, "repair_torsion": [2,64,2],
              "sigma_coordinates": [0,0,2,8], "h0_first_to_second": "identity",
              "inputs": {name: hashlib.sha256((INPUT / name).read_bytes()).hexdigest()
                         for name in PRODUCERS + CORE + CERTIFICATES}}
    out = args.output.resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n")
    print("CP7 endpoint: all finite comparisons reproduced (including full archived mathematical payloads).")

if __name__ == "__main__":
    main()
