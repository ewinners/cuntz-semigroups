#!/usr/bin/env python3
"""Regenerate the declared finite boundary comparisons with explicit Cartan input.

This checks finite Steenrod modules, resolutions and recorded comparison data.
It does not verify geometric realization, Adams permanence or a whole theorem.
The replacement Cartan helper is distinct from the unavailable historical files.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time

BINDINGS = {
  "verification/additional-inputs/EVEN_MODULE_EXT1_HALVING_CALIBRATION.json": "c542577384de2e4fea000a1b2adfa92a58b44eb071c1caa4d3333ae9e4628cef",
  "verification/additional-inputs/M10_CP20_PAIR_PRIMARY_FIRST_FUNCTIONAL.json": "d165cf4881e94a58020b9aabc27a855103b09c1865a099ee514a5c5a679c38f5",
  "verification/additional-inputs/M12_CP24_PAIR_PRIMARY_FIRST_FUNCTIONAL.json": "86389004197d9893ac460b53cd340ad6bcaa21b2153255d417956f58a0edb8be",
  "verification/additional-inputs/M4_CP6_TMF_ETA_ORIENTATION_COORDINATES.json": "e5d00cd2b7f414a55fe3134853d5e95094d321be7f9d359dbdf71d36258e4c95",
  "verification/additional-inputs/M4_CP8_ACTUAL_POINT_SOURCE_COMPARISON.json": "ca9651cff9f37ce4def5e2e55a36f76959af4a08ad4480eda7e9b3ae1e5ef7c5",
  "verification/additional-inputs/M4_CP8_BOUNDED_PRIMARY_PERMANENCE_FRONTIER.json": "c7eb834ece31a526d617f83f3a901602862a17a5ce2ce500645ca577c44f0ba6",
  "verification/additional-inputs/M4_CP8_EPSILON_PRIMITIVE_SOURCE_COMPARISON.json": "fa0fb3847bd9d51445a87d889a6f46f69a9340ff779a00a5e8ead4cbd9c6fb31",
  "verification/additional-inputs/M4_CP8_PAIR_PRIMARY_FIRST_FUNCTIONAL.json": "aa990d852e08116a9da7e078359317feef91636070b18b11c18064b9b629f177",
  "verification/additional-inputs/M4_CP8_TMF_UNIT_RECIPIENT_COMPARISON.json": "6f898f341f4e25d3f06b56ac6765be52668cac6f9f5d7f174bdc689d93189c46",
  "verification/additional-inputs/M4_CP8_TWISTED_KO_RECIPIENT_COMPARISON.json": "ac7cec416ba3d1e68fb8b4f7690bbe27810da5da5fdd729623823830de0e60b0",
  "verification/additional-inputs/M4_SIX_CELL_TMF_INCOMING_GATE.json": "2ccd6c11bfc94c60891aff69a355a3b1aa4e5d693c4173f3a7270437e09689ca",
  "verification/additional-inputs/M6_CP12_PAIR_PRIMARY_FIRST_FUNCTIONAL.json": "a3fe9154003c0f2e479c8101a9e139bee642407acafa5c9b5cf63cd77a2146aa",
  "verification/additional-inputs/M8_CP16_PAIR_PRIMARY_FIRST_FUNCTIONAL.json": "a874f65745808a6e32b7e7fa4d33500065965ec78400e413d127de824da48c48",
  "verification/additional-inputs/NORMALIZED_BAR_CHAIN_4_10_ENLARGED_PRIMARY.json": "d7837efe7d05e2df8bc15f7c074fb9dfe772756c0f67114a935e6aaefc4322b6",
  "verification/additional-inputs/SURFACE_ADEM_EXTENSION_4_10_EXTRA_1.json": "5957649c6fb81c80d7f508d21b356d5249f2645826f6c0b43e408ebf01077aed",
  "verification/additional-inputs/c5_cobar_probe.py": "8348dd1db8f160410919055a0ef1a0fa47fbd6f4a46663b842e987797e4f704d",
  "verification/additional-inputs/c7_a2_minimal_resolution.py": "d7b51695666db5804db4a2a1b7b15e09af198dda7df90e7f3b0f6fb30b89d4fe",
  "verification/additional-inputs/cartan_boundary_definitions.py": "a456b485360b0848c995d696c3595dd7f823813c65003d65e7237ded2c87d46c",
  "verification/additional-inputs/even_module_ext1_halving_calibration.py": "5aa89c138b7d7779f5f1a14093d95e79756a2c2ffbfa0a5849136a36e585ed96",
  "verification/additional-inputs/first_extension_adem_constraints.py": "e75253e5f4dc3858cd01b034ada6b80113713d059cfc447f274fcb395f98567d",
  "verification/additional-inputs/m3_absolute_adams_e2.py": "156498d6f1e6ec24041d13abe044a5f39f9dffed13a630f976d5be9cce814417",
  "verification/additional-inputs/m3_ko_torsion_protection.py": "c7410e4b2b1c4e75c295e27dc9c5e0e47534d1225090be349604942e45476a9c",
  "verification/additional-inputs/m4_cp6_tmf_eta_orientation_coordinates.py": "7ebfad52907511608098a7154f4124160c02b497812aff59f4e4e8cf80fed83c",
  "verification/additional-inputs/m4_cp8_epsilon_primitive_source.py": "b9f53f9d67e4c324c1014d479adbdc953c9732e5b6934b0f99d4c8a7d90312bb",
  "verification/additional-inputs/m4_cp8_point_source_comparison.py": "a938dd3e98fcdbc31ba8a7846b4148aa97d8f143a16f5b1dc856d3525518bc9a",
  "verification/additional-inputs/m4_cp8_tmf_unit_recipient.py": "1c88e180fa9c74c27860e105131839b47cb78930908ae213a6a27b48d2ab6181",
  "verification/additional-inputs/m4_cp8_twisted_ko_recipient.py": "3ea5e4f3a8923f32d514335ea9767b07ca41c94aa8cbcc2ff45fb2b484af8511",
  "verification/additional-inputs/m4_six_cell_tmf_incoming_gate.py": "5d4d9008b227a4469e541d4722344e090715d703b41d41eef56962f99ebd3f54",
  "verification/additional-inputs/normalized_bar_chain_from_surface_certificate.py": "37d0ff4ab55ae9bff96afaa567bf52cdbc88785c24e635a50b60809da888103d",
  "verification/additional-inputs/repeated_line_boundary_primary_functionals.py": "54e33ea7074f690118acbe9b7e06c4833da08d77a1751b387d8576d2563e564c",
  "verification/additional-inputs/surface_first_extension_adem_constraints.py": "8e220a02b0f0632255df8a2362575b8d3b1ea0eb0083e07673b1f19c94737157"
}
JOBS = [
  {
    "driver": "repeated_line_boundary_primary_functionals.py",
    "args": [
      "--m",
      "4"
    ],
    "output": "M4_CP8_PAIR_PRIMARY_FIRST_FUNCTIONAL.json"
  },
  {
    "driver": "repeated_line_boundary_primary_functionals.py",
    "args": [
      "--m",
      "6"
    ],
    "output": "M6_CP12_PAIR_PRIMARY_FIRST_FUNCTIONAL.json"
  },
  {
    "driver": "repeated_line_boundary_primary_functionals.py",
    "args": [
      "--m",
      "8"
    ],
    "output": "M8_CP16_PAIR_PRIMARY_FIRST_FUNCTIONAL.json"
  },
  {
    "driver": "repeated_line_boundary_primary_functionals.py",
    "args": [
      "--m",
      "10"
    ],
    "output": "M10_CP20_PAIR_PRIMARY_FIRST_FUNCTIONAL.json"
  },
  {
    "driver": "repeated_line_boundary_primary_functionals.py",
    "args": [
      "--m",
      "12"
    ],
    "output": "M12_CP24_PAIR_PRIMARY_FIRST_FUNCTIONAL.json"
  },
  {
    "driver": "even_module_ext1_halving_calibration.py",
    "args": [],
    "output": "EVEN_MODULE_EXT1_HALVING_CALIBRATION.json"
  },
  {
    "driver": "m4_cp8_epsilon_primitive_source.py",
    "args": [],
    "output": "M4_CP8_EPSILON_PRIMITIVE_SOURCE_COMPARISON.json"
  },
  {
    "driver": "m4_cp8_point_source_comparison.py",
    "args": [],
    "output": "M4_CP8_ACTUAL_POINT_SOURCE_COMPARISON.json"
  },
  {
    "driver": "m4_cp8_tmf_unit_recipient.py",
    "args": [],
    "output": "M4_CP8_TMF_UNIT_RECIPIENT_COMPARISON.json"
  },
  {
    "driver": "m4_cp6_tmf_eta_orientation_coordinates.py",
    "args": [],
    "output": "M4_CP6_TMF_ETA_ORIENTATION_COORDINATES.json"
  },
  {
    "driver": "m4_six_cell_tmf_incoming_gate.py",
    "args": [],
    "output": "M4_SIX_CELL_TMF_INCOMING_GATE.json"
  },
  {
    "driver": "m4_cp8_twisted_ko_recipient.py",
    "args": [],
    "output": "M4_CP8_TWISTED_KO_RECIPIENT_COMPARISON.json"
  },
  {
    "driver": "normalized_bar_chain_from_surface_certificate.py",
    "args": [],
    "output": "NORMALIZED_BAR_CHAIN_4_10_ENLARGED_PRIMARY.json"
  }
]

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def mathematical_payload(value, top=False):
    # These are precisely the producer identity/path and run-time fields.
    # All other strings, list order, numbers, booleans and container structure
    # must agree, including complete relation and comparison arrays.
    if isinstance(value, dict):
        excluded = {"elapsed_seconds"}
        if top:
            excluded |= {"dependencies", "driver_sha256", "self_sha256",
                         "source_driver_sha256", "script_sha256", "source_report"}
        return {k: mathematical_payload(v) for k, v in value.items() if k not in excluded}
    if isinstance(value, list):
        return [mathematical_payload(v) for v in value]
    return value

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args(argv)
    root = args.root.resolve()
    started = time.monotonic()
    records = []
    report = {"success": False, "scope": __doc__.strip(), "jobs": records}
    destination = root / "build/cartan-boundary-replay.json"
    try:
        for relative, expected in BINDINGS.items():
            if sha256(root / relative) != expected:
                raise ValueError("Input digest mismatch: " + relative)
        report["bound_inputs"] = dict(BINDINGS)
        logs = root / "build/cartan-boundary-logs"
        logs.mkdir(parents=True, exist_ok=True)
        environment = dict(os.environ)
        environment["PYTHONDONTWRITEBYTECODE"] = "1"
        for job in JOBS:
            call_started = time.monotonic()
            driver = root / "verification/additional-inputs" / job["driver"]
            result = subprocess.run([sys.executable, str(driver)] + job["args"],
                                    cwd=root, env=environment, text=True,
                                    capture_output=True, timeout=180)
            (logs / (job["output"] + ".stdout.txt")).write_text(result.stdout)
            (logs / (job["output"] + ".stderr.txt")).write_text(result.stderr)
            item = {"driver": job["driver"], "arguments": job["args"],
                    "report": job["output"], "returncode": result.returncode,
                    "elapsed_seconds": time.monotonic() - call_started}
            records.append(item)
            if result.returncode:
                raise ValueError("Finite comparison failed: " + job["driver"])
            reference = root / "verification/additional-inputs" / job["output"]
            output = root / "build/auxiliary" / job["output"]
            original_data = json.loads(reference.read_text())
            regenerated_data = json.loads(output.read_text())
            if mathematical_payload(original_data, True) != mathematical_payload(regenerated_data, True):
                raise ValueError("Mathematical payload mismatch: " + job["output"])
            item.update({"mathematical_payload_equal": True,
                         "supplied_sha256": sha256(reference),
                         "regenerated_sha256": sha256(output)})
            print(json.dumps({"completed": job["output"],
                              "mathematical_payload_equal": True}), flush=True)
        # No supplied input, including any frozen certificate, may be changed.
        for relative, expected in BINDINGS.items():
            if sha256(root / relative) != expected:
                raise ValueError("Supplied input was modified: " + relative)
        report["success"] = True
        report["supplied_inputs_unchanged"] = True
    except Exception as exc:
        report["error"] = str(exc)
    report["elapsed_seconds"] = time.monotonic() - started
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"success": report["success"], "comparisons": len(records),
                      "report": "build/cartan-boundary-replay.json",
                      "elapsed_seconds": report["elapsed_seconds"],
                      **({"error": report["error"]} if "error" in report else {})}),
          flush=True)
    return 0 if report["success"] else 1

if __name__ == "__main__":
    raise SystemExit(main())
