#!/usr/bin/env python3
"""Recompute the finite local representative rows and sphere-protection map.

This portable verifier uses the retained module definitions and exact Steenrod
resolution engine. It replaces an unavailable historical comparison driver; it
does not claim identity with that driver, nor infer Adams permanence, a stable
homotopy calculation or the uncomputed geometric coefficient.
"""
from pathlib import Path
import argparse
import ast
import hashlib
import importlib.util
import json
from math import comb
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "verification" / "additional-inputs"
EXPECTED_INPUTS = {'c7_a2_minimal_resolution.py': 'd7b51695666db5804db4a2a1b7b15e09af198dda7df90e7f3b0f6fb30b89d4fe', 'c5_cobar_probe.py': '8348dd1db8f160410919055a0ef1a0fa47fbd6f4a46663b842e987797e4f704d', 'm3_absolute_adams_e2.py': '156498d6f1e6ec24041d13abe044a5f39f9dffed13a630f976d5be9cce814417', 'local_nu_repair_first_relation_map.py': '71e970bf8f662e2a2d3ac6eb803ec17318af55317741a914694c2ed472a04123', 'LOCAL_REPRESENTATIVE_PERMANENCE_TARGETS.json': 'e31c5707546d6094250de9a9f90f77b697d0fb5ae83d3d706e9e373a0898356d', 'LOCAL_ETA_MU_TORSION_PROTECTION.json': '26c84569e8289c6588afa45c69cc34189a1be3f1026b5406dbe3ece7a984ccc4'}


def selected_definitions(path, names, namespace):
    tree = ast.parse(path.read_text())
    nodes = [node for node in tree.body
             if isinstance(node, (ast.ClassDef, ast.FunctionDef))
             and node.name in names]
    assert {node.name for node in nodes} == names, (path.name, names)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"),
         namespace)


def file_sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    for name, expected in EXPECTED_INPUTS.items():
        if file_sha(INPUTS / name) != expected:
            raise ValueError("Input digest mismatch: " + name)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(INPUTS))
    # Bind the engine import explicitly to the supplied publication input.
    probe_path = INPUTS / "c5_cobar_probe.py"
    probe_spec = importlib.util.spec_from_file_location("c5_cobar_probe", probe_path)
    probe = importlib.util.module_from_spec(probe_spec)
    sys.modules[probe_spec.name] = probe
    probe_spec.loader.exec_module(probe)
    core_path = INPUTS / "c7_a2_minimal_resolution.py"
    spec = importlib.util.spec_from_file_location("local_protection_core", core_path)
    core = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = core
    spec.loader.exec_module(core)
    core.configure_algebra("full", 22)

    namespace = {"core": core, "comb": comb}
    driver_path = INPUTS / "m3_absolute_adams_e2.py"
    module_path = INPUTS / "local_nu_repair_first_relation_map.py"
    selected_definitions(driver_path,
                         {"AdaptedModule", "verify_map", "map_profile"}, namespace)
    selected_definitions(module_path, {"poly_mul", "LocalModule"}, namespace)
    tree = ast.parse(module_path.read_text())
    assignments = []
    names = {"factor", "pair_twist", "rep_twist"}
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
                isinstance(target, ast.Name) and target.id in names
                for target in node.targets):
            assignments.append(node)
    assert len(assignments) == 3
    exec(compile(ast.Module(body=assignments, type_ignores=[]),
                 str(module_path), "exec"), namespace)
    raw = namespace["LocalModule"](representative=True)
    module = namespace["AdaptedModule"](raw, 12)
    resolution = core.resolution(module, 12, 22, "local representative")
    rows = {}
    for stem in (10, 11):
        rows[str(stem)] = {}
        for filtration in range(min(12, 22 - stem) + 1):
            degree = filtration + stem
            generators = [j for j, (d, _) in enumerate(resolution[filtration].gens)
                          if d == degree]
            rows[str(stem)][str(filtration)] = {
                "internal_degree": degree,
                "generator_indices": generators,
                "dimension": len(generators),
            }
    h0 = {key: value for key, value in core.h0_products(resolution, 12).items()
          if (lambda st: st[1] - st[0])(list(map(int, key.split(",")))) in (10, 11)}
    expected_rows = json.loads(
        (INPUTS / "LOCAL_REPRESENTATIVE_PERMANENCE_TARGETS.json").read_text())
    assert rows == expected_rows["rows"], "local representative row mismatch"
    assert h0 == expected_rows["h0"], "local representative h0 matrix mismatch"
    basis = json.loads(json.dumps([raw.basis[j] for j in module.keep]))
    assert basis == expected_rows["basis"], "local representative basis mismatch"

    sphere = core.FiniteModule(0, 0)
    augmentation = [int(degree == 0) for degree in module.degrees]
    namespace["verify_map"](module, sphere, augmentation)
    sphere_resolution = core.resolution(sphere, 6, 22, "sphere")
    comparison = core.comparison(resolution[:7], sphere_resolution, augmentation)
    profile = namespace["map_profile"](
        resolution[:7], sphere_resolution, comparison, 6, 16)["6,16"]
    expected_map = json.loads(
        (INPUTS / "LOCAL_ETA_MU_TORSION_PROTECTION.json").read_text())
    source_indices = [j for j, (d, _) in enumerate(sphere_resolution[6].gens)
                      if d == 16]
    target_indices = [j for j, (d, _) in enumerate(resolution[6].gens) if d == 16]
    expected_masks = [sum(value << j for j, value in enumerate(row))
                      for row in expected_map["sphere_to_Zloc_rows"]]
    assert source_indices == expected_map["sphere_generator_indices"]
    assert target_indices == expected_map["Zloc_generator_indices"]
    assert profile["row_bitmasks"] == expected_masks
    assert profile == {"domain_dimension": 1, "codomain_dimension": 6,
                       "rank": 1, "row_bitmasks": [1]}

    # Verify this is exactly the isolated kernel of the next h0 map at (6,16).
    h0_entry = h0["6,16"]
    h0_masks = [sum(value << j for j, value in enumerate(row))
               for row in h0_entry["rows"]]
    assert len(h0_masks) == 6
    assert h0_masks[0] == 0
    span = {}
    for row in h0_masks:
        core.add_span(row, span)
    assert len(span) == 5

    inputs = [core_path, INPUTS / "c5_cobar_probe.py", driver_path, module_path,
              INPUTS / "LOCAL_REPRESENTATIVE_PERMANENCE_TARGETS.json",
              INPUTS / "LOCAL_ETA_MU_TORSION_PROTECTION.json"]
    report = {
        "status": "passed",
        "scope": "Full supplied finite local representative rows and h0 maps; "
                 "actual bottom augmentation and lifted sphere-to-Z comparison "
                 "at (6,16); isolated next-h0 kernel. No automatic permanence "
                 "or infinite-tail inference.",
        "replacement_for_unavailable_driver": "4f35fb247e38c603419da313371bbf610bb78268a20633d02aab4d2e2bd89deb",
        "rows_equal": True, "h0_matrices_equal": True, "basis_equal": True,
        "sphere_to_Z_at_6_16": profile,
        "sphere_generator_indices": source_indices,
        "Z_generator_indices": target_indices,
        "next_h0_rank": len(span),
        "input_sha256": {str(path.relative_to(ROOT)): file_sha(path)
                         for path in inputs},
        "verifier_sha256": file_sha(Path(__file__)),
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
