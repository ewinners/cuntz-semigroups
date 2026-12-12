"""Bounded exact Adams E2 input for the absolute M=3 choice triangle.

Reuses the already audited minimal-resolution engine from the archive.
This computes Ext and its maps, never stable homotopy groups or lambda.
The engine uses right modules over A^op, equivalent to usual left A-modules.
Every Milnor-basis action is reconstructed from the square generators, and
the complete module identities are checked before resolving anything.
"""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import sys
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CORE_PATH = HERE / "c7_a2_minimal_resolution.py"
THOM_PATH = HERE / "m3_absolute_steenrod_modules.py"


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


core = load_module("m3_resolution_core", CORE_PATH)
thom = load_module("m3_thom_modules", THOM_PATH)


class AdaptedModule:
    def __init__(self, module, top=12):
        self.name = module.name
        self.keep = [j for j, d in enumerate(module.degrees) if d <= top]
        self.index = {old: new for new, old in enumerate(self.keep)}
        self.degrees = [module.degrees[j] for j in self.keep]
        self.dim = len(self.degrees)
        self.action = [[0] * core.NA for _ in range(self.dim)]
        generators = [core.AI[(1 << k, 0, 0, 0)]
                      for k in range(5) if (1 << k, 0, 0, 0) in core.AI]
        square_columns = {}
        for g in generators:
            square_columns[g] = [
                sum(1 << self.index[t] for t in core.bits(module.apply(core.AD[g], 1 << j))
                    if t in self.index)
                for j in self.keep
            ]

        def compose_after(columns, g):
            return [core.xor_values(v, square_columns[g]) for v in columns]

        def pack(columns):
            return sum(v << (self.dim * j) for j, v in enumerate(columns))

        def unpack(value):
            mask = (1 << self.dim) - 1
            return [(value >> (self.dim * j)) & mask for j in range(self.dim)]

        matrices = [None] * core.NA
        matrices[0] = [1 << j for j in range(self.dim)]
        for degree in range(1, max(core.AD) + 1):
            pivots = {}
            for g in generators:
                previous = degree - core.AD[g]
                if previous < 0:
                    continue
                for a, a_degree in enumerate(core.AD):
                    if a_degree != previous:
                        continue
                    v = core.MUL[a][g]
                    w = pack(compose_after(matrices[a], g))
                    while v:
                        p = v.bit_length() - 1
                        if p not in pivots:
                            pivots[p] = (v, w)
                            break
                        pv, pw = pivots[p]
                        v ^= pv
                        w ^= pw
                    if not v:
                        assert w == 0, (self.name, "generator relation", degree, a, g)
            for a, a_degree in enumerate(core.AD):
                if a_degree != degree:
                    continue
                v, w = 1 << a, 0
                while v:
                    p = v.bit_length() - 1
                    assert p in pivots, ("square generators did not span", degree, a)
                    pv, pw = pivots[p]
                    v ^= pv
                    w ^= pw
                matrices[a] = unpack(w)
        for a in range(core.NA):
            assert matrices[a] is not None
            for j, value in enumerate(matrices[a]):
                self.action[j][a] = value
        for g in generators:
            assert matrices[g] == square_columns[g]
        core.verify_algebra_and_module(self)

    def act(self, value, algebra_basis):
        return core.xor_values(value, [row[algebra_basis] for row in self.action])


def restrict_columns(old_columns, source, target):
    return [sum(1 << target.index[j] for j in core.bits(old_columns[i])
                if j in target.index) for i in source.keep]


def verify_map(source, target, columns):
    for j in range(source.dim):
        assert all(source.degrees[j] == target.degrees[k] for k in core.bits(columns[j]))
        for a in range(core.NA):
            assert target.act(columns[j], a) == core.xor_values(source.action[j][a], columns)


def ext_profile(resolution, smax, tmax):
    return {f"{s},{t}": sum(d == t for d, _ in resolution[s].gens)
            for s in range(smax + 1) for t in range(tmax + 1)
            if any(d == t for d, _ in resolution[s].gens)}


def map_profile(source_resolution, target_resolution, lifted, smax, tmax):
    # A module map source -> target induces Ext(target) -> Ext(source).
    result = {}
    for s in range(smax + 1):
        source, target = source_resolution[s], target_resolution[s]
        for t in range(tmax + 1):
            source_gens = [j for j, (d, _) in enumerate(source.gens) if d == t]
            target_gens = [j for j, (d, _) in enumerate(target.gens) if d == t]
            if not source_gens and not target_gens:
                continue
            rows = []
            span = {}
            for j in target_gens:
                pos = target.index[(j, 0)]
                row = sum(int(bool(lifted[s][k] & (1 << pos))) << i
                          for i, k in enumerate(source_gens))
                rows.append(row)
                core.add_span(row, span)
            result[f"{s},{t}"] = {
                "domain_dimension": len(target_gens),
                "codomain_dimension": len(source_gens),
                "rank": len(span),
                "row_bitmasks": rows,
            }
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--smax", type=int, default=12)
    parser.add_argument("--tmax", type=int, default=23)
    parser.add_argument("--top", type=int, default=12)
    parser.add_argument("--output", type=Path, default=ROOT / "build/auxiliary/m3_absolute_adams_e2.json")
    args = parser.parse_args()
    start = time.time()
    assert 12 <= args.top <= 22
    assert args.tmax < 31
    core.configure_algebra("full", args.tmax)
    modules = {"P": AdaptedModule(thom.P, args.top),
               "Y": AdaptedModule(thom.Y, args.top),
               "B2": AdaptedModule(thom.B, args.top)}
    gysin = restrict_columns(thom.gysin, modules["B2"], modules["Y"])
    quotient = restrict_columns(thom.quotient, modules["Y"], modules["P"])
    verify_map(modules["B2"], modules["Y"], gysin)
    verify_map(modules["Y"], modules["P"], quotient)
    resolutions = {key: core.resolution(module, args.smax, args.tmax, key)
                   for key, module in modules.items()}
    alpha = core.comparison(resolutions["Y"], resolutions["P"], quotient)
    beta = core.comparison(resolutions["B2"], resolutions["Y"], gysin)
    output = {
        "scope": "Full mod-two Steenrod algebra Ext and induced E2 maps only; no stable-homotopy assertion",
        "not_computed": "Adams differentials, hidden extensions, Q_eta, lambda_eta",
        "algebra": "right modules over A^op, equivalent to usual left Steenrod modules",
        "algebra_cutoff": args.tmax,
        "algebra_dimension": core.NA,
        "smax": args.smax,
        "tmax": args.tmax,
        "spectrum_skeleton": args.top,
        "module_dimensions": {key: module.dim for key, module in modules.items()},
        "Ext": {key: ext_profile(res, args.smax, args.tmax) for key, res in resolutions.items()},
        "alpha_P_to_Y": map_profile(resolutions["Y"], resolutions["P"], alpha, args.smax, args.tmax),
        "beta_Y_to_B2": map_profile(resolutions["B2"], resolutions["Y"], beta, args.smax, args.tmax),
        "h0": {key: core.h0_products(res, args.tmax) for key, res in resolutions.items()},
        "dependencies_sha256": {
            str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (CORE_PATH, THOM_PATH, core.PRIOR / "c5_cobar_probe.py")
        },
        "self_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "elapsed_seconds": time.time() - start,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"output": str(args.output), "elapsed_seconds": output["elapsed_seconds"],
                      "stem11_alpha": {k: v for k, v in output["alpha_P_to_Y"].items()
                                       if int(k.split(",")[1]) - int(k.split(",")[0]) == 11},
                      "stem11_beta": {k: v for k, v in output["beta_Y_to_B2"].items()
                                      if int(k.split(",")[1]) - int(k.split(",")[0]) == 11}}, indent=2))


if __name__ == "__main__":
    main()
