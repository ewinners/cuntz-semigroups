"""Exact E2 images of three ordinary Hopf products in the M=3 Thom spectrum."""
from pathlib import Path
import hashlib
import importlib.util
import json
import sys

HERE = Path(__file__).resolve().parent
DRIVER = HERE / "m3_absolute_adams_e2.py"
spec = importlib.util.spec_from_file_location("m3_hopf_adams", DRIVER)
driver = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = driver
spec.loader.exec_module(driver)
core = driver.core
core.configure_algebra("full", 12)
module = driver.AdaptedModule(driver.thom.Y, 12)
resolution = core.resolution(module, 1, 12, "Y-Hopf-products")


class SphereModule:
    def __init__(self, degree):
        self.degrees = [degree]
        self.dim = 1
        self.action = [[int(a == 0) for a in range(core.NA)]]

    def act(self, value, operation):
        return value if operation == 0 else 0


results = {}
for degree, monomial, name in ((4, (1, 1), "sigma_times_xy"),
                               (8, (1, 3), "nu_times_xy3"),
                               (8, (3, 1), "nu_times_x3y")):
    sphere = SphereModule(degree)
    columns = [int(driver.thom.Y.basis[j] == monomial) for j in module.keep]
    driver.verify_map(module, sphere, columns)
    sphere_resolution = core.resolution(sphere, 1, 12, name)
    comparison = core.comparison(resolution, sphere_resolution, columns)
    result = driver.map_profile(resolution, sphere_resolution, comparison, 1, 12)["1,12"]
    assert result == {"domain_dimension": 1, "codomain_dimension": 2,
                      "rank": 1, "row_bitmasks": [2]}
    results[name] = {"sphere_degree": degree, "cohomology_functional": monomial,
                     "E2_image": [0, 1], "matrix": result}

output = {
    "scope": "Algebraic Hopf-product comparison; geometric realizations are in the companion proof",
    "not_claimed": "A realization of the x3y primitive or of the detector-one Ext class",
    "results": results,
    "driver_sha256": hashlib.sha256(DRIVER.read_bytes()).hexdigest(),
    "self_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
destination = Path(__file__).with_suffix(".json")
destination.write_text(json.dumps(output, indent=2) + "\n")
print(json.dumps({"output": str(destination), "results": results}, indent=2))
