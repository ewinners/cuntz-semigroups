"""Check the fixed M=5 Adams certificate using exact integer arithmetic only.

Run with Python 3. No dependencies, network, input file, lattice search, or
floating-point arithmetic are used. JSON on stdout is the exact certificate.
"""

import json
from math import comb

DEGREE = 10
START = 3
MODULUS = 2048
WEIGHTS = [-275, -391, -59, 334, 168, -192, 816, -864]


def multiply(a, b):
    result = [0] * (DEGREE + 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[: DEGREE + 1 - i]):
            result[i + j] += x * y
    return result


def power(a, exponent):
    result = [1] + [0] * DEGREE
    for _ in range(exponent):
        result = multiply(result, a)
    return result


def inverse_line_power(q):
    if q == 0:
        return [1] + [0] * DEGREE
    return [(-1) ** d * comb(q + d - 1, d) for d in range(DEGREE + 1)]


def coefficient_matrix(k, other):
    # psi^other(theta_k) = k^3 (sum H^(-other*j))^5.
    summed = [0] * (DEGREE + 1)
    for j in range(k):
        summed = [a + b for a, b in zip(summed, inverse_line_power(other * j))]
    multiplier = [k**3 * a for a in power(summed, 5)]
    psi_t = [0] + [comb(k, d) if d <= k else 0 for d in range(1, DEGREE + 1)]
    columns = []
    for j in range(START, DEGREE + 1):
        substituted = power(psi_t, j)
        column = [k**6 * a for a in substituted]
        for i in range(j, DEGREE + 1):
            column[i] -= multiplier[i - j]
        columns.append(column[START:])
    return [list(row) for row in zip(*columns)]


EXPECTED_L3 = [
    [13122, 0, 0, 0, 0, 0, 0, 0],
    [124659, 52488, 0, 0, 0, 0, 0, 0],
    [-325863, 301806, 170586, 0, 0, 0, 0, 0],
    [1983609, 28431, 951345, 524880, 0, 0, 0, 0],
    [-7679286, 2396952, 1662120, 3254256, 1587762, 0, 0, 0],
    [27182223, -7370919, 4877010, 8629902, 11225871, 4776408, 0, 0],
    [-86785506, 27333126, -4851495, 17867790, 36796275, 38329362, 14342346, 0],
    [255626280, -86738121, 29124279, 11780640, 80046387, 146273121, 129205773, 43040160],
]
EXPECTED_L2 = [
    [256, 0, 0, 0, 0, 0, 0, 0],
    [2688, 768, 0, 0, 0, 0, 0, 0],
    [-9216, 3968, 1792, 0, 0, 0, 0, 0],
    [38144, -8064, 7040, 3840, 0, 0, 0, 0],
    [-129360, 38592, -4480, 14208, 7936, 0, 0, 0],
    [391704, -129296, 40640, 5760, 30592, 16128, 0, 0],
    [-1083440, 391704, -128720, 48320, 33408, 67456, 32512, 0],
    [2782800, -1083440, 391768, -125520, 73920, 105088, 149376, 65280],
]


def row_product(matrix):
    return [sum(WEIGHTS[i] * matrix[i][j] for i in range(8)) for j in range(8)]


def main():
    l3 = coefficient_matrix(3, 2)
    l2 = coefficient_matrix(2, 3)
    assert l3 == EXPECTED_L3
    assert l2 == EXPECTED_L2
    product3 = row_product(l3)
    product2 = row_product(l2)
    residues3 = [x % MODULUS for x in product3]
    residues2 = [x % MODULUS for x in product2]
    assert residues3 == [0] * 7 + [1024]
    assert residues2 == [0] * 8
    print(json.dumps({
        "M": 5,
        "ring": "Z[t]/(t^11)",
        "basis": [f"t^{j}" for j in range(3, 11)],
        "modulus": MODULUS,
        "weights": WEIGHTS,
        "L3": l3,
        "L2": l2,
        "weights_times_L3": product3,
        "weights_times_L2": product2,
        "weights_times_L3_mod_2048": residues3,
        "weights_times_L2_mod_2048": residues2,
        "verified": True,
    }, indent=2))


if __name__ == "__main__":
    main()
