#!/usr/bin/env python3
"""Exact arithmetic for Oshima's mixed C5 projective-stem kernel.

The topological input and the positive-index periodicity convention are
documented in ../MIXED_C5_TWO_PRIMARY_COKERNEL_Z4.md. This script verifies
only the stated rational polynomial and denominator arithmetic.
"""
from fractions import Fraction
from math import gcd
from pathlib import Path
import json

n = -17
alpha4 = Fraction(n * (15*n**3 + 150*n**2 + 485*n + 502), 2**7 * 3**2 * 5)
alpha6 = Fraction(n * (63*n**5 + 1575*n**4 + 15435*n**3 + 73801*n**2
                       + 171150*n + 152696), 2**10 * 3**4 * 5 * 7)
assert n % 4 == 3 and n % 8 == 7
C4 = 24 // gcd(n, 24)
C5 = C4 * (C4 * alpha4).denominator
C6 = C5 if (n % 2 == 0 or n % 32 in (1, 11, 27)) else 2 * C5
den = (C6 * alpha6).denominator
order = 2 * den
two_part = order & -order
assert (alpha4, alpha6) == (Fraction(8993, 80), Fraction(1790423, 20160))
assert (C4, C5, C6, den, order, two_part) == (24, 240, 480, 42, 84, 4)
assert 504 % order == 0
report = dict(formal_residue=n, alpha4=str(alpha4), alpha6=str(alpha6),
              C4=C4, C5=C5, C6=C6, product=str(C6*alpha6), denominator=den,
              projective_subgroup_order=order, two_primary_order=two_part,
              ambient_eleven_stem_order=504,
              conclusion="kernel at two is <2c> in Z/8{c}, hence Z/4")
path = Path(__file__).with_suffix('.json')
path.write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
