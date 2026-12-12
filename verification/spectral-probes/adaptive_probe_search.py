"""Exact worst-case adaptive line-spectral tests with the product supplied."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
import json
from math import isqrt
from time import monotonic


def sign_class(value, prime):
    residue = value % prime
    return min(residue, prime - residue)


def candidates(prime, ordered_product, known_unlabeled):
    groups = defaultdict(list)
    for a, b in combinations(range(1, (prime + 1) // 2), 2):
        if sign_class(a*b, prime) != ordered_product:
            continue
        weights = frozenset((a, b))
        cross = frozenset((sign_class(a+b, prime), sign_class(a-b, prime)))
        ratio = min(sign_class(a * pow(b, -1, prime), prime),
                    sign_class(b * pow(a, -1, prime), prime))
        profile = len(weights & cross) if known_unlabeled else -1
        groups[profile].append((weights, cross, ratio))
    return groups


def solve(rows, prime, check_brute):
    if len({row[2] for row in rows}) <= 1:
        return 0, 0
    universe = (1 << len(rows)) - 1
    geometries = defaultdict(int)
    answers = []
    for i, (_, _, ratio) in enumerate(rows):
        geometries[ratio] |= 1 << i
    for label in range(1, (prime + 1) // 2):
        cells = [0] * 4
        for i, (singletons, crosses, _) in enumerate(rows):
            outcome = 2 * int(label in singletons) + int(label in crosses)
            cells[outcome] |= 1 << i
        assert cells[1].bit_count() <= 2 and (cells[2] | cells[3]).bit_count() <= 1
        answers.append(tuple(cells))
    hits = set(universe ^ cells[0] for cells in answers)
    hits.discard(0)
    options = [[hit for hit in hits if hit >> i & 1] for i in range(len(rows))]
    assert all(options)

    @lru_cache(maxsize=600000)
    def cover(uncovered):
        if not uncovered:
            return 0
        best_options = None
        pending = uncovered
        while pending:
            element = pending & -pending
            pending ^= element
            masks = {uncovered & h for h in options[element.bit_length() - 1]}
            local = [m for m in masks if not any(m != t and m & t == m for t in masks)]
            if best_options is None or len(local) < len(best_options):
                best_options = local
                if len(local) == 1:
                    break
        best_options.sort(key=int.bit_count, reverse=True)
        lower = (uncovered.bit_count() + 2) // 3
        best = uncovered.bit_count()
        for mask in best_options:
            best = min(best, 1 + cover(uncovered ^ mask))
            if best == lower:
                break
        return best

    finishable = set()
    geometry_masks = list(geometries.values())
    for cells in answers:
        choices = []
        for cell in cells:
            if cell:
                choices.append({cell & geom for geom in geometry_masks if cell & geom})
        for combination in product(*choices):
            finishable.add(sum(combination))
    terminal_masks = sorted(finishable, key=int.bit_count, reverse=True)
    best_depth = len(rows)
    for terminal in terminal_masks:
        missing = universe ^ terminal
        if 1 + (missing.bit_count() + 2) // 3 < best_depth:
            best_depth = min(best_depth, 1 + cover(missing))
    nodes = cover.cache_info().misses

    if check_brute:
        @lru_cache(maxsize=None)
        def adaptive(survivors):
            if any(survivors & geom == survivors for geom in geometry_masks):
                return 0
            best = survivors.bit_count()
            for cells in answers:
                remaining = [survivors & cell for cell in cells if survivors & cell]
                if len(remaining) > 1:
                    best = min(best, 1 + max(adaptive(part) for part in remaining))
            return best
        assert adaptive(universe) == best_depth
    return best_depth, nodes


def run(first, last, brute_limit):
    for prime in range(max(17, first), last+1):
        if any(prime % d == 0 for d in range(2, isqrt(prime) + 1)):
            continue
        count = (prime - 1) // 2
        squares = {sign_class(a*a, prime) for a in range(1, count+1)}
        products = [1]
        if len(squares) < count:
            products.append(next(a for a in range(1, count+1) if a not in squares))
        for known_unlabeled in (False, True):
            stats = []
            start = monotonic()
            for product_class in products:
                budget = {}
                for profile, rows in candidates(prime, product_class, known_unlabeled).items():
                    depth, nodes = solve(rows, prime, prime <= brute_limit)
                    budget[profile] = dict(depth=depth, candidates=len(rows), cover_states=nodes)
                stats.append(dict(product=product_class, profile_results=budget))
            print(json.dumps(dict(prime=prime, known_unlabeled=known_unlabeled,
                                 worst=max(c['depth'] for s in stats for c in s['profile_results'].values()),
                                 details=stats, seconds=monotonic()-start)), flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('first', type=int)
    parser.add_argument('last', type=int)
    parser.add_argument('--brute-through', type=int, default=43)
    args = parser.parse_args()
    run(args.first, args.last, args.brute_through)
