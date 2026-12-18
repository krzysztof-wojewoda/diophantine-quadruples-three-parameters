"""Verify the ALICE witness for Problem 5.14 using only the standard library."""

from itertools import combinations
from math import isqrt


ENTRIES = (-29_791, 77_841, 100_625, 216_000)
PARAMETERS = (6_448_694_400, 9_977_486_400, 33_838_347_600)


def is_square(value):
    return value >= 0 and isqrt(value) ** 2 == value


def all_parameters(products):
    """Enumerate every integer n using two distinct pair products p < q."""
    p, q = min(combinations(sorted(set(products)), 2), key=lambda pair: pair[1] - pair[0])
    gap = q - p
    found = set()
    # If p+n = u² and q+n = v², then (v-u)(v+u) = q-p.
    for f in range(1, isqrt(gap) + 1):
        g, remainder = divmod(gap, f)
        if remainder or (g - f) % 2:
            continue
        n = ((g - f) // 2) ** 2 - p
        if all(is_square(product + n) for product in products):
            found.add(n)
    return tuple(sorted(found))


def main():
    if len(set(ENTRIES)) != 4 or 0 in ENTRIES:
        raise ValueError("Expected four distinct nonzero integers")
    if len(set(PARAMETERS)) != 3 or 0 in PARAMETERS:
        raise ValueError("Expected three distinct nonzero parameters")

    pairs = tuple(combinations(ENTRIES, 2))
    products = tuple(a * b for a, b in pairs)
    print("Quadruple:", ENTRIES)
    print("Pair order:", pairs)
    for n in PARAMETERS:
        roots = []
        for (a, b), product in zip(pairs, products):
            value = product + n
            if not is_square(value):
                raise ValueError(f"{a} * {b} + {n} = {value} is not a square")
            roots.append(isqrt(value))
        print(f"n = {n}: roots = {tuple(roots)}")

    found = all_parameters(products)
    if found != PARAMETERS:
        raise ValueError(f"The full parameter list differs: {found}")
    print("Verified all 18 squares.")
    print("Complete list of integer parameters:", found)


if __name__ == "__main__":
    main()
