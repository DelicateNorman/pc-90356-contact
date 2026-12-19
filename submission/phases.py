"""Exact phases in turns: exhaustive alternative over angle grids, independent of the domain."""

from math import gcd
from fractions import Fraction as Q


def check_case(n, m, j, L):
    # Start with equal phases j/L, relative harmonic winding k=m-n.
    # In units 1/(4Ln) of a turn, add equal-spacing rotations
    # or rotations bringing the lower term to a quarter-turn.
    k = m - n
    if n % k:
        q = k // gcd(n, k)
        return any(
            4 * (j * q + u * L) % (4 * L * q) in range(L * q, 3 * L * q + 1)
            for u in range(q)
        )
    # Independently check existence via intersections of
    # closed phase intervals, allowing either direction.
    p = n // k
    # |relative turns| <= 1/(4p); require both phases in [1/4,3/4] mod 1.
    v = Q(j, L)
    for l in (-1, 0, 1):
        for h in (-1, 0, 1):
            a = max(Q(-1, 4 * p), (l + Q(1, 4) - v) / p, (h + Q(1, 4) - v) / (p + 1))
            b = min(Q(1, 4 * p), (l + Q(3, 4) - v) / p, (h + Q(3, 4) - v) / (p + 1))
            if a <= b:
                return True
    return False


if __name__ == "__main__":
    total = 0
    for n in range(3, 33):
        for m in range(n + 1, n + 36):
            for j in range(64):
                assert check_case(n, m, j, 64)
                total += 1
    print("exact phase feasibility cases", total)
