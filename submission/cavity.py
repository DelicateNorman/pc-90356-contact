"""Sufficient certificate for a strict polynomial cavity and its rms ratio.

Default examples are controls. Passing requires a proof by interval coverage.
"""

import json
from pathlib import Path
import sys
from fractions import Fraction as Q
from flint import arb, acb, ctx


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(p):
    need(type(p) is dict and set(p) == {"den", "pairs", "ratio2"}, "keys")
    d = p["den"]
    need(type(d) is int and 1 <= d <= 10**12, "denominator")
    pairs = p["pairs"]
    need(type(pairs) is list and 1 <= len(pairs) <= 64, "degrees")
    for ab in pairs + [p["ratio2"]]:
        need(
            type(ab) is list
            and len(ab) == 2
            and all(type(a) is int and abs(a) < 10**30 for a in ab),
            "integer pair",
        )
    top, bottom = p["ratio2"]
    need(bottom > 0, "ratio denominator")
    ratio = sum(
        Q(n * n * (a * a + b * b), 9 * d * d) for n, (a, b) in enumerate(pairs, 3)
    )
    need(ratio == Q(top, bottom), "ratio squared")
    return [(n, acb(a, b) / d) for n, (a, b) in enumerate(pairs, 3) if a or b], ratio


def interval(lo, hi):
    # Endpoints in this implementation are exactly representable dyadics.
    x = arb((lo + hi) / 2, (hi - lo) / 2)
    need(x.contains(arb(lo)) and x.contains(arb(hi)), "interval")
    return x


def project(coeff, turns):
    out = []
    for n, a in coeff:
        sine, cosine = (turns * (2 * n) * arb.pi()).sin_cos()
        z = a * acb(cosine, sine)
        out.append((n, z.real, z.imag))
    return out


def values(proj, r):
    s = arb(-3)
    A = arb(-6)
    B = C = D = arb(0)
    for n, a, b in proj:
        x = r ** (n - 2)
        s += x * a
        A += n * x * a
        B -= n * x * b
        C += n * (n - 1) * x * a
        D += n * (n - 1) * x * b
    return 4 + r * r * s, A, (6 - C) * B * B - 2 * D * A * B + (6 + C) * A * A


def enclose(coeff, bits=160, depth=15):
    ctx.prec = bits
    leaves = boxes = 0
    reason = "coverage"

    def radial(proj, lo, hi, n):
        nonlocal boxes, reason
        boxes += 1
        need(boxes <= 1500000, "box budget")
        U, A, K = values(proj, interval(lo, hi))
        if A < 0 and (hi <= 1 or U > 0 or U < 0 or K > 0):
            return True
        if not n:
            reason = "radial" if not A < 0 else "curvature"
            return False
        mid = (lo + hi) / 2
        return radial(proj, lo, mid, n - 1) and radial(proj, mid, hi, n - 1)

    def sector(lo, hi, n):
        nonlocal leaves, reason
        mid = (lo + hi) / 2
        # Only use the central ray to propose a dyadic exterior point.
        axis = project(coeff, arb(mid))
        a, b = 1.0, 2.0
        for _ in range(10):
            t = (a + b) / 2
            u, s, _ = values(axis, arb(t))
            if u < 0 or not s < 0:
                b = t
            else:
                a = t
        b = b + 1 / 32
        proj = project(coeff, interval(lo, hi))
        reason = "boundary bracket"
        if (
            values(proj, arb(1))[0] > 0
            and values(proj, arb(b))[0] < 0
            and radial(proj, 0.0, 1.0, 9)
            and radial(proj, 1.0, b, 10)
        ):
            leaves += 1
            return
        need(n > 0, reason)
        sector(lo, mid, n - 1)
        sector(mid, hi, n - 1)

    sector(0.0, 1.0, depth)
    return leaves, boxes


def check(p, require_violation, **opts):
    ctx.prec = opts.get("bits", 160)
    coeff, ratio = read(p)
    if require_violation:
        need(ratio > 1, "not a strict violation")
    leaves, boxes = enclose(coeff, **opts)
    return f"ratio^2 {ratio} sectors {leaves} boxes examined {boxes}"


def controls():
    positive = json.loads(Path("controls.json").read_text())
    for i, p in enumerate(positive):
        print("admissible", i, check(p, False))
    base = positive[1]
    wrong = [
        ({**base, "unknown": 0}, False),
        ({**base, "den": True}, False),
        ({**base, "pairs": [[1]]}, False),
        ({**base, "ratio2": [2, 1]}, False),
        (positive[3], True),
        ({"den": 2, "pairs": [[0, 0], [1, 0]], "ratio2": [4, 9]}, False),
        ({"den": 1, "pairs": [[0, 0], [1, 0]], "ratio2": [16, 9]}, True),
        ({"den": 10, "pairs": [[11, 0]], "ratio2": [121, 100]}, True),
    ]
    for j, (p, strict) in enumerate(wrong):
        try:
            check(p, strict)
        except ValueError as e:
            print("reject", j + 1, e)
            continue
        raise RuntimeError("invalid control passed")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        controls()
    else:
        print(
            "certified strict counterexample",
            check(json.loads(Path(sys.argv[1]).read_text()), True),
        )
