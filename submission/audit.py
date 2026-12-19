from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as sp

x, y = sp.symbols("x y", real=True)
z = x + sp.I * y
assert (
    sp.expand(
        4 - 3 * (x * x + y * y) + sp.re(z**3) - (1 + x) * ((2 - x) ** 2 - 3 * y * y)
    )
    == 0
)
for coef in [1, sp.I, (3 + 4 * sp.I) / 5, -1]:
    U = 4 - 3 * (x * x + y * y) + sp.re(coef * z**3)
    assert sp.expand(sp.diff(U, x, 2) + sp.diff(U, y, 2)) == -12
    assert (
        sp.expand(
            (sp.diff(U, x) + 6 * x) ** 2
            + (sp.diff(U, y) + 6 * y) ** 2
            - 9 * (x * x + y * y) ** 2
        )
        == 0
    )
print("triangle identities: factorization, 4 orientations")
# Directly evaluate the derivative and its angular L2 norm on rational-coefficient examples.
from examples import examples
import numpy as np

for a in examples:
    den = 100000 if 17 in a else 1000
    z = np.exp(2j * np.pi * np.arange(128) / 128)
    f = sum(n * complex(*c) / den * z ** (n - 3) for n, c in a.items()) / 3
    r = sum(n * n * (h * h + k * k) for n, (h, k) in a.items()) / (9 * den**2)
    assert abs(np.mean(abs(f) ** 2) - r) < 1e-14
    print("ratio", round(r**0.5, 9), "sample peak", round(max(abs(f)), 9))
# If one mistook a zero residue for a rotating phase, H would be predicted
# to sum to zero on this three-point orbit. P=z^6 gives sum nine at z=1.
assert abs(sum(3 * np.exp(2j * np.pi * j * 6 / 3) for j in range(3)) - 9) < 1e-12
# Positive real initial phases at n=4,m=8. Every aligning ray leaves both terms
# positive. Moving pi/8 brings the phases to i,-1 with zero scalar product.
assert all(np.cos(4 * t) > 0.999 for t in [2 * np.pi * j / 4 for j in range(4)])
assert (
    abs(np.exp(4j * np.pi / 8) - 1j) < 1e-14 and abs(np.exp(8j * np.pi / 8) + 1) < 1e-14
)
print("zero residue and all-positive alignment controls distinguished")
