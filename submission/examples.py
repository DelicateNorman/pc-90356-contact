from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cavity import check

examples = [
    {3: (975, 0), 4: (1, 2)},
    {4: (120, -80), 8: (3, 4)},
    {3: (560, -40), 5: (25, 35), 7: (2, -4), 9: (1, 0)},
    {3: (-450, 30), 4: (-10, 50), 6: (-5, 1), 9: (-1, 1)},
    {3: (40000, 0), 17: (1, -1)},
]
for a in examples:
    den = 100000 if 17 in a else 1000
    b = {
        "pairs": [list(a.get(n, (0, 0))) for n in range(3, max(a) + 1)],
        "den": den,
        "ratio2": [
            sum(n * n * (h * h + k * k) for n, (h, k) in a.items()),
            9 * den * den,
        ],
    }
    print(list(a), check(b, False))
    try:
        check(b, True)
    except ValueError as e:
        assert str(e) == "not a strict violation"
    else:
        raise AssertionError
