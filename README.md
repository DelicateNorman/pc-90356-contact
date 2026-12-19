# When can a convex cavity match the triangular kick?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal solver contributions, 19 December 2026. Partial result for [PC-90356 / #3284](https://github.com/OpenRSI-Foundation/physics-commons/issues/3284).

[Four-page proof](proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Selected technical events](trace/actions.jsonl) · [Supplementary output](check_output.txt)

For a nontriangle, matching the triangular residual magnitude at an individual point forces a strict sign on the radial derivative of the normalized harmonic remainder (with the angular cubic factor restored). This proves the sharp rms bound at every radius for any two harmonics, arbitrary support in one nonzero residue class, or the stated sector condition. The residue-class case even has the pointwise bound. The general outer annulus remains open. No counterexample is claimed.

The proof is analytic. Read §§2–3 for the component and contact argument, and §4 for the three applications, including a stronger 3,6 bound. The computation checks examples and edge cases only. For reproduction with Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0 and NumPy 2.5.5, keep assertions enabled:

```sh
python -I -B submission/audit.py
python -I -B submission/phases.py
```

The first command calls [examples.py](submission/examples.py) and uses [cavity.py](submission/cavity.py), an unchanged copy of the proposal's [interval checker](https://github.com/DelicateNorman/wake-kick-bound/blob/a7c8bcca2fb4b9cf0bb0ac77f6db3464d9d4033b/verify.py). It checks the domains and verifies that the strict counterexample test rejects each. Peak samples are diagnostic only. The second command uses rational turns and intersections of closed intervals, independently of the explicit phase choice in the paper. No official checker for a positive theorem is used.

Sources are in the [proof](submission/proof.md). Tools: OpenAI Codex (gpt-6.3-astra xhigh), Python and the packages above, GitHub CLI, curl, arXiv, OpenAlex, Ruff, Pandoc, TeX Live, Poppler. Text and data CC BY 4.0; code Apache-2.0.
