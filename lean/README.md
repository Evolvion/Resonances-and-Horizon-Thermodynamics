# Algebra of the inverse formulas

[Inverse.lean](Inverse.lean) contains three short proofs using Lean 4 and its standard library. The article and the numerical checks run independently.

| Declaration | Input and conclusion |
| --- | --- |
| [twoOvertones](../lean.html#twoOvertones) | Two affine functions agreeing at two distinct squared overtone labels have equal coefficients, as used in (72). |
| [quarticProduct](../lean.html#quarticProduct) | Given the local identities for C₀, K and the signed damping correction, elimination yields the squared product relation from (75) after clearing denominators. |
| [cubicProduct](../lean.html#cubicProduct) | Given the scaled cubic coefficients and the peak and horizon relations, the identities for the peak and squared product in (96) follow. |

The spectral expansions, analytic estimates, positivity, square root choice and geometric admissibility remain in the paper. These proofs do not formalize the full inverse theorems.

Use the toolchain specified in [lean-toolchain](lean-toolchain). Run `python3 -B verify.py --lean` from the repository root for the axiom report, or `lean -DwarningAsError=true Inverse.lean` from this folder to check the file alone. Neither mathlib nor a Lake project is needed.
