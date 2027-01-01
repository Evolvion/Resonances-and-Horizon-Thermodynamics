# What Photon-Sphere Resonances Determine About Black-Hole Geometry and Thermodynamics

**Jan Vorel · 1 January 2027**

[Paper PDF](Resonances-and-Horizon-Thermodynamics.pdf) · [Interactive guide](index.html) · [Article reader](letter.html) · [Algebra and checks](lean.html)

Which horizon quantities can two black holes share even if their areas differ? For an analytic, static spherical exterior with the specified asymptotic ends and a single nondegenerate optical maximum, the complete photon-sphere expansions of a neutral massless scalar determine $\mathcal B=\kappa_H R_h^{D-2}$. The relation to $TS$ uses the area law.

| Question | Where to start |
| --- | --- |
| How do the poles determine a static determinant? | [Theorem 1](letter.html#thm-main) and [Theorem 2](letter.html#st-uniqueness) |
| Which assumptions recover the entire metric? | [Scalar rigidity](letter.html#cor-rigidity), [two fields](letter.html#thm-metric) and [the radial condition](letter.html#prop-scalar-metric) |
| How many metrics can share the same data? | [Theorem 8](letter.html#thm-classify) classifies every admissible real monic quartic by a sign test. |
| Can equal expansions hide an area change? | [Proposition 21](letter.html#prop-explicit-dec) gives a smooth pair with a difference of $73/1369$ at fixed temperature. |

## Read and explore

Open `index.html` in a recent browser. The guide, article and check pages work offline with the folder intact. External bibliography links require a connection. JavaScript powers the experiments and notes. Native MathML renders the article.

- Compare the RN and KK representatives, then switch to an independent test Maxwell field.
- Follow the proof from outgoing poles to the static determinant. Compare two higher angular modes and inspect the magnetic characteristic factor.
- Explore the two quartic triples, change a signed parameter, and compare with the unique case $H(-m)<0$.
- Reconstruct a five-dimensional cubic from four coefficients.
- Repeat the finite-degree noise experiment using the continued-fraction pole data in Appendix B.8.
- Compare smooth and analytic deformations. Step through all 200 intervals of the energy inequalities, then check which assumptions imply uniqueness.

In the reader, press `/` to find a theorem, equation or subject. Choose a number to see its explanation, PDF page and related material. Notes stay in browser storage when available. Export them as Markdown to retain a separate copy. Moving the folder or clearing browser data can affect local notes.

## One article source

Edit [paper/article.tex](paper/article.tex) and its included TeX and bibliography files. The PDF and HTML reader share this source. The reader takes equation numbers, references and page links from the completed TeX build. The interactive explanations are in [guide/notes.txt](guide/notes.txt). The proof view reads [lean/Inverse.lean](lean/Inverse.lean).

Run commands from the repository root with Python 3.9 or later.

| Command | Purpose |
| --- | --- |
| `python3 -B build.py` | Typeset the single PDF with Tectonic. No Lean or Pandoc is required. |
| `python3 -B build.py --guide` | Also regenerate the article reader, check page and demonstration inputs using Pandoc with MathML. |
| `python3 -B build.py --offline --guide --check` | Use cached TeX resources and compare the generated files byte for byte without overwriting them. |
| `python3 -B verify.py --site` | Check local links, controls, reader structure and equation numbering. |
| `python3 -B verify.py` | Check the site and run all the standard-library Python comparisons in [checks/](checks/). |
| `python3 -B verify.py --lean` | Optionally check three algebraic identities with the pinned Lean toolchain and report the axioms used. |

The supplied build used Tectonic 0.17.0 and Pandoc 3.11. Tectonic may need to populate its package cache on the first run. Byte comparison assumes the same tools, fonts and TeX resources. Temporary files are confined to the build directory.

## Limits of the checks

The quartic result uses exact large-degree coefficients in a common frequency sector. The smooth examples concern equality of expansions to all algebraic orders. They allow smaller differences in individual pole locations. The two stress tensors in Proposition 21 satisfy the dominant energy condition. Only the seed is assigned a magnetic matter model.

The numerical examples test normalizations and specific calculations. In the interactive fit the component errors follow the signs of a local sensitivity gradient. The resulting shifts describe that specific perturbation. The browser uses double precision. The Python benchmark uses higher-precision decimal arithmetic.

The optional [Lean checks](lean/README.md) cover the algebra of equations (72), (75) and (96). The paper supplies the analytic arguments, geometric assumptions and branch choices. None of the build steps require Lean.

## Citation

Use [CITATION.bib](CITATION.bib) or [CITATION.cff](CITATION.cff). The article discloses AI assistance in Section 14.
