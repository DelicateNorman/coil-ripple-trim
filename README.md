# How much ripple survives current correction?

[Eight-page research note](proof.pdf) · [Source and references](proof.md) · [Research record](log.md) · [Selected tool events](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Joint proposers, equal shares. 18 December 2026. For review.

Place circular coils in an axially periodic vacuum solenoid. After measuring pitch errors, one can adjust every current by at most 25% while keeping the total fixed. We ask for the limiting optimized RMS radial field on the logarithmic scale in Section 1. The bounds at both ends of the proposed transition do not determine that limit.

## Reproduce the finite checks

The [certificate](certificate.json) contains integer lists in units of 10⁻¹⁴. The first lists current multipliers at indices 0 through 15 for the outward example, extended by reflection. The second lists the constant followed by the 15 cosine coefficients of the lower test on the alternating example. Both use the geometry fixed in Section 8.

Use Python with assertions enabled. Only python-flint is needed for the certificate. Install NumPy and SciPy as well for the other two scripts.

```sh
python3 -B verify.py
python3 -B direct.py
python3 -B generate.py
```

- [Verifier](verify.py) / [output](verify.out): checks the field separation using integer current tests and 192-bit Arb balls with a rigorous infinite-tail estimate. It also rejects ten malformed or inadequate certificates, including uniform currents, out-of-box settings of correct total and a reversed lower witness. Pass a JSON file as the first argument to check that candidate alone.
- [Independent calculation](direct.py) / [output](direct.out): solves the full real exact-cancellation systems at 256 bits and checks current ranges. The ring field transform and periodized derivative tests are numerical diagnostics. The derivative comparison includes a bound on omitted images, not a floating-point error proof.
- [Generator](generate.py): uses double precision and reflection symmetry to propose the two lists, then rounds. It prints JSON. Decisions use the separate verifier, not the generating solve.

For an answer to the open question one needs a probabilistic asymptotic argument. No finite example serves as that argument. Section 9 provides a way to bound the physical statistic using two linear feasibility thresholds with slightly different current limits.

Build the PDF with Pandoc, pdfLaTeX, newtx, Source Sans Pro and needspace:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Tools: OpenAI Codex (gpt-6.3-astra xhigh) for literature searches, derivations, implementation, checks and writing. Python 3.12.3, python-flint 0.9.0 (Arb), NumPy 2.5.5, SciPy 1.18.1, Ruff, arXiv, Crossref, Zenodo, NIST DLMF, GitHub CLI, Pandoc, pdfLaTeX and Poppler. Human contributions: supervision and computational resources, 50% each. Text and data under CC BY 4.0; code under Apache-2.0. External works retain their own terms.
