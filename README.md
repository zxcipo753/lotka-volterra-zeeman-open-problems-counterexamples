# Three geometric thresholds for competitive Lotka–Volterra carrying simplices

**Counterexamples to Questions 4.6 and 4.7 of Zeeman and Zeeman**  
Bio2 · `v1.0.0` · December 18, 2026

1. **Peiwei Wu** — [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669) · `affiliations: []`
2. **Qian Peng** — [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485) · `affiliations: []` · corresponding author: [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

Read the [manuscript](main.pdf) or its [LaTeX source](main.tex). The target questions are on p. 721 of E. C. Zeeman and M. L. Zeeman, *Trans. Amer. Math. Soc.* **355** (2003), 713–734, [DOI 10.1090/S0002-9947-02-03103-3](https://doi.org/10.1090/S0002-9947-02-03103-3).

## What the examples separate

For each fixed dimension at least three and either orientation, a single shear separates strict chord shape, support by the coexistence tangent plane and definite local curvature. The first degeneracy is at a vertex; the second contact is on a facet. All nonzero boundary equilibria can have the predicted strict height even when the tangent plane cuts that facet. The factor four compares the last two **displacements from a moving reference**, not the uncentered parameters.

- **Theorems A and B:** Sections 2–7 prove the estimates, give four rational systems in dimensions three and four, and establish the fixed-dimension thresholds, including equality cases.
- **Theorem C:** Section 8 gives an explicit parameter bound in every dimension if the crossing can be detected at an axis. Its three-species example has cyclic dominance.
- **Comparison:** Section 9 proves that Baigent's Example 5 family already accommodates the strengthened three-dimensional configuration, with the tuning `k = 2716/195`, `t = ±1/20000`. The family, not those deductions, is attributed to Baigent. See the [source notes](SOURCES.md).

## Reproduce

Run in this directory with Python 3.8 or later. The verifier uses only integers and `fractions.Fraction`; it needs no package installation, files of numerical data, network, or external solver.

```sh
python3 -B verify.py
python3 -I -S -OO -B verify.py
python3 -I -S -OO -B test_mutations.py
```

`verify.py` must exit 0 after four shear cases, two saddle and two definite-jet Example 5 cases, and two cyclic cases. It raises `ArithmeticError` on a failed certificate. Checks include 44 nonempty shear supports, 26 positive-dimensional proper faces, equilibrium and vertex jets, both ratio-chart barriers, and the signed facet residual. A separate homogeneous polynomial calculation on the whole section encloses all 16 shear heights, including the uniform-facet negative controls, and both tuned Example 5 heights. In Table 2 an entry `k` means the **open** interval `(k, k+1)` after the column's signed scaling.

`test_mutations.py` runs a clean baseline and 17 individually changed copies in a temporary directory. It accepts a negative control only on exit 1 with its designated arithmetic diagnostic, never on a syntax or import error. Its own success status is 0. Neither program proves the analytical estimates, the threshold quantifiers or historical priority.

Rebuild the PDF with Tectonic and its standard TeX bundle. The first build may fetch TeX resources. The fixed build epoch is optional and corresponds to midnight UTC on the manuscript date.

```sh
SOURCE_DATE_EPOCH=1797552000 tectonic main.tex
```

## Citation and release record

`CITATION.cff` supplies the preferred manuscript citation and the verification software citation. `.zenodo.json` is a Zenodo/InvenioRDM record draft with ordered `metadata.creators`, not a legacy GitHub deposit request. The record stores empty lists; CFF omits the optional singular field and records the empty lists as annotations. See [RELEASE_CHECKLIST.md](RELEASE_CHECKLIST.md) for validation results. No repository identifier or publication DOI is assigned by this bundle.
