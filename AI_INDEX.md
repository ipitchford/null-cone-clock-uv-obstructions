# AI index: Ultraviolet obstructions to gravitational clocks in null-cone quantum gravity (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) and the
paper [uv-obstructions.pdf](uv-obstructions.pdf) (source [uv-obstructions.tex](uv-obstructions.tex); Markdown
[uv-obstructions.md](uv-obstructions.md)). Section 1 states the construction under study, the question, what was known,
what is new with the status of each result, and a roadmap; Section 11 relates the results to the source's argument;
Section 13 lists open problems; Appendix D describes the numerical methods.
DOI 10.5281/zenodo.24563185 (concept 10.5281/zenodo.24563184).
Status: unrefereed candidate; internal AI-assisted review (Claude review panel and proof audit, re-review) and one
AI-assisted cross-model review (Astra, gpt-6.2-astra); not peer review.

## Setting

Source: Chandrasekaran (2026), "An algebraic quantization of gravity from the null cone", arXiv:2611.34924v1 (posted
25 November 2026). Clock u = ∫_ε^1 e^{Ξ(v)} dv, Ξ the focusing integral (quadratic in the shear). Linearised
radiative sector about a round cone: on each generator a chiral boson on [ε, 1]. K radial modes, J angular cutoff,
s_p and s scale parameters; ε = 0.1, s_p = s = 1 in the computations unless stated. The Fock results hold in a stated
natural linearised Fock realisation compatible with the source's local ultraviolet behaviour (Gaussian variance and
positive-frequency structure of the shear two-point function); the source does not force this realisation.

## Claims and where they are proved

| ID | Claim | Location | Dependence |
|---|---|---|---|
| A | Every Gaussian measure obeying the uncertainty relation gives probability one to configurations with Ξ infinite on every subinterval | Theorem A, §4 | realisation-independent |
| B0 | Without a regulator the Weyl-ordered focusing form is +∞ on every state whose smeared focusing fields have second moments | Prop. 5.1, §5 | realisation-independent |
| B | With K modes the Weyl-ordered ground value on [a,b] is π² ln(b/a) K²/(2 s_p (1−ε)²) (1+O(K^{−1/4})) | Theorem B, §5 | Fock realisation |
| C | Normal-ordered ground value on the whole generator between −C₁K−C₂ ln K and −cK (−E₀ = Θ(K)); not an operator on finite-particle vectors; no finite-particle vector in the form domain of the exponential at large K | Theorem C, Props 6.1–6.2, §6 | Fock realisation |
| P65 | Smoothing the window removes the end-point kernel but not the pinned cap amplitude; smoothed pair kernel not Hilbert–Schmidt | Prop. 6.5, §6.6 | Fock realisation |
| D | Central result: the Wick-ordered clock form (positive, classical vacuum reading 1−ε) is not closable; every closable form below it is zero | Theorem D, §7 | Fock realisation |
| H | Conditional extension beyond the linearised sector under hypothesis (H), sufficient only | Prop. 8.1, §8 | conditional |
| E | One-particle Weyl law of the cap cost N(E) = (1−ε³)E³/(1152π⁷) + O(E^{5/2}) | Theorem E, §9, App. B | classical cost and symplectic form only |
| F | log D = (4/3)[(1−ε³)/(5760π³)]^{1/4} (sQ*)^{3/4} (1+o(1)) | Theorem F, §9 | classical cost and symplectic form only |
| G | Summed over tensor harmonics the normal-ordered cap cost is unbounded below on Fock space (at least cJ⁴); at every sufficiently large FIXED radial cutoff the diagonalising Bogoliubov transformation is not unitarily implementable. Continuum (all radial modes): OPEN | Theorem G, §9.5 | Fock realisation |
| P95 | The Q-vacuum exists as a pure quasi-free state (count realised in its GNS representation) | Prop. 9.5 | via Khavkine–Moretti |
| P101 | Joint limit K²/s_p → λ: classical clock reading → (ε^{−d} − ε)/(d+1); at λ = 0.1 the reading 2.465 = 2.74(1−ε) against endpoint factor 4.067 | Prop. 10.1, §10.2 | Fock realisation |

Scope statement: the three natural prescriptions (Weyl, normal and Wick ordering) fail to provide the required clock
with the specified domain and properties. This is not a claim that no clock can exist, and the results do not show
that the non-linear construction fails. Four mechanisms are separated: local roughness (A, B), sharp window ends
(C, D), the pinned cap amplitude (Prop. 6.5) and angular proliferation (G). Credit: Helfer (1996, 1999) for the
mechanisms behind C and G; Freidel–Kirklin (2026) covariant normal ordering relates to Theorem D under an
identification not shown here.

## Evidence

| Check | Program | Output |
|---|---|---|
| Kernel estimates (§3) | [check_kernels.py](check_kernels.py) | [logs/check_kernels.txt](logs/check_kernels.txt), [logs/kernels.json](logs/kernels.json) |
| Theorem A admissible pairs | [check_gaussian.py](check_gaussian.py) | logs/check_gaussian.txt, logs/gaussian.json |
| Theorem B Weyl coefficient 14.03 at ε = 0.1; normal-ordered E₀ (−618.48 at K = 512) | [check_weyl.py](check_weyl.py) | logs/check_weyl.txt, logs/weyl_normal.json |
| Exponential-domain thresholds K₀ | [check_expdomain.py](check_expdomain.py) | logs/check_expdomain.txt, logs/expdomain.json |
| Theorem D table and one-particle values | [check_closability.py](check_closability.py), [check_singular.py](check_singular.py) | logs/check_closability.txt, logs/check_singular.txt |
| Weyl-law constant 2.871e-7 (fit 2.847e-7); log D coefficient 0.0648 | [check_counting.py](check_counting.py) | logs/check_counting.txt, logs/counting.json |
| Theorem G numbers | [check_angular.py](check_angular.py) | logs/check_angular.txt, logs/angular.json |
| Combined constraints, soft modes | [check_combined.py](check_combined.py) | logs/check_combined.txt |
| Truncated Wick clock eigenvalues | [check_fock.py](check_fock.py), [fock.py](fock.py) | logs/check_fock.txt |
| Cap-position dependence | [check_sensitivity.py](check_sensitivity.py) | logs/check_sensitivity.txt |
| Theorem C(iii), Props 6.5 and 10.1, convergence diagnostics | [check_revision.py](check_revision.py) | logs/check_revision.txt, logs/revision.json |
| 16 automated checks (Wick vacuum reading 0.9 = 1−ε, etc.) | [test_all.py](test_all.py) | logs/test_all.txt |
| Figure 2 | [make_figure.py](make_figure.py) | figure.pdf, figure.png |

Shared code: [modes.py](modes.py), [qcost.py](qcost.py), [fock.py](fock.py). The computations check constants,
finite-K values and identities; the theorems rest on written proofs.

## Replay and records

[README.md](README.md), [ENVIRONMENT.txt](ENVIRONMENT.txt), [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), CI
[.github/workflows/replay.yml](.github/workflows/replay.yml) with comparator [tools/compare_json.py](tools/compare_json.py).
Review: [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md). Prior art and limitation triage: [RESEARCH_GATES.json](RESEARCH_GATES.json).
Bibliography: [refs.bib](refs.bib). Licences: [LICENSE.md](LICENSE.md). Citation: [CITATION.cff](CITATION.cff).
Hashes: [MANIFEST.sha256](MANIFEST.sha256).
