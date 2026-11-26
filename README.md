# Ultraviolet obstructions to gravitational clocks in null-cone quantum gravity

Author: Anonymous. Text CC0 1.0; code MIT. Prepared with substantial AI assistance (see the
paper's closing statement). Unrefereed.

Version 0.1.0-candidate. DOI [10.5281/zenodo.24563185](https://doi.org/10.5281/zenodo.24563185) (all versions:
10.5281/zenodo.24563184). Release page: https://evidencepress.org/releases/null-cone-clock-uv-obstructions/

## What this is about

Chandrasekaran (2026, arXiv:2611.34924v1) proposes a quantisation of gravity on intersecting null
cones in which a *gravitational clock* (the affine time light needs to reach a given corner area)
cuts out a finite-dimensional Hilbert space for a causal diamond, and a quadratic *cap cost* of
radiation is used to count its states. Both steps are spectral, so the clock and the cost must be
self-adjoint operators. The clock is the exponential of the square of a quantum field integrated
over an interval with sharp ends, which is where ultraviolet problems usually appear.

This paper tests the construction in the linearised radiative sector about a round cone, where
everything reduces to explicit quadratic forms of a chiral boson on an interval. The sector is
quantised in a natural Fock realisation compatible with the source's local ultraviolet behaviour
(the variance of its Gaussian and the positive-frequency structure of its shear two-point
function). The source allows other Gaussian widths; the paper does not show that its
representation is this one, and says with each theorem whether it depends on the choice.

## Main results

- **Every state (A, B).** Every Gaussian state gives probability one to shear configurations with
  infinite focusing on every subinterval; without a regulator the Weyl-ordered focusing form is
  infinite on every state.
- **Fock realisation (B-D).** With K radial modes the Weyl-ordered ground value grows like
  K^2 with an explicit constant; in the joint limit K^2/s_p -> lambda the classical clock reading
  tends to (eps^-d - eps)/(d+1). The normal-ordered ground value on the whole generator lies
  between -C1 K - C2 ln K and -c K. The Wick-ordered clock is a positive form with the classical
  vacuum reading that is not closable, and every closable form below it is zero (Theorem D, the
  central result). Each of the three natural orderings fails to give a clock with the domain and
  properties the construction uses.
- **Smooth windows.** Smoothing the window removes the end-point pair kernel but not the pinned cap
  amplitude: the smoothed pair kernel is still not Hilbert-Schmidt.
- **Cap cost (E-G).** Weyl law N(E) = (1 - eps^3) E^3/(1152 pi^7) + O(E^(5/2)) and the exact
  configuration count log D ~ (4/3)[(1 - eps^3)/(5760 pi^3)]^(1/4) (s Q*)^(3/4). Summed over
  harmonics the normal-ordered cost is unbounded below on Fock space (at least c J^4), and at
  every fixed radial cutoff the diagonalising transformation is not implementable. The state in
  which the count is a count of eigenvalues exists as a pure quasi-free state.
- **Not shown.** That the non-linear construction fails; that every self-adjoint realisation is
  excluded; non-implementability with all radial modes (numerical only, open).

## Files

| File | What it is |
|---|---|
| `uv-obstructions.pdf`, `.tex` | the paper |
| `figure.pdf`, `figure.png` | Figure 2 |
| `modes.py` | mode functions, kernels A and B, ground values, Bogoliubov matrices, lemma constants |
| `qcost.py` | cap cost (source eq. D.40), linearised clock excess, frequency solver with diagnostics |
| `fock.py` | truncated Fock space and the Wick-ordered clock on it |
| `check_kernels.py` ... `check_sensitivity.py` | one script per group of results (Appendix D of the paper) |
| `check_revision.py` | Theorem C(iii), Propositions 6.5 and 10.1, convergence diagnostics |
| `test_all.py` | automated checks; every quantity recomputed |
| `run_all.sh` | regenerates all logs and the figure; stops at the first failure |
| `make_figure.py`, `make_markdown.py` | figure; markdown build (needs pandoc and the `.aux` file) |
| `logs/` | JSON and console output of every script |
| `requirements.txt`, `environment.yml` | package versions |

## Reproduce

    uv run --python 3.13 --with numpy==2.5.3 --with scipy==1.18.1 --with matplotlib==3.11.2 \
        bash run_all.sh            # add --full for K = 2048 (closability) and K = 512 (singular)
    python3 -O test_all.py         # about 30 seconds; exits 1 on any failure
    python3 -O check_revision.py   # about one minute; exits 1 on any failure

Every check exits with status 1 on failure and uses explicit comparisons, so it also fails under
`python -O`. Floating-point checks carry declared tolerances (stated next to each check), so the
results compare across platforms. Parameters: eps = 0.1, s_p = 1, s = 1 unless a script states
otherwise. Quadratic kernels and ground values of the focusing integral scale as 1/s_p and cost
quantities as 1/s; the exponential clock does not scale.

## Release records

| File | What it is |
|---|---|
| `AI_INDEX.md` | machine-oriented map of claims, evidence and limits |
| `REVIEW_SUMMARY.md` | public summary of the internal AI-assisted checking (not peer review) |
| `RESEARCH_GATES.json` | prior-art map, sources read and limitation triage |
| `REPLAY_RECEIPT.md`, `ENVIRONMENT.txt` | release replay and comparison policy |
| `.github/workflows/replay.yml`, `tools/compare_json.py` | CI: manifest, `test_all.py` and `check_revision.py` under `-O` on Linux, JSON comparison, negative control |
| `refs.bib` | the paper's bibliography |
| `LICENSE.md`, `CITATION.cff`, `.zenodo.json`, `MANIFEST.sha256` | licences, citation metadata, deposit metadata, SHA-256 sums |

CI runs the fast checks only; the full `run_all.sh --full` replay (about 20 minutes) was run for the release and is
recorded in `REPLAY_RECEIPT.md`. `logs/revision.json` is compared at relative 1e-6 (absolute 1e-9 below 1e-6).
