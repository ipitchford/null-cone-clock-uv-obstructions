# Replay receipt (v0.1.0-candidate, 26 November 2026)

Release replay by the publisher from a fresh copy of the approved candidate without its logs, macOS arm64, working
directory = package root, 14:28-14:38 UTC. Interpreter as printed inside the run (see [ENVIRONMENT.txt](ENVIRONMENT.txt)):
CPython 3.13.5 with numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2; every script optimised (PYTHONOPTIMIZE=1 / -O).

| Step | Exit | Result |
|---|---|---|
| `bash run_all.sh --full` (eleven check scripts, check_revision.py, make_figure.py, test_all.py) | 0 | every console log (`logs/*.txt`) byte-identical to the shipped logs; JSON logs byte-identical except angular.json, expdomain.json, fock.json and revision.json, which agree under the comparison policy (revision.json differs only by the declared key rename); figure.png byte-identical; figure.pdf regenerated (embedded date) |
| `python3 -O test_all.py` | 0 | 16 PASS ("all tests passed") |
| `python3 -O check_revision.py` | 0 | 15 PASS ("all revision checks passed") |
| Negative control: test 9 with the expected Wick vacuum reading shifted by 1e-3, `-O` | 1 | "FAIL 9  Wick vacuum reading" |

The replay ran on the candidate frozen before the five classic sources were cited directly; the re-freeze changed only
uv-obstructions.tex, .pdf and .md, so every script and log is byte-identical to the replayed files. After the replay
only the title-page DOI line of uv-obstructions.tex, the rebuilt PDF, a DOI line and records section in README.md and
the release records changed. GitHub CI on Linux reruns the fast checks with the negative control.
