# Review summary (internal, AI-assisted)

This is a public summary of the internal checking of version 0.1.0-candidate, without scores. It is not peer review,
independent reproduction or formal verification. No human referee has assessed the paper.

## What was done (26 November 2026)

1. **An owner review** of the first draft, with major and minor comments.
2. **One revision round** answering every major comment (below), with new results: Theorem C(iii) (lower bound),
   Proposition 6.5 (the pinned cap amplitude survives smoothing), Proposition 9.5 (the Q-vacuum exists as a pure
   quasi-free state) and Proposition 10.1 (the joint limit K²/s_p → λ), and a new script `check_revision.py`.
3. **A Claude re-review and line-by-line proof audit** of the revised paper, including the new proofs. No
   mathematical error; stale outputs, one attribution of a source statement and minor wording were corrected.
4. **One AI-assisted cross-model review with Astra (gpt-6.2-astra)**, a single call on the exact files. Its points
   were checked against the proofs and applied: the full-norm formula for the pinning asymptotic (Prop. 6.5); the
   upper bound in the joint limit via vacuum analyticity (Prop. 10.1); the cross term in Theorem C(iii); Theorem G
   stated at sufficiently large fixed radial cutoff only; and the quantifiers of Theorems A and B and of the fibre
   claim.
5. **A clean replay** of every script (`run_all.sh --full`, then `test_all.py` and `check_revision.py` under `-O`),
   and a release replay by the publisher (see REPLAY_RECEIPT.md).
6. **Re-freeze with five classic sources cited directly** (Simon 1978, Shale 1962, Powers–Størmer 1970,
   Ruijsenaars 1978, Kay–Wald 1991), after the owner supplied them; only the manuscript and its bibliography changed.

## Main objections and how they were handled

| Objection | Disposition |
|---|---|
| The paper presented one Fock representation as the source's | Stated throughout as a natural linearised realisation compatible with the source's local ultraviolet behaviour; dependence on it is stated per theorem |
| Theorem G overstated non-implementability | Proved only at every sufficiently large fixed radial cutoff; the continuum case is stated as open |
| "Normal ordering fails" read as "no clock exists" | Wording fixed: the three natural prescriptions fail to provide the required clock with the specified domain and properties; a table lists what is not shown |
| Pinning asymptotic asserted, not proved | Proved as Proposition 6.5 and checked numerically |
| Scaling limit unexplored | Proposition 10.1 (joint limit) with explicit constants |
| Normal-ordered ground value: slope claimed | Only −E₀ = Θ(K) is claimed (Theorem C(iii)) |
| Continuum non-implementability (all radial modes) | Attempted, not landed; stated as open with the obstacle |
| Paper length | Some repetition trimmed; growth comes from new results |

## Limits that remain

Linearised sector only, in one natural realisation that the source does not force. The results do not show that the
full non-linear construction fails, nor that every self-adjoint realisation is excluded. Theorem G holds at fixed
radial cutoff; the continuum case is open. Kato and Reed–Simon are cited as standard textbooks for definitions.
Literature search of limited scope. The computations check constants and finite-K values; the theorems rest on
written proofs.
