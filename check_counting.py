"""Theorems E and F: one-particle spectrum of the cap cost Q (source eq. D.40).
(a) lowest frequencies and solver diagnostics; (b) per-harmonic counts against the
WKB integral (1/pi) int sqrt(mu^2 - 2 t_j^2/v^2)_+ dv, mu = E/(8 pi^2);
(c) total count against (1-eps^3) E^3/(1152 pi^7), the fit being regenerated here;
(d) exact saddle-point count against the Tauberian asymptotic;
(e) normal-ordered ground value of Q as the radial cutoff grows."""
import json, math, numpy as np
from qcost import q_blocks, freqs
from modes import gauss
eps = 0.1
def run(K=64, J=140, verbose=True, eps=eps):
    out = {}; spectra = {}; worst = dict(min_eig_M=1e9, pairing_defect=0.0)
    for j in range(2, J + 1):
        w, d = freqs(*q_blocks(K, j, eps), return_diagnostics=True); spectra[j] = w
        worst["min_eig_M"] = min(worst["min_eig_M"], d["min_eig_M"]); worst["pairing_defect"] = max(worst["pairing_defect"], d["pairing_defect"])
    out["diagnostics"] = worst; out["lowest"] = {j: spectra[j][:4].tolist() for j in (2, 5, 20)}
    if verbose:
        print("(a) lowest s*nu:", {j: np.round(spectra[j][:3], 2).tolist() for j in (2, 5, 20)}, " diagnostics:", worst)
    vv, wq = gauss(eps, 1.0, 4000); rows = []
    for E in [6000.0, 12000.0]:
        mu = E / (8 * math.pi**2)
        for j in [2, 10, 30, 60]:
            cnt = int((spectra[j] <= E).sum()); wkb = float(np.sum(wq * np.sqrt(np.clip(mu**2 - (j - 1) * (j + 2) / vv**2, 0, None))) / math.pi)
            rows.append((E, j, cnt, wkb))
            if verbose: print(f"(b) E={E:.0f} j={j:3d}: count={cnt:3d}  WKB={wkb:6.2f}")
    out["per_j"] = rows
    nus = np.concatenate([np.repeat(spectra[j], 2 * (2 * j + 1)) for j in spectra])
    Emax = min(spectra[J][0], 0.7 * spectra[2][-1]); grid = np.linspace(1000, Emax, 40)
    N = np.array([(nus <= g).sum() for g in grid])
    C_fit = float(np.linalg.lstsq(np.vstack([grid**3, grid**2, grid]).T, N, rcond=None)[0][0])
    C_an = (1 - eps**3) / (1152 * math.pi**7)
    out.update(grid=grid.tolist(), N=N.tolist(), C_fit=C_fit, C_analytic=C_an, E_max_valid=float(Emax))
    coef = lambda C: (4 / 3) * (18 * (math.pi**4 / 90) * C)**0.25
    out["coefficient_fit"], out["coefficient_analytic"] = coef(C_fit), coef(C_an)
    if verbose:
        print(f"(c) valid range s*nu <= {Emax:.0f};  N/E^3 at ends: {N[0]/grid[0]**3:.3e}, {N[-1]/grid[-1]**3:.3e};  fitted C = {C_fit:.4e};  analytic C = {C_an:.4e}")
        print(f"    coefficient of (s Q*)^(3/4): fitted {coef(C_fit):.5f}, analytic {coef(C_an):.5f}")
    rows = []
    for sQ in [4e3, 1e4, 2e4, 4e4]:
        sel = nus[nus <= sQ]; betas = np.logspace(-6, 0, 600)
        sad = float(min(b * sQ - np.sum(np.log1p(-np.exp(-b * sel))) for b in betas)); rows.append((sQ, sad, coef(C_an) * sQ**0.75))
        if verbose: print(f"(d) s*Q*={sQ:.0e}: canonical upper bound from the spectrum = {sad:7.2f};  asymptotic = {coef(C_an)*sQ**0.75:7.2f}")
    out["saddle"] = rows
    return out
if __name__ == "__main__":
    out = run()
    rows = []
    for K in [16, 32, 64, 128, 256]:
        A, B = q_blocks(K, 2, eps); w = freqs(A, B); E0 = 0.5 * w.sum() - 0.5 * float(np.real(np.trace(A))); rows.append((K, E0, float(w[0])))
        print(f"(e) j=2, K={K:4d}: normal-ordered ground value of Q = {E0:.4f} (units 1/s);  lowest frequency {w[0]:.3f}")
    out["ground_value_Q"] = rows
    json.dump(out, open("logs/counting.json", "w"), indent=1)
