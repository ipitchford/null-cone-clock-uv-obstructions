"""Combined constraint H = W/((1-eps) delta) + Q/Q*  (Section 9.6).  The one-particle
frequencies of H are computed for each harmonic; the count of excitations of H above
its own ground value is fitted and compared with the analytic coefficient
C_H = (1/6pi) int_eps^1 dv / (a(v)^2 b(v)),
a = 4 pi^2/Q* + pi (1-v)/(v (1-eps) delta),  b = 4 pi^2/(Q* v^2)
(Theorem E applied to H).  Also: one-particle costs of the clock excess W alone (Proposition 9.6)."""
import json, math, sys, numpy as np
from qcost import q_blocks, w_blocks, freqs
from modes import gauss
eps = 0.1; K = 48; J = next((int(a) for a in sys.argv[1:] if a.isdigit()), 120)
coef = lambda C: (4 / 3) * (18 * (math.pi**4 / 90) * C)**0.25
vv, wq = gauss(eps, 1.0, 4000)
def C_H(delta, Qs):
    a = 4 * math.pi**2 / Qs + math.pi * (1 - vv) / (vv * (1 - eps) * delta); b = 4 * math.pi**2 / (Qs * vv**2)
    return float(np.sum(wq / (a**2 * b)) / (6 * math.pi))
AW, BW = w_blocks(K, eps); res = {}
res["clock_only"] = {}
for Kc in [32, 64, 128, 256, 512, 1024]:
    fW = freqs(*w_blocks(Kc, eps)); res["clock_only"][Kc] = fW[:4].tolist()
    print(f"clock-only one-particle costs per harmonic (units 1/s), K={Kc:5d}: {np.round(fW[:4], 3)}   ln(K)/(2 pi^2) = {math.log(Kc)/(2*math.pi**2):.4f}   1/cost_1 = {1/fW[0]:.4f}")
kk = np.array(sorted(res["clock_only"])); inv = np.array([1 / res["clock_only"][k][0] for k in kk])
res["soft_slope"] = float(np.polyfit(np.log(kk), inv, 1)[0])
print(f"slope of 1/(s nu_1) against ln K: {res['soft_slope']:.4f}   (1/(2 pi^2) = {1/(2*math.pi**2):.4f})")
for delta in [0.05, 0.2]:
    for Qs in [0.5, 1.0, 2.0]:
        allf = []; monot = True
        for j in range(2, J + 1):
            AQ, BQ = q_blocks(K, j, eps)
            fH = freqs(AW / ((1 - eps) * delta) + AQ / Qs, BW / ((1 - eps) * delta) + BQ / Qs)
            monot &= bool(np.all(fH >= freqs(AQ / Qs, BQ / Qs) - 1e-8)); allf.append(np.repeat(fH, 2 * (2 * j + 1)))
        nus = np.concatenate(allf); g = np.linspace(np.sort(nus)[200], min(f.min() for f in allf[-3:]), 30)
        N = np.array([(nus <= x).sum() for x in g]); C = float(np.linalg.lstsq(np.vstack([g**3, g**2, g]).T, N, rcond=None)[0][0])
        Ca = C_H(delta, Qs); res[f"{delta},{Qs}"] = dict(C_fit=C, c_fit=coef(C), C_analytic=Ca, c_analytic=coef(Ca), monotone=monot, rel_diff=coef(C) / coef(Ca) - 1)
        print(f"delta={delta} Q*={Qs}: coefficient of s^(3/4): fitted {coef(C):.4f}, analytic {coef(Ca):.4f};  cap only {0.064842*Qs**0.75:.4f};  nu_i(H) >= nu_i(Q/Q*) for all i: {monot};  relative difference {100*(coef(C)/coef(Ca)-1):+.1f}%", flush=True)
json.dump(res, open("logs/combined.json", "w"), indent=1)
