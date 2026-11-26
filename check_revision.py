"""Checks for Theorem C(iii), Propositions 6.5 and 10.1, and convergence diagnostics.

(1) Smoothed focusing (Proposition 6.5): for a smooth h >= 0 with compact support in (eps, 1),
    s_p sqrt(nm) B^(h)_nm -> c_h = (1/4) int h w^-3 dw, so B^(h) is not Hilbert-Schmidt; the
    same kernel built from the periodic field chi (pinned amplitude removed) decays rapidly.
(2) Joint limit K^2/s_p -> lambda (Proposition 10.1): Z_K[eps,v]/s_p -> c(v) lambda uniformly,
    and int_eps^1 exp(c(v) lambda) dv = (eps^-d - eps)/(d + 1), d = pi^2 lambda/(2(1-eps)^2).
(3) Two-sided bound in Theorem C (part (iii)):  E0(K) >= -(2/c_A) sum_{n,m<=K} |B_nm|^2/m
    >= -C1 K - C2 (1 + ln K) on [eps, 1].
(4) Convergence diagnostics: quadrature doubling at the largest resolutions, and cutoff and
    window dependence of the fitted counting constant.

Every check is an explicit comparison that exits with status 1 on failure (no assert), so the
script also fails under python -O.  Tolerances are declared next to each check.
Run:  python3 check_revision.py      (writes logs/revision.json; about two minutes)."""
import json, math, sys
import numpy as np
from modes import alpha, gauss, f_modes, blocks, weyl_ground, bogoliubov
from qcost import q_blocks, freqs

eps = 0.1
out = {}
FAIL = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""), flush=True)
    if not ok:
        FAIL.append(name)


# ---------------------------------------------------------------- (1) smoothed focusing
def bump(w, lo=0.3, hi=0.8):
    u = (2 * w - lo - hi) / (hi - lo)
    out_ = np.zeros_like(w)
    inside = np.abs(u) < 1
    out_[inside] = np.exp(-1.0 / (1.0 - u[inside] ** 2))
    return out_


w, wq = gauss(0.3, 0.8, 40000)
h = bump(w)
c_h = 0.25 * float(np.sum(wq * h / w**3))
rows = []
for K in [16, 64, 256]:
    n = np.arange(1, K + 1)
    f = f_modes(n, w, eps)
    Bh = ((f * (wq * h)) @ f.T) / np.sqrt(np.outer(n, n))            # s_p = 1
    lead = c_h / np.sqrt(np.outer(n, n))
    resid = np.abs(Bh - lead) * np.sqrt(np.outer(n, n))               # = |s_p sqrt(nm) B - c_h|
    hs2 = float((np.abs(Bh) ** 2).sum())
    hi = n > K // 2                                                   # dyadic block (K/2, K]
    blk = float((np.abs(Bh[np.ix_(hi, hi)]) ** 2).sum())
    blk_lead = (c_h * float((1.0 / n[hi]).sum())) ** 2              # -> c_h^2 (ln 2)^2
    # periodic field chi: phi_n replaced by exp(i theta_n), i.e. the pinned amplitude removed
    al = alpha(eps)
    ph = np.exp(1j * al * n[:, None] * (w - eps))
    fchi = (1j * al * n[:, None] * ph - ph / w) / (2 * np.sqrt(w))
    Bchi = ((fchi * (wq * h)) @ fchi.T) / np.sqrt(np.outer(n, n))
    rows.append(dict(K=K, c_h=c_h, max_resid_high=float(resid[K // 2:, K // 2:].max()),
                     hs2=hs2, block=blk, block_over_lead=blk / blk_lead,
                     hs2_chi=float((np.abs(Bchi) ** 2).sum())))
    print(f"(1) K={K:4d}: c_h={c_h:.5f}  max |s_p sqrt(nm) B^h - c_h| over n,m>K/2 = {rows[-1]['max_resid_high']:.2e}  "
          f"||B^h||_HS^2={hs2:.5f}  dyadic block (K/2,K]: {blk:.6f} = {blk/blk_lead:.6f} x c_h^2 (sum 1/n)^2  unpinned ||B^h_chi||_HS^2={rows[-1]['hs2_chi']:.3e}")
out["smoothed"] = rows
# tolerances: residual below 1e-4 c_h for modes above K/2 at K=256 (rapid decay of the oscillatory terms);
# each dyadic block carries c_h^2 (sum 1/n)^2 -> c_h^2 ln^2 2 within 1e-3 at K=256, so the HS norm grows without bound;
# unpinned kernel: HS^2 stable to 1e-4 relative between K=64 and K=256.
check("smoothed kernel: s_p sqrt(nm) B^h_nm -> c_h", rows[-1]["max_resid_high"] < 1e-4 * c_h)
check("smoothed kernel: every dyadic block carries ~c_h^2 ln^2 2 (not Hilbert-Schmidt)",
      abs(rows[-1]["block_over_lead"] - 1) < 1e-3 and rows[-1]["hs2"] > rows[-2]["hs2"] > rows[0]["hs2"])
check("unpinned smoothed kernel is Hilbert-Schmidt (converged)", abs(rows[-1]["hs2_chi"] / rows[-2]["hs2_chi"] - 1) < 1e-4)

# ---------------------------------------------------------------- (2) joint limit
def Z_profile(K, nq_per_mode=24):
    """Z_K[eps, v] (s_p = 1) at the panel edges v of a composite Gauss rule, and those edges."""
    P = int(math.ceil(max(640, nq_per_mode * K) / 16))
    edges = np.linspace(eps, 1.0, P + 1)
    x16, w16 = np.polynomial.legendre.leggauss(16)
    hh = (edges[1:] - edges[:-1]) / 2; mid = (edges[1:] + edges[:-1]) / 2
    x = (mid[:, None] + hh[:, None] * x16[None, :]).ravel(); wt = (hh[:, None] * w16[None, :]).ravel()
    S = np.zeros_like(x)
    for n0 in range(1, K + 1, 128):
        n = np.arange(n0, min(K, n0 + 127) + 1)
        S += (np.abs(f_modes(n, x, eps)) ** 2 / n[:, None]).sum(0)
    panel = (wt * S).reshape(P, 16).sum(1)
    return edges, np.r_[0.0, np.cumsum(panel)]                        # Z = sum_n (1/n) int |f_n|^2


def c_of_v(v):
    return math.pi**2 * np.log(v / eps) / (2 * (1 - eps) ** 2)


def trap(y, x):
    return float(np.sum((y[1:] + y[:-1]) * (x[1:] - x[:-1])) / 2)


EWgrid = {}
for K in [32, 64, 128]:
    vg = np.r_[eps, np.linspace(eps + 0.9 / 60, 1.0, 60)]
    EWv = np.array([0.0] + [weyl_ground(*blocks(K, eps, eps, float(vv)))[0] for vv in vg[1:]])
    EWgrid[K] = (vg, EWv)
rows = []
for lam in [0.1, 0.5, 1.0]:
    d = math.pi**2 * lam / (2 * (1 - eps) ** 2)
    u_formula = (eps ** (-d) - eps) / (d + 1)
    for K in [32, 64, 128, 256, 1024]:
        v, Z = Z_profile(K)
        sp = K * K / lam
        u_mean = trap(np.exp(Z / sp), v)                               # int exp(Z_K[eps,v]/s_p) dv
        u_low = float("nan")
        if K in EWgrid:                                                # Jensen lower bound int exp(E0W[eps,v]/s_p) dv
            vg, EWv = EWgrid[K]
            u_low = trap(np.exp(EWv / sp), vg)
        vf = np.linspace(eps, 1.0, 20001); u_check = trap(np.exp(c_of_v(vf) * lam), vf)
        rows.append(dict(lam=lam, K=K, d=d, u_formula=u_formula, u_quadrature_of_formula=u_check,
                         u_exp_meanZ=u_mean, u_jensen_lower=u_low, endpoint=eps ** (-d),
                         max_dev=float(np.max(np.abs(Z / sp - c_of_v(v) * lam)))))
        print(f"(2) lambda={lam:.1f} K={K:5d}: (eps^-d - eps)/(d+1)={u_formula:.4f}  int exp(Z_K/s_p)={u_mean:.4f}  "
              f"Jensen lower bound from E0W={u_low:.4f}  sup_v|Z_K/s_p - c(v) lambda|={rows[-1]['max_dev']:.4f}  endpoint exp(c(1) lambda)={eps**(-d):.4f}")
out["joint_limit"] = rows
# tolerances: closed form vs trapezoid quadrature of the same integral 1e-5 (relative, 20001 nodes);
# sup_v |Z/s_p - c lambda| decreasing in K and below 2% of c(1) lambda at K = 1024; the vacuum mean within 2% of
# the closed form at K = 1024; the Jensen lower bound (coarse 61-point v grid) below the vacuum mean and
# approaching the closed form as K grows.
check("joint limit: closed form = quadrature", all(abs(r["u_formula"] / r["u_quadrature_of_formula"] - 1) < 1e-5 for r in rows))
for lam in [0.1, 0.5, 1.0]:
    rr = [r for r in rows if r["lam"] == lam]
    devs = [r["max_dev"] for r in rr]
    check(f"joint limit lambda={lam}: Z_K/s_p -> c(v) lambda uniformly",
          all(devs[i] > devs[i + 1] for i in range(len(devs) - 1)) and devs[-1] < 0.02 * c_of_v(1.0) * lam)
    lo = [r for r in rr if r["K"] in EWgrid]
    check(f"joint limit lambda={lam}: vacuum mean -> closed form; Jensen bound from E0W below it and converging",
          abs(rr[-1]["u_exp_meanZ"] / rr[-1]["u_formula"] - 1) < 0.02
          and all(r["u_jensen_lower"] <= r["u_exp_meanZ"] for r in lo)
          and abs(lo[-1]["u_jensen_lower"] / lo[-1]["u_formula"] - 1) < abs(lo[0]["u_jensen_lower"] / lo[0]["u_formula"] - 1))

# ---------------------------------------------------------------- (3) two-sided bound
c_A = 2 * math.pi**2 / (1 - eps)
C1 = alpha(eps) * (1 + 1 / eps) / 4
C2 = 17 / (8 * eps**2)
slope = 4 * C1**2 / c_A                       # = (1+eps)^2 / (2 eps^2 (1-eps))
rows = []
for K in [16, 64, 256, 512]:
    A, B = blocks(K, eps, eps, 1.0)
    EW, _ = weyl_ground(A, B); Z = 0.5 * float(np.real(np.trace(A))); E0 = EW - Z
    m = np.arange(1, K + 1)
    tr = -2 * float(np.real(np.trace(B @ np.linalg.solve(A, B.conj()))))
    mid = -(2 / c_A) * float((np.abs(B) ** 2 / m[None, :]).sum())
    expl = -slope * K - (4 * C2**2 / c_A) * (math.pi**2 / 6) * (1 + math.log(K))
    hs = float((np.abs(B) ** 2).sum()); lmax = float(np.linalg.eigvalsh(A).max())
    rows.append(dict(K=K, explicit=expl, weighted_sum=mid, trace=tr, E0=E0, upper=-hs / lmax))
    print(f"(3) K={K:4d}: -C1' K - C2'(1+ln K)={expl:10.1f} <= -(2/c_A) sum|B|^2/m={mid:9.2f} <= -2Tr(BA^-1B*)={tr:9.2f} "
          f"<= E0={E0:9.3f} <= -||B||^2/lmax={-hs/lmax:8.3f}")
out["two_sided"] = dict(slope_constant=slope, log_constant=4 * C2**2 / c_A * math.pi**2 / 6, rows=rows)
check("two-sided bound ordering at every K",
      all(r["explicit"] <= r["weighted_sum"] <= r["trace"] <= r["E0"] <= r["upper"] < 0 for r in rows))
check("weighted sum is linear in K (ratio to K settles within 5% between K=256 and 512)",
      abs((rows[-1]["weighted_sum"] / 512) / (rows[-2]["weighted_sum"] / 256) - 1) < 0.05)

# ---------------------------------------------------------------- (4) convergence diagnostics
conv = {}
A1, B1 = blocks(512, eps, eps, 1.0)
A2, B2 = blocks(512, eps, eps, 1.0, nq=48 * 512)
r1 = weyl_ground(A1, B1)[0]; r2 = weyl_ground(A2, B2)[0]
z1 = 0.5 * float(np.real(np.trace(A1))); z2 = 0.5 * float(np.real(np.trace(A2)))
conv["weyl_K512"] = dict(E0W=(r1, r2), E0=(r1 - z1, r2 - z2), max_dA=float(np.abs(A1 - A2).max()), max_dB=float(np.abs(B1 - B2).max()))
print(f"(4a) K=512 [eps,1], 24K vs 48K nodes: E0W {r1:.6f} vs {r2:.6f};  E0 {r1-z1:.6f} vs {r2-z2:.6f};  max|dA|={conv['weyl_K512']['max_dA']:.1e}  max|dB|={conv['weyl_K512']['max_dB']:.1e}")
check("quadrature: E0 at K=512 stable to 1e-6 relative under node doubling", abs((r1 - z1) / (r2 - z2) - 1) < 1e-6)
Aq, Bq = q_blocks(128, 200, eps); om1, U1, V1 = bogoliubov(Aq, Bq)
Aq2, Bq2 = q_blocks(128, 200, eps, nq=48 * 128); om2, U2, V2 = bogoliubov(Aq2, Bq2)
v1 = float((np.abs(V1) ** 2).sum()); v2 = float((np.abs(V2) ** 2).sum())
conv["angular_K128_j200"] = dict(V_HS2=(v1, v2), lowest=(float(om1[0]), float(om2[0])))
print(f"(4b) cap cost K=128 j=200, 24K vs 48K nodes: ||V||_HS^2 {v1:.8f} vs {v2:.8f};  lowest frequency {om1[0]:.6f} vs {om2[0]:.6f}")
check("quadrature: ||V_j||_HS^2 at K=128, j=200 stable to 1e-6 relative", abs(v1 / v2 - 1) < 1e-6)
sys.path.insert(0, ".")
from check_counting import run as count_run
fits = []
for K, J in [(48, 120), (64, 140), (96, 180)]:
    o = count_run(K=K, J=J, verbose=False)
    fits.append(dict(K=K, J=J, C_fit=o["C_fit"], ratio=o["C_fit"] / o["C_analytic"], E_max=o["E_max_valid"]))
    print(f"(4c) counting fit K={K:3d} J={J:3d}: window [1000, {o['E_max_valid']:.0f}]  C_fit/C_analytic = {fits[-1]['ratio']:.4f}")
conv["counting_fits"] = fits
# tolerance: 2.5% (finite-range effect of the E^2 and E terms; the spread over the three cutoff pairs is the diagnostic)
check("counting constant: fit within 2.5% of the analytic constant for every cutoff pair", all(abs(f["ratio"] - 1) < 0.025 for f in fits))
out["convergence"] = conv
json.dump(out, open("logs/revision.json", "w"), indent=1)
if FAIL:
    print("FAILED:", FAIL); raise SystemExit(1)
print("all revision checks passed")
