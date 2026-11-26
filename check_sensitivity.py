"""Dependence of the main constants on the cap position eps (s_p = 1; every kernel scales as 1/s_p).
Columns: Weyl ratio E0W/(c K^2) at K = 256 on [eps,1]; slope of the normal-ordered ground value
s_p (E0(512)-E0(256))/256; Im of the integrated pair kernel at K = 512 against -pi/(4 eps);
single-mode angular limit e_j/t_j^2 (n0 = 1); smallest K at which the vacuum leaves the form domain
of exp(:Xi_K:) for s_p = 100; fitted against analytic counting constant (eps = 0.05, 0.2 only)."""
import json, math, numpy as np
from modes import blocks, weyl_ground, weyl_lead, gauss, f_modes, bogoliubov
from qcost import q_blocks
import check_counting
out = []
for eps in [0.05, 0.1, 0.2, 0.4]:
    E = {}
    for K in [256, 512]:
        A, B = blocks(K, eps, eps, 1.0); EW, _ = weyl_ground(A, B); E[K] = (EW, EW - 0.5 * float(np.real(np.trace(A))))
    ratio = E[256][0] / (weyl_lead(eps, eps, 1.0) * 256**2); slope = (E[512][1] - E[256][1]) / 256
    w, wq = gauss(eps, 1.0, 12288); f = f_modes([512], w, eps)[0]; pk = float(np.imag(np.sum(wq * (1 - w) * f * f) / 512))
    A2, B2 = q_blocks(1, 2, eps); A3, B3 = q_blocks(1, 3, eps); b1 = abs(B3[0, 0] - B2[0, 0]) / 3; a1 = float(np.real(A3[0, 0] - A2[0, 0])) / 3
    ang = 0.5 * (math.sqrt(a1**2 - 4 * b1**2) - a1)
    K0 = None
    for K in range(1, 65):
        A, B = blocks(K, eps, eps, 1.0, 100.0); om, U, V = bogoliubov(A, B); Em = np.exp(om / 2)
        if np.linalg.norm((Em[:, None] * np.linalg.solve(U, V.conj())) * Em[None, :], 2) >= 1: K0 = K; break
    row = dict(eps=eps, weyl_lead=weyl_lead(eps, eps, 1.0), weyl_ratio=ratio, normal_slope=slope, pair_kernel=pk, pair_limit=-math.pi / (4 * eps), angular_limit=ang, K0_sp100=K0)
    if eps in (0.05, 0.2):
        c = check_counting.run(K=64, J=140, verbose=False, eps=eps); row.update(C_fit=c["C_fit"], C_analytic=c["C_analytic"])
    out.append(row)
    print(f"eps={eps:4.2f}: Weyl coefficient {row['weyl_lead']:8.3f}, ratio at K=256 {ratio:.4f};  normal-ordered slope {slope:9.3f};  Im Bbar_KK {pk:9.4f} (limit {row['pair_limit']:9.4f});  "
          f"angular e_j/t_j^2 -> {ang:8.4f};  K0(s_p=100) = {K0}" + (f";  C fit/analytic = {row['C_fit']/row['C_analytic']:.4f}" if 'C_fit' in row else ""), flush=True)
json.dump(out, open("logs/sensitivity.json", "w"), indent=1)
