"""Six-panel summary figure built from the logs written by the check_*.py scripts."""
import json, math, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
L = lambda name: json.load(open(f"logs/{name}.json"))
G, W, D, S, C, An = L("gaussian"), L("weyl_normal"), L("closability"), L("singular"), L("counting"), L("angular")
eps = 0.1; c1, c2, c3 = "#1f4e79", "#b03a2e", "#5d6d7e"
plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9, "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 3, figsize=(13.2, 7.4))
a = ax[0, 0]; r = np.array([x["r"] for x in G["rows"]])
a.loglog(r, [x["gamma_formula"] for x in G["rows"]], "o-", color=c1, label=r"computed: $|\hat\gamma_r|$")
a.loglog(r, [x["lower_bound"] for x in G["rows"]], "s--", color=c2, label="proved lower bound (Lemma 4.2)")
a.set_xlabel("width $r$ of the test functions"); a.set_ylabel(r"$s_p\,|\hat\gamma_r|$"); a.set_title("A. Commutator of an admissible pair"); a.legend()
a.set_xticks(r); a.set_xticklabels([f"{x:g}" for x in r]); a.minorticks_off()
a = ax[0, 1]; rows = [x for x in W["weyl"] if x["b"] == 1.0]; K = np.array([x["K"] for x in rows])
a.loglog(K, [x["E0W"] for x in rows], "o", color=c1, label=r"computed: lowest eigenvalue $E_0^{W}$")
a.loglog(K, [x["lead"] for x in rows], "-", color=c3, label=r"proved leading term $\pi^2\ln(1/\epsilon)K^2/[2s_p(1-\epsilon)^2]$")
a.loglog(K, [x["Z"] - x["E0W"] for x in rows], "s", color=c2, label=r"computed: $Z_K-E_0^{W}$")
a.loglog(K, [x["PS_bound"] for x in rows], "--", color=c2, label="proved upper bound on $Z_K-E_0^{W}$")
a.set_xlabel("radial modes $K$"); a.set_ylabel(r"units of $1/s_p$"); a.set_title(r"B. Weyl-ordered focusing operator on $[\epsilon,1]$"); a.legend(loc="upper left"); a.set_ylim(3, 3e9)
a = ax[0, 2]; rows = [x for x in W["normal"] if x["b"] == 1.0]
a.loglog(K, [-x["lower_bound"] for x in rows], "--", color=c3, label=r"proved upper bound on $|E_0|$: $2\,\mathrm{Tr}\,BA^{-1}\bar B$")
a.loglog(K, [-x["E0"] for x in rows], "o-", color=c1, label=r"computed: $|E_0|$, $E_0<0$ lowest eigenvalue of $:\!\Xi_K\!:$")
a.loglog(K, [-x["takagi_state"] for x in rows], "s--", color=c2, label=r"computed trial state (lower bound on $|E_0|$)")
a.loglog(K, [-x["hs_bound"] for x in rows], "^--", color=c2, alpha=0.6, label=r"proved lower bound on $|E_0|$: $\|B\|_{\rm HS}^2/\lambda_{\max}(A)$")
a.set_xlabel("radial modes $K$"); a.set_ylabel(r"magnitude, units of $1/s_p$"); a.set_title("C. Normal ordering: size of the negative ground value"); a.legend()
a = ax[1, 0]; rows = D["1.0"]["rows"]; K = np.array([x["K"] for x in rows])
a.semilogx(K, [x["norm"] for x in rows], "o-", color=c3, label=r"computed: $\|\Psi_K\|$")
a.semilogx(K, [x["vac_dist"] for x in rows], "s-", color=c1, label=r"computed: $\|\beta_K-\beta_0\|/\|\beta_0\|$")
a.semilogx(K, [x["clock_min"] / (1 - eps) for x in rows], "^-", color=c2, label=r"computed, vacuum: $\min_t q[\Omega+t\Psi_K]\,/\,q[\Omega]$")
r1 = S["1.0"]; a.semilogx([x["K"] for x in r1], [x["q_min"] / x["q_e1"] for x in r1], "v-", color=c2, alpha=0.55, label=r"computed, one particle: $\min_\tau q[\chi_K]\,/\,q[e_1]$")
a.axhline(1, color="k", lw=0.6, ls=":"); a.set_ylim(-0.45, 1.05); a.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); a.set_xlabel("radial modes $K$"); a.set_title("D. Wick-ordered clock form near a vector ($s_p=1$)"); a.legend(loc="lower left")
a = ax[1, 1]; g = np.array(C["grid"]); N = np.array(C["N"])
a.plot(g, N / g**3 * 1e7, "o", ms=3, color=c1, label="computed spectrum"); a.axhline(C["C_analytic"] * 1e7, color=c2, ls="--", label=r"proved constant $(1-\epsilon^3)/(1152\pi^7)$")
a.set_xlabel(r"$E=s\nu$"); a.axhline(C["C_fit"] * 1e7, color=c3, ls=":", label=r"fitted $E^3$ coefficient")
a.set_ylabel(r"$N(E)/E^3\times10^7$"); a.set_title("E. One-particle count of the cap cost"); a.legend()
a = ax[1, 2]; mk = {8: "o", 32: "s", 128: "^"}
for Kc in (8, 32, 128):
    rr = [x for x in An["multi_mode"] if x["K"] == Kc]
    a.loglog([x["j"] for x in rr], [x["V_HS2"] for x in rr], mk[Kc] + "-", color=c1, alpha=0.4 + 0.2 * list(mk).index(Kc), label=rf"computed $\|V_j\|_{{\rm HS}}^2$, $K={Kc}$")
rr = [x for x in An["multi_mode"] if x["K"] == 128]
a.loglog([x["j"] for x in rr], [-x["E0_over_t2"] / 100 for x in rr], "d--", color=c2, label=r"computed $|E_{0,j}|/(100\,t_j^2)$, $K=128$")
a.set_xlabel("degree $j$ of the tensor harmonic"); a.set_title("F. Cap cost per harmonic, Fock representation"); a.legend()
plt.tight_layout(); plt.savefig("figure.pdf"); plt.savefig("figure.png", dpi=160); print("figure written")
