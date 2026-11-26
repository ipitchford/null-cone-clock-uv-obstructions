# Ultraviolet obstructions to gravitational clocks in null-cone quantum gravity

Anonymous, 26 November 2026

## Abstract

Chandrasekaran (2026) proposes a quantisation of vacuum gravity on intersecting null cones in which a gravitational clock selects a finite-dimensional Hilbert space for a causal diamond. The clock is the affine time needed to reach a prescribed corner area, $`u=\int_\epsilon^1e^{\Xi(v)}\,dv`$, where the focusing integral $`\Xi`$ is quadratic in the shear; the diamond space is a spectral subspace of this clock, and its dimension is bounded with the help of a quadratic cost of radiation in the cap. Both constructions need the clock and the cost to be operators. We test this in the linearised radiative sector about a round cone, where the reduced phase space on each null generator is a chiral boson on an interval. We quantise it in a natural Fock realisation compatible with the source’s local ultraviolet behaviour: the variance of its Gaussian and the positive-frequency structure of its shear two-point function. The source allows other Gaussian widths, and we do not show that its representation is this one.

**Results independent of the realisation.** (A) Every Gaussian measure obeying the uncertainty relation, in particular the Wigner measure of every quasi-free state, gives probability one to shear configurations on which $`\Xi`$ is infinite on every subinterval. (B) Without a regulator the Weyl-ordered focusing form is $`+\infty`$ on every state in which the smeared focusing fields have second moments. These come from the canonical commutator at short distance.

**Central result, and results in the Fock realisation.** (D) The Wick-ordered clock, which is positive and has the classical vacuum reading, is a quadratic form that is not closable, and every closable form below it is zero. (B, continued) With $`K`$ radial modes the lowest eigenvalue of the Weyl-ordered focusing operator on $`[a,b]`$ is $`\frac{\pi^2\ln(b/a)}{2s_p(1-\epsilon)^2}K^2(1+O(K^{-1/4}))`$. (C) The lowest eigenvalue of the normal-ordered focusing operator on the whole generator lies between $`-C_1K-C_2\ln K`$ and $`-c\,K`$; the normal-ordered form is not an operator on finite-particle vectors, and for large $`K`$ no finite-particle vector lies in the form domain of the exponential of the total focusing operator. Each of the three natural orderings therefore fails to give a clock with the domain and properties the construction uses. (E, F; these depend only on the classical cost and the symplectic form) The one-particle counting function of the cap cost is $`N(E)=(1-\epsilon^3)E^3/(1152\,\pi^7)+O(E^{5/2})`$, and the number of occupation-number configurations of cost at most $`Q_*`$ obeys $`\log D=\frac43[(1-\epsilon^3)/(5760\,\pi^3)]^{1/4}(sQ_*)^{3/4}(1+o(1))`$. (G) Summed over tensor harmonics, the normal-ordered cap cost is unbounded below on Fock space, by at least a multiple of $`J^4`$ at angular cutoff $`J`$; at every sufficiently large fixed radial cutoff the transformation that diagonalises it is not unitarily implementable; with all radial modes this is open.

Four mechanisms are separated: local roughness (A, B), the sharp ends of the focusing window (C, D), the pinned cap amplitude, which leaves a domain obstruction even for smooth windows, and angular proliferation (G). The results do not show that the non-linear construction fails; they show what any completion has to repair.

# 1. Introduction

A recent proposal by Chandrasekaran (2026) quantises vacuum general relativity on a pair of intersecting null cones and uses a *gravitational clock*, the affine time that light needs to reach a prescribed corner area, to cut out a finite-dimensional Hilbert space for a causal diamond. If the construction works it gives a microscopic account of the entropy of a diamond, which is why it matters. Its key steps are spectral: the diamond space is a spectral subspace of the clock, and its dimension is bounded by counting quanta of a quadratic cost. Spectral statements need self-adjoint operators. The clock, however, is the exponential of the square of a quantum field integrated over an interval with sharp ends, and expressions of that kind are where ultraviolet problems usually appear. This paper asks, in the one sector where everything can be computed exactly, whether the clock and the cost are operators, and if not, why not.

## 1.1 The construction under study

Chandrasekaran (2026, arXiv:2611.34924v1; below “the source”, with its equations cited as (S n)) solves the constraints of vacuum general relativity on a pair of intersecting null cones and quantises the reduced phase space. The geometry is a causal diamond. Each generator of the past-directed cone runs from a small cap at $`v=\epsilon`$ to the corner $`S`$ at $`v=1`$, where $`v`$ is the area radius divided by its corner value. Four ingredients of the source matter here.

*The focusing integral.* Integrating the Raychaudhuri equation along a generator (S 3.25) gives the expansion in terms of the shear, (S 3.26b,c):
``` math
\begin{equation}
\tag{1}
\partial_u\varrho=p_{\epsilon,y}\,e^{-\Xi_y(v)},\qquad
\Xi_y(v)=\frac14\int_\epsilon^v s\,\big[(\partial_sz^1)^2+e^{2z^1}(\partial_sz^2)^2\big]\,ds .
\end{equation}
```
Here $`z^1,z^2`$ are the two components of the conformal metric in the coordinates of (S 4.21a), in which the target-space metric is $`\mathrm{diag}(1,e^{2z^1})`$. The integral $`\Xi_y\ge0`$ measures how much shear has crossed the generator labelled by the angle $`y`$.

*The clock.* The affine time needed to travel from the cap to the corner is (S 3.26d), (S 3.27)
``` math
\begin{equation}
\tag{2}
u_*(y)\;\propto\;\varrho_S(y)\int_\epsilon^1e^{\Xi_y(v)}\,dv ,
\end{equation}
```
and the clock $`\bar u_*`$ is its average over angles (S 3.28). Shear focuses the generators and so delays the clock: $`\bar u_*`$ is smallest, equal to $`1-\epsilon`$ in units of $`\varrho_S`$, when there is no shear.

*The diamond Hilbert space.* After quantisation in a Gaussian Fock representation at fixed corner area (S 4.7), (S 4.10), the source defines the clock operator by (S 4.26), with $`\widehat\Xi`$ Weyl-ordered as in (S 4.22), defines it through the closed quadratic form (S 4.27), and argues in its Appendix C.2 that this form is finite on a dense set, as a self-adjoint clock requires. The Hilbert space of a diamond of size $`\ell`$ is then the range of the spectral projection (S 5.2),
``` math
\begin{equation}
\tag{3}
P_{\mathscr D}=\mathbf 1_{[0,\ell]}(\widehat{\bar u}_*) .
\end{equation}
```

*The cap cost.* To argue that this space is finite-dimensional (S 5.36)–(S 5.39), the source bounds a second quantity, a quadratic cost $`Q[h]`$ of radiation in the cap region (S D.40), and counts graviton occupation numbers with total cost at most $`Q_*`$ (S D.46). It then derives an entropy (S 5.65). A footnote to its Section 5.1 describes one step of that argument as a heuristic.

*Which Gaussian.* The source’s Gaussian (S 4.7) has centres and widths $`\Delta q_j>0`$ that are free parameters; its perturbative statements use the widths $`(\Delta q_k)^2=1/(2sk)`$ (S 4.32), and its Appendix D.2 fixes the positive-frequency structure of the shear two-point function locally. It refers to radial sine modes but leaves the complex structure, and hence the vacuum, on the segment between cap and corner open. We therefore work in a *natural linearised realisation compatible with the source’s local ultraviolet behaviour*: the Fock representation built on the Fourier modes of that segment, with the variance of (S 4.32) and the local positive-frequency structure of Appendix D.2 (Section 2). We do not prove that this is the source’s representation. Theorem A (for Gaussian measures obeying the uncertainty relation) and the regulator-free part of Theorem B (for states whose smeared focusing fields have second moments) do not depend on this choice; Theorems C, D and G, and the constants in Theorem B, are statements about this realisation.

## 1.2 The question

Everything downstream of (3) needs $`\widehat{\bar u}_*`$ to be a self-adjoint operator, because a spectral projection is defined only for such an operator. The square of a field at a point is not an operator, and smearing it with a discontinuous function does not always cure this. The first question is therefore concrete:

> *In the sector where the theory is a free field, is the clock (2) an operator, for any of the natural orderings?*

The three natural prescriptions (Weyl, normal and Wick ordering) each fail to provide the required clock with the specified domain and physical properties, and they fail for different reasons, which can be stated as theorems. The second question is the same one for the cap cost summed over all angular harmonics. In the Fock realisation the normal-ordered cost is unbounded below, and at every fixed radial cutoff the state that the count refers to is not a Fock vector. A free-field sector is the right place to ask, because at the classical level the short-distance brackets of the full theory have the same leading singularity (Section 8).

## 1.3 What was known

*Normal ordering on null surfaces.* Freidel and Kirklin (2026) define composite radiative observables on a null ray segment by normal ordering with respect to the vacuum selected by a dressing time (covariant normal ordering), and leave the divergence of the central charge of a full null surface to later work. If their dressing time is identified with the background parameter and their vacuum with the Fock vacuum of Section 2, their prescription applied to $`e^{\Xi}`$ is the Wick-ordered exponential studied in Theorem D; we have not shown that this identification holds. Ciambelli, Freidel and Leigh (2024) found that the total central charge of the conformal field theories on the null rays diverges because there are infinitely many rays, and proposed a discrete spectrum of the area element; Wieland (2025) constructs a Fock representation for radiative data on a light cone; Ciambelli and Klinger (2026) quantise gravity on two intersecting null hypersurfaces with a Weyl algebra in the bulk and the Raychaudhuri equation imposed through a crossed product, without a clock operator.

*Vacuum fluctuations and focusing.* Bak, Parikh, Sarkar and Setti (2024) showed in linearised quantum gravity that vacuum fluctuations add a term to the null Raychaudhuri equation with the same sign as the classical terms. Theorems A and B are the corresponding statements for the integrated focusing in the source’s clock, with an explicit rate.

*Quantum energy inequalities and Wick powers.* For a two-dimensional conformal field theory the stress tensor smeared with $`g^2`$, $`g`$ smooth, is bounded below by $`-\frac{c}{12\pi}\|g'\|_2^2`$ (Fewster & Hollands, 2005); for a chiral boson this is a bound on the normal-ordered square of the current, which is the structure of $`:\!y^2\!:`$ here, and the source’s (S D.28) has this form. The bound degenerates as $`g`$ approaches an indicator function, and for the null-contracted stress tensor averaged along a null geodesic in four dimensions no bound of this kind exists (Fewster & Roman, 2003). In the framework of Hollands and Wald (2001, 2002), Wick powers are operator-valued distributions smeared with smooth test functions; the clock smears with indicator functions and then exponentiates.

*Quadratic Hamiltonians.* A quadratic expression $`a^\dagger Aa+(Baa+\text{h.c.})`$ is diagonalised by a Bogoliubov transformation that is unitarily implementable on Fock space if and only if its off-diagonal block is Hilbert–Schmidt (Shale, 1962, Theorem 4.1; see also Nam, Napiórkowski & Solovej, 2016, eq. (14)); conditions for a bounded-below realisation and explicit bounds on the transformation are given by Bruneau and Dereziński (2007), Nam, Napiórkowski and Solovej (2016) and Dereziński (2017), and Lill (2025) implements transformations that violate Shale’s condition on extensions of Fock space. The closest prior work is Helfer’s. Helfer (1996) showed that for linear fields in curved space-time the normal-ordered Hamiltonians of generic evolutions are quadratic forms on a dense domain but not operators on any domain containing the vacuum, are unbounded below, and generate evolutions that are not unitarily implementable. Helfer (1999) showed for classically positive Hamiltonians that the ground value of the normal-ordered Hamiltonian is minus a trace of the kind in (17) (his Theorem 3), that its finiteness implies implementability (Theorem 4), and gave lower bounds of the form $`-\operatorname{Tr}(CB^{-1}C)`$ (Theorem 5), which is the form of the lower bound in Theorem C(i). Torre and Varadarajan (1999) proved that evolution between generic Cauchy surfaces of a free field in flat space-time of dimension greater than two is not unitarily implementable on Fock space. Theorems C and G are instances of these phenomena in the source’s setting, with explicit rates; Proposition 6.2 is a case in which no finite-particle vector lies in the domain of the exponential of a quadratic expression (Nielsen & Rask, 2000, give the positive counterpart for small coefficients).

## 1.4 What is new, and the status of each result

The central new result is Theorem D: the Wick-ordered clock, the most favourable of the three orderings, is a positive form with the classical vacuum reading that nevertheless determines no operator. More broadly, what is new is the application of these mechanisms to the clock and the cost of the source, the explicit constants and rates, the complete singularity of the Wick-ordered clock (Theorem D), the separation of four mechanisms, and the counting results (Theorems E, F). Table 1 lists every result with its status. “Proved” means that a complete proof is given here from the stated model. “Conditional” means proved from a named hypothesis that is not itself established. “Numerical” means supported by computation only; the code and logs accompany the paper (Appendix D).

<div class="center">

|  | Statement | Status | Where |
|:---|:---|:---|:---|
| A | Every Gaussian measure obeying the uncertainty relation is carried by configurations with $`\Xi=\infty`$ on every interval | proved, any realisation | §4 |
| B | Without a regulator the Weyl-ordered form is $`+\infty`$ on every state with second moments | proved, any realisation | §5 |
|  | Sharp $`K^2`$ law; the clock leaves every window; concentration at fixed resolution; the limit $`K^2/s_p\to\lambda`$ | proved, Fock realisation | §5, §10.2 |
| C | $`-C_1K-C_2\ln K\le E_0(K)\le-cK`$ on $`[\epsilon,1]`$ ($`\le-cK`$ on every subinterval); the form is not an operator on $`\mathcal D`$; no finite-particle vector in the form domain of $`e^{\widehat\Xi_K(1)}`$ for large $`K`$; no constant counterterm; no cutoff-independent polynomial cap counterterm | proved, Fock realisation | §6 |
|  | slope $`E_0\approx-1.22\,K/s_p`$; threshold $`K_0\approx0.04\,s_p`$ (at $`\epsilon=0.1`$) | numerical | §6 |
|  | Smooth windows: the pair kernel is still not Hilbert–Schmidt (pinned cap amplitude) | proved, Fock realisation | §6.6 |
| **D** | **Wick ordering: the clock form is not closable, and every closable form below it is zero (central result)** | proved, Fock realisation | §7 |
|  | Extension of B beyond linearisation | conditional on (H) | §8 |
| E | Weyl law for the cap cost, $`O(E^{5/2})`$ remainder; with a clock window, $`O(E^{8/3})`$ | proved | §9, App. B |
| F | $`\log D(E)\sim\frac43[(1-\epsilon^3)/(5760\pi^3)]^{1/4}E^{3/4}`$, two-sided | proved | §9 |
| G | Cap cost over all harmonics: unbounded below on Fock space ($`\le-cJ^4`$); not implementable at each fixed radial cutoff; finite-particle vectors have divergent ground-subtracted cost | proved, Fock realisation | §9.5 |
|  | non-implementability with all radial modes | numerical; open | §9.5 |
|  | The state $`\omega_Q`$ in which the count of F is a count of eigenvalues exists | proved | §9.5 |
|  | One-particle costs of the linearised clock excess accumulate at zero | proved | §9.8 |
|  | Number of distinct area eigenvalues | conditional | §12 |

</div>

**Table 1.** Results and status.

## 1.5 Roadmap

Section 2 sets up the model: the commutator derived from the source’s symplectic form, the modes, the focusing field and the three orderings. Section 3 states the kernel estimates on which Theorems B–D rest. Sections 4–7 take the orderings in turn: Theorem A (Gaussian states), Theorem B (Weyl), Theorem C (normal) and Theorem D (Wick), the last being the central result. Section 8 states what survives beyond linearisation under a hypothesis. Section 9 treats the cap cost (Theorems E–G). Section 10 records scales and the order of limits, Section 11 compares claim by claim with the source, Section 12 makes two remarks on the area spectrum, and Section 13 lists open problems. Every proof is preceded by an *Idea of the proof*; boxes state what each section assumes and delivers. Figure 1 shows the dependencies.

> §2 (model) is used in §3 (kernel estimates) and in Theorems A, B, E, F and G. §3 is used in Theorems B, C and D. Theorem A is used in Theorem B. Theorems A and B are used in §8. Theorems A to G are used in §11.

**Figure 1.** Logical dependencies. An arrow means “is used in”. Theorems A–D are independent of one another except that the commutator estimate of Theorem A is reused for the regulator-free part of Theorem B. The results of Section 9 use only the model of Section 2 (arrow omitted).

# 2. The model

> **This section delivers:** the field $`x`$ on one generator; its commutator (7), derived from the source’s symplectic form, and the precise sense in which it holds; the mode expansion; the focusing field $`y`$, the test functions against which it is an operator, and its kernels $`A`$ and $`B`$; the three orderings. **Standing assumptions**, and the relation of the model to the full theory, are in §2.5.

## 2.1 From the source’s symplectic form to a commutator

The source’s symplectic form on the cone, (S 3.42b,c), contains the radiative term $`\int_S\boldsymbol\epsilon_0\,\mathscr K(y)\,\delta\alpha`$ with $`\mathscr K(y)=\varrho_S(y)^2/(8\pi G_N)`$ and $`\alpha=\tfrac14\int v^2(\partial_v\bar q)^{AB}\delta\bar q_{AB}\,dv`$. In the coordinates $`z^\alpha`$ of (S 4.21), $`(\partial_v\bar q)^{AB}\delta\bar q_{AB}=2\,\mathsf g_{\alpha\beta}\,\partial_vz^\alpha\,\delta z^\beta`$, so the radiative part of the symplectic form is
``` math
\begin{equation}
\tag{4}
\sigma_{\rm rad}=\frac{1}{16\pi G_N}\int_S\boldsymbol\epsilon_0\,\varrho_S(y)^2\int v^2\,\mathsf g_{\alpha\beta}\,\nabla_v(\delta z)^\alpha\wedge(\delta z)^\beta\,dv ,
\end{equation}
```
which is the last term of (S A.14). (We write $`\sigma`$ for the symplectic form, which the source calls $`\Omega`$, and keep $`\Omega`$ for the Fock vacuum.)

*Linearisation.* Expand about the round cone, $`z^\alpha=0`$ and $`\varrho_S`$ constant. To quadratic order $`\mathsf g_{\alpha\beta}=\delta_{\alpha\beta}`$ and $`\nabla_v=\partial_v`$, the two polarisations decouple, and each contributes equally to $`\Xi`$ in (1). Take one polarisation, write $`z`$ for it, and restrict to the segment $`\epsilon\le v\le1`$ between the cap and the corner. Define
``` math
\begin{equation}
\tag{5}
x(w)=w\,z(w),\qquad \epsilon\le w\le 1 .
\end{equation}
```
Since $`\delta z\wedge\delta z=0`$ at a point, $`v^2\,\partial_v\delta z\wedge\delta z=\partial_v\delta x\wedge\delta x`$. The data on the initial slice and at the corner are held fixed, as in the source’s discussion preceding (S D.42), so that
``` math
\begin{equation}
\tag{6}
x(\epsilon)=x(1)=0 .
\end{equation}
```

*Angular normalisation.* For a *pixel* $`P\subset S`$ of solid angle $`4\pi/N`$ on which the data are constant, (4) becomes $`\sigma=\kappa\int_\epsilon^1\partial_w\delta x\wedge\delta x\,dw`$ with
``` math
\kappa_{\rm pixel}=\frac{\varrho_S^2}{16\pi G_N}\cdot\frac{4\pi}{N}=\frac{\hbar}{4\pi}\,s_p,\qquad s_p=\frac sN,\qquad s=\frac{\mathscr A}{4G_N\hbar},
```
using $`\mathscr A=4\pi\varrho_S^2`$. Sections 3–7 use this normalisation. For angular harmonics the coefficient depends on how the harmonics are normalised; this is settled in Section 9.1, where it matters.

*The bracket, and what it is a bracket of.* The phase space is the space $`H^1_0(\epsilon,1)`$ of real functions satisfying (6), with $`\sigma(\delta_1,\delta_2)=2\kappa\int\delta_1x'\,\delta_2x\,dw`$ after an integration by parts. This form is non-degenerate only in the weak sense: $`\sigma(\delta_1,\cdot)=0`$ forces $`\delta_1x=0`$, but not every linear functional is of the form $`\sigma(X,\cdot)`$. A linear observable $`x(f)=\int fx\,dw`$ has a Hamiltonian vector field $`X_f\in H^1_0`$, defined by $`\sigma(X_f,\cdot)=x(f)`$, exactly when $`2\kappa X_f'=f`$ has a solution vanishing at both ends, that is when
``` math
\int_\epsilon^1f\,dw=0 .
```
For two such observables $`\{x(f),x(g)\}=\sigma(X_f,X_g)=\frac1{4\kappa}\iint f(w)\,\operatorname{sgn}(w-w')\,g(w')\,dw\,dw'`$. The kernel $`\operatorname{sgn}(w-w')/(4\kappa)`$ is determined only up to the addition of $`a(w)+b(w')`$, which does not change the bracket of mean-zero $`f,g`$. Quantisation multiplies by $`i\hbar`$, and $`\hbar/(4\kappa_{\rm pixel})=\pi/s_p`$:
``` math
\begin{equation}
\tag{7}
[x(f),x(g)]=\frac{i\pi}{s_p}\iint f(w)\,\operatorname{sgn}(w-w')\,g(w')\,dw\,dw'\qquad\Big(\int f=\int g=0\Big),
\end{equation}
```
which we abbreviate as $`[x(w),x(w')]=\frac{i\pi}{s_p}\operatorname{sgn}(w-w')`$. The overall sign depends on the convention that relates a symplectic form to a bracket. Reversing it exchanges creation and annihilation operators and replaces the kernels $`A,B`$ below by their complex conjugates; no statement in this paper changes.

## 2.2 Modes, and which smeared fields are operators

Let
``` math
\alpha=\frac{2\pi}{1-\epsilon},\qquad\theta_n(w)=\alpha n(w-\epsilon),\qquad\varphi_n(w)=e^{i\theta_n(w)}-1 .
```
The functions $`\varphi_n`$, $`n\in\mathbb Z\setminus\{0\}`$, vanish at $`w=\epsilon`$ and $`w=1`$, and every function in $`H^1_0(\epsilon,1)`$ is the sum of a series in them that converges in $`H^1`$. Expand
``` math
\begin{equation}
\tag{8}
x(w)=\sum_{n\ge1}\big(c_n\varphi_n(w)+c_n^\dagger\overline{\varphi_n(w)}\big),\qquad[c_n,c_m^\dagger]=\frac{\delta_{nm}}{s_p\,n},\qquad[c_n,c_m]=0 .
\end{equation}
```
We write $`c_n=a_n/\sqrt{s_pn}`$ with $`[a_n,a_m^\dagger]=\delta_{nm}`$. The *positive-frequency convention* is that $`a_n`$, $`n\ge1`$, annihilate the vacuum $`\Omega`$; Fock space is built on $`\Omega`$; $`e_n`$ denotes the one-particle vector $`a_n^\dagger\Omega`$, and $`\mathcal D`$ is the dense subspace of finite linear combinations of vectors $`a_{n_1}^\dagger\cdots a_{n_k}^\dagger\Omega`$. This is the *Fock realisation* used throughout. It is compatible with the source’s local ultraviolet behaviour: the variance of the real quadrature of the scaled coefficient $`c_k`$ is the source’s choice $`(\Delta q_k)^2=1/(2sk)`$ (S 4.32) up to the angular normalisation, and the vacuum two-point function of $`x'`$ has the positive-frequency short-distance singularity of the source’s Appendix D.2. It is not the only such realisation: the source’s (S 4.7) allows arbitrary widths $`\Delta q_j>0`$, and it does not fix the mode basis on $`[\epsilon,1]`$. Which results depend on this choice is stated with each theorem.

It is convenient to write $`x=\chi-\chi(\epsilon)`$, where $`\chi(w)=\sum_n(c_ne^{i\theta_n(w)}+\text{h.c.})`$ is the periodic chiral field and $`\chi(\epsilon)=\sum_n(c_n+c_n^\dagger)`$ its value at the cap. The Dirichlet condition pins the field to its value at the cap, and that value fluctuates without bound:

<div id="lem:comm" class="lemma">

**Lemma 2.1** (The field as an operator). *(a) Let $`f\in L^2(\epsilon,1)`$ be real with $`\int f=0`$, and $`\hat f_n=\int f\varphi_n\,dw=\int fe^{i\theta_n}dw`$. Then $`\sum_n|\hat f_n|^2\le(1-\epsilon)\|f\|^2`$, the sum $`x(f)=\sum_n(c_n\hat f_n+c_n^\dagger\overline{\hat f_n})`$ is a symmetric operator on $`\mathcal D`$, and (7) holds. (b) For $`w,w'\in(\epsilon,1)`$ the mode sum for $`[x(w),x(w')]`$ converges to $`\frac{i\pi}{s_p}\operatorname{sgn}(w-w')`$. (c) If $`m=\int f\ne0`$, then with $`K`$ modes $`\|x_K(f)\Omega\|^2=\sum_{n\le K}|\int f\varphi_n|^2/(s_pn)=m^2\ln K/s_p+O(1)`$. Thus $`x(f)`$ is then a quadratic form on $`\mathcal D`$ but not an operator; its divergent part is $`-m\,\chi(\epsilon)`$.*

</div>

<div class="proof">

*Proof.* (a) The exponentials $`e^{i\theta_n}`$ are orthogonal on $`(\epsilon,1)`$ with squared norm $`1-\epsilon`$, which gives Bessel’s inequality; hence $`\sum|\hat f_n|^2/n<\infty`$ and $`x(f)\Omega`$ is a vector. $`[x(f),x(g)]=\frac{2i}{s_p}\sum_n\frac1n\,\mathrm{Im}(\hat f_n\overline{\hat g_n})=\frac{2i}{s_p}\iint f(w)g(w')\sum_n\frac{\sin n(\tau-\tau')}{n}`$ with $`\tau=\alpha(w-\epsilon)`$. Since $`\sum_{n\ge1}\sin(nu)/n=\frac\pi2\operatorname{sgn}(u)-\frac u2`$ for $`|u|<2\pi`$, and $`\iint fg\,(\tau-\tau')=0`$ for mean-zero $`f,g`$, the result is (7). (b) $`\mathrm{Im}[\varphi_n(w)\overline{\varphi_n(w')}]=\sin n(\tau-\tau')-\sin n\tau+\sin n\tau'`$ and the three series add to $`\frac\pi2\operatorname{sgn}(\tau-\tau')`$. (c) $`\int f\varphi_n=\hat f'_n-m`$ with $`\hat f'_n=\int fe^{i\theta_n}\in\ell^2`$, and $`\sum_{n\le K}|\hat f'_n-m|^2/n=m^2\sum_{n\le K}\frac1n+O(1)`$. ◻

</div>

## 2.3 The focusing field and its kernels

In terms of $`x`$, the linearised focusing integral for one polarisation on a subinterval $`[a,b]\subseteq[\epsilon,1]`$ is
``` math
\begin{equation}
\tag{9}
\Xi_{[a,b]}=\frac14\int_a^bw\,z'(w)^2\,dw=\int_a^by(w)^2\,dw,\qquad y=\frac{x'-x/w}{2\sqrt w}=\frac{\sqrt w}{2}\,z' ,
\end{equation}
```
and the clock of one generator, in units of $`\varrho_S`$, is
``` math
\begin{equation}
\tag{10}
u=\int_\epsilon^1e^{\,\Xi_{[\epsilon,v]}}\,dv ,\qquad u=1-\epsilon\ \text{ when } y\equiv0 .
\end{equation}
```
The field $`y`$ has the formal mode expansion $`y=\sum_{n\ge1}(c_nf_n+c_n^\dagger\overline{f_n})`$ with
``` math
\begin{equation}
\tag{11}
f_n(w)=\frac{i\alpha n\,e^{i\theta_n(w)}-\varphi_n(w)/w}{2\sqrt w}.
\end{equation}
```

*Admissible test functions.* For $`e\in C_c^\infty(\epsilon,1)`$ and $`E=e/(2\sqrt w)`$, $`\int ey\,dw=-\int(E'+E/w)\,x\,dw`$, and $`\int(E'+E/w)\,dw=\tfrac12\int e\,w^{-3/2}dw`$. By Lemma 2.1 the smeared focusing field $`\widehat y(e)`$ is an operator on $`\mathcal D`$ exactly when $`\int e\,w^{-3/2}dw=0`$. Such $`e`$ are precisely the functions
``` math
\begin{equation}
\tag{12}
e_\psi=\sqrt w\,\psi'-\frac{\psi}{\sqrt w},\qquad\psi\in C_c^\infty((\epsilon,1);\mathbb R),\qquad\text{for which}\qquad\widehat y(e_\psi)=\frac12\int\psi'\,x'\,dw .
\end{equation}
```
(Given $`e`$ with $`\int ew^{-3/2}=0`$, take $`\psi(w)=w\int_\epsilon^we\,s^{-3/2}ds`$. The formula for $`\widehat y(e_\psi)`$ follows from $`\int e_\psi y=\frac12\int(\psi'-\psi/w)(x'-x/w)`$ after one integration by parts.) We write $`\mathcal T_0`$ for this class. In terms of the periodic field, $`y=y_\chi+\chi(\epsilon)/(2w^{3/2})`$, where $`y_\chi`$ is built from $`\chi`$ as $`y`$ is from $`x`$: the focusing field is a well-behaved field plus the fixed profile $`w^{-3/2}/2`$ multiplied by the unbounded amplitude $`\chi(\epsilon)`$, and $`\mathcal T_0`$ consists of the test functions orthogonal to that profile.

*Kernels.* Inserting the mode expansion into (9) and collecting terms gives, for the first $`K`$ modes, an exact identity of quadratic forms on $`\mathcal D`$:
``` math
\begin{equation}
\tag{13}
\Xi_{K,[a,b]}=\sum_{n,m\le K}\Big[A_{mn}\,a_m^\dagger a_n+B_{nm}\,a_na_m+\overline{B_{nm}}\,a_m^\dagger a_n^\dagger\Big]+Z_K ,
\end{equation}
```
``` math
\begin{equation}
\tag{14}
A_{mn}=\frac{2}{s_p\sqrt{nm}}\int_a^bf_n\overline{f_m}\,dw,\qquad
B_{nm}=\frac{1}{s_p\sqrt{nm}}\int_a^bf_nf_m\,dw,\qquad
Z_K=\tfrac12\operatorname{Tr}A_K .
\end{equation}
```
The matrix $`A`$ is Hermitian and positive semi-definite; $`B`$ is complex symmetric; both depend on $`[a,b]`$, and we write $`A(v),B(v)`$ when $`[a,b]=[\epsilon,v]`$. The constant $`Z_K`$ arises when $`a_na_m^\dagger`$ is reordered. The pinned term is included in these kernels. For a vector $`c=(c_n)`$ of coefficients,
``` math
\begin{equation}
\tag{15}
\langle c,Ac\rangle=\frac{2}{s_p}\int_a^b|F_c|^2\,dw,\qquad F_c=\sum_n\frac{c_n}{\sqrt n}f_n .
\end{equation}
```
The classical quadratic form of (13) is $`\tfrac12\Phi^\dagger\mathcal M\Phi`$ with $`\Phi=(a,\bar a)`$ and
``` math
\begin{equation}
\tag{16}
\mathcal M=\begin{pmatrix}A&2\overline B\\2B&\overline A\end{pmatrix}\ \ge0,\qquad\eta=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.
\end{equation}
```
For finite $`K`$ the matrix $`\mathcal M`$ is strictly positive: $`\Xi_{[a,b]}=0`$ forces $`x=cw`$ on $`[a,b]`$, and a non-zero trigonometric polynomial minus a constant is not linear on an interval. By Williamson’s theorem (1936) there are matrices $`U,V`$ with $`U^\dagger U-V^\dagger V=1`$ and frequencies $`\omega_i>0`$ such that, with $`a=Ub+\overline Vb^\dagger`$,
``` math
\begin{equation}
\tag{17}
\sum A_{mn}a_m^\dagger a_n+\big(B_{nm}a_na_m+\text{h.c.}\big)=\sum_i\omega_i\,b_i^\dagger b_i+E_0,\qquad E_0=-\sum_i\omega_i\|v_i\|^2 ,
\end{equation}
```
where $`v_i`$ is the $`i`$-th column of $`V`$. The numbers $`\pm\omega_i`$ are the eigenvalues of $`\eta\mathcal M`$, and the columns $`(u_i,v_i)`$ of $`(U,V)`$ satisfy $`Au_i+2\overline Bv_i=\omega_iu_i`$ and $`2Bu_i+\overline Av_i=-\omega_iv_i`$. The formula for $`E_0`$ follows by taking the trace of $`A=U\omega U^\dagger+\overline V\omega V^{T}`$ and comparing with $`E_0=\frac12\sum\omega_i-\frac12\operatorname{Tr}A`$.

## 2.4 Three orderings, and what each defines at finite $`K`$

<div class="description">

Symmetric ordering of $`\Xi`$, then exponentiation. This is the source’s choice, see the text preceding (S 4.21) and (S 4.26). In (13) it keeps the constant: $`\widehat\Xi^{W}_K=\,:\!\Xi_K\!:+Z_K`$.

Drop $`Z_K`$, possibly add another constant $`r_K`$, then exponentiate: $`e^{:\Xi_K:+r_K}`$.

Normal-order the whole exponential. With $`X=\sum\overline{B_{nm}}\,a_m^\dagger a_n^\dagger`$ the pair-creation part of $`\Xi`$ and $`\Gamma(T)`$ the operator acting as $`T^{\otimes k}`$ on $`k`$-particle vectors,
``` math
\begin{equation}
\tag{18}
:\!e^{\Xi}\!:\;=e^{X}\,\Gamma(1+A)\,e^{X^\dagger}.
\end{equation}
```

</div>

With finitely many modes the first two are unambiguous: by (17), $`:\!\Xi_K\!:`$ is a self-adjoint operator on the Fock space of $`K`$ modes, bounded below, with pure point spectrum, and its exponential is the positive self-adjoint operator given by the spectral theorem. That operator is unbounded, and whether a given vector lies in its form domain is a real question (Proposition 6.2). Finitely many modes still means an infinite-dimensional Hilbert space; matrices of finite size appear only when the occupation numbers are truncated as well (Section 10). The Wick-ordered exponential (18) is a quadratic form on $`\mathcal D`$: between finite-particle vectors the series for $`e^{X^\dagger}`$ terminates. Two different questions should be kept apart. The first is whether the squeezed vector $`e^{X}\Omega`$ exists. With finitely many modes it does if and only if $`\|2B_K\|<1`$ (in one mode $`\|e^{\overline Ba^{\dagger2}}\Omega\|^2=(1-4|B|^2)^{-1/2}`$), and since $`\|B_K\|`$ grows linearly with $`K`$ (Lemma 3.1) this fails once $`K`$ is of order $`s_p`$; with infinitely many modes one needs in addition that $`B`$ be Hilbert–Schmidt. The second is whether the form (18) is the form of an operator on a given domain; this also involves the unbounded factor $`\Gamma(1+A)`$, and even when $`e^X\Omega`$ exists it is a separate condition. Theorem D answers the second question in the negative for the clock, without using the first.

## 2.5 Standing assumptions, and the relation to the full theory

1.  *Round corner sector.* The corner area density $`\varrho_S(y)`$ acts as a fixed positive number. In the source it is an operator, with only the total area fixed (S 4.24); whether its Hilbert space contains a sector on which $`\varrho_S(y)`$ is sharp is not established there. If $`\widehat\varrho_S(y)`$ is a positive operator strongly commuting with the radiative fields, and if on almost every positive spectral fibre the radiative fields are realised as in Section 2, with the same pinning and ordering, then the theorems hold on almost every such fibre with $`s_p`$ replaced by the fibre value. Commutation alone does not select this realisation on the fibres.

2.  *Linearisation* about $`z=0`$, one polarisation.

3.  *One angular degree of freedom at a time* (a pixel or a harmonic). Sums over angles appear only in Section 9.

*What the model is.* It is the Weyl algebra of the symplectic vector space obtained by linearising the radiative phase space at the round background, in the Fock representation (8). It is obtained by restricting classically and then quantising. We do not claim that it is an invariant subspace, or a subrepresentation, of a quantisation of the full phase space: quantisation and restriction need not commute, and the full theory has not been constructed. It is the setting in which the source makes its perturbative statements: the graviton-pair computation around (S 4.32), the shear two-point function of its Appendix D.2, and the cost functional and occupation-number count of its Appendix D.3 all refer to linearised perturbations of a round cone with fixed data. The Fock vacuum of (8) is a natural choice of Gaussian compatible with those statements (§2.2); the source’s construction leaves room for others, both in (S 4.7) and in the choice of a state extension in its Section 4.2. The source’s reduced bracket (S A.36) is a parallel propagator times $`\operatorname{sgn}(v-w)/(2\mathscr K vw)`$ plus a boundary kernel $`\mathsf k_\partial`$ fixed by the conditions at the cuts and corners. At $`z=0`$ the first term is (7), and $`\mathsf k_\partial`$ is the ambiguity $`a(w)+b(w')`$ noted above, fixed by (6). Section 8 discusses what can be said without (S2).

*Cutoffs.* Four cutoffs occur and are kept distinct: the radial mode cutoff $`K`$; the angular resolution ($`N`$ pixels, or harmonics of degree $`j\le J`$); a Fock occupation cutoff $`n_{\max}`$, used only in the illustrations of Section 10; and the cap position $`\epsilon`$, which is a parameter of the geometry and is not removed. The limits do not commute (Section 10.2).

<div class="center">

| Symbol | Meaning |
|:---|:---|
| $`s=\mathscr A/(4G_N\hbar)`$, $`s_p=s/N`$ | corner area in Planck units; share of one pixel |
| $`w,v\in[\epsilon,1]`$ | radial variable along a generator; cap at $`\epsilon`$, corner at $`1`$ |
| $`x=wz=\chi-\chi(\epsilon)`$ | chiral field, pinned at the cap |
| $`y=(x'-x/w)/(2\sqrt w)`$ | focusing field, $`\Xi_{[a,b]}=\int_a^by^2`$ |
| $`\mathcal T_0`$; $`e_\psi`$ | admissible test functions for $`y`$, eq. (12) |
| $`\alpha=2\pi/(1-\epsilon)`$; $`\theta_n=\alpha n(w-\epsilon)`$ | fundamental frequency; phase of mode $`n`$ |
| $`A`$, $`B`$, $`Z_K`$, $`\mathcal M`$, $`\eta`$ | kernels of $`\Xi`$, eqs. (14), (16) |
| $`U,V,\omega_i`$ | Bogoliubov matrices and frequencies, eq. (17) |
| $`D`$ | the operator $`De_n=ne_n`$ on one-particle vectors |
| $`\Omega`$, $`\mathcal D`$ | Fock vacuum; finite-particle, finite-mode vectors |
| $`\|\cdot\|_1`$, $`\|\cdot\|_{\mathrm{HS}}`$, $`\|\cdot\|`$ | trace norm; Hilbert–Schmidt norm; operator norm |
| $`E_0^W`$, $`E_0`$ | lowest eigenvalue of the Weyl-ordered, normal-ordered $`\Xi_K`$ |
| $`\beta_0=-i\alpha/(4s_p\epsilon)`$ | strength of the cap pair kernel, eq. (19) |

</div>

**Table 2.** Notation.

# 3. Kernel estimates

> **This section delivers** five estimates on the kernels $`A`$ and $`B`$, with explicit constants. They are the only analytic input to Theorems B, C and D. Proofs are by integration by parts and are given in Appendix A.

<div id="lem:B" class="lemma">

**Lemma 3.1** (Pair kernel). *For $`\epsilon\le a<b\le1`$ and all $`n,m\ge1`$,
``` math
B_{nm}[a,b]=\frac{i\alpha}{4s_p}\,\frac{\sqrt{nm}}{n+m}\left[\frac{e^{i\alpha(n+m)(b-\epsilon)}}{b}-\frac{e^{i\alpha(n+m)(a-\epsilon)}}{a}\right]+\frac{E_{nm}}{s_p\sqrt{nm}},\qquad|E_{nm}|\le\frac{17}{8a^2}.
```
Consequently $`|B_{nm}[a,b]|\le b_*/s_p`$ with $`b_*=\alpha/(4a)+17/(8a^2)`$.*

</div>

The first term does not decay as $`n,m\to\infty`$ along rays: it is homogeneous of degree zero in $`(n,m)`$. This is the root of Theorems C and D. It comes from the two ends of the interval only. For $`[a,b]=[\epsilon,v]`$ the lower limit contributes a term independent of $`v`$,
``` math
\begin{equation}
\tag{19}
B_{nm}(v)=\beta_0\,\frac{\sqrt{nm}}{n+m}+\frac{i\alpha}{4s_pv}\frac{\sqrt{nm}}{n+m}\,e^{i\alpha(n+m)(v-\epsilon)}+\frac{E_{nm}}{s_p\sqrt{nm}},\qquad\beta_0=-\frac{i\alpha}{4s_p\epsilon},
\end{equation}
```
which we call the *cap pair kernel*.

<div id="lem:Z" class="lemma">

**Lemma 3.2** (Diagonal and Weyl constant). *For $`\epsilon\le a<b\le1`$, $`A_{nn}[a,b]=\dfrac{\alpha^2\ln(b/a)}{2s_p}\,n+\dfrac{2E'_n}{s_pn}`$ with $`|E'_n|\le\dfrac{3}{2a^2}`$, and therefore
``` math
Z_K[a,b]=\frac{\pi^2\ln(b/a)}{2s_p(1-\epsilon)^2}\,K(K+1)+\rho_K,\qquad|\rho_K|\le\frac{3(1+\ln K)}{2a^2s_p}.
```*

</div>

<div id="lem:AD" class="lemma">

**Lemma 3.3** (Upper operator bound). *For every $`v\in[\epsilon,1]`$ and every finite vector $`c`$, $`\langle c,A(v)c\rangle\le C_A\langle c,Dc\rangle`$, where
``` math
C_A=\frac{1-\epsilon}{\epsilon\,s_p}\Big[\alpha^2+\frac{2}{\epsilon^2}\Big(1+\frac{\pi^2}{6}\Big)\Big].
```
The same bound holds for $`A[a,b]`$ on any subinterval, since $`A[a,b]\le A[\epsilon,1]`$.*

</div>

<div id="lem:pairlimit" class="lemma">

**Lemma 3.4** (Integrated pair kernel). *Let $`\mathcal B_{nm}=\int_\epsilon^1B_{nm}(v)\,dv=\dfrac{1}{s_p\sqrt{nm}}\displaystyle\int_\epsilon^1(1-w)f_nf_m\,dw`$. Then
``` math
\mathcal B_{nm}=(1-\epsilon)\beta_0\,\frac{\sqrt{nm}}{n+m}+O\!\Big(\frac{\sqrt{nm}}{(n+m)^2}\Big)+O\!\Big(\frac{1}{\sqrt{nm}}\Big),\qquad\lim_{n\to\infty}\mathcal B_{nn}=-\frac{i\pi}{4s_p\epsilon},
```
and $`\sum_{n,m\le K}|\mathcal B_{nm}|^2=|\beta_0|^2(1-\epsilon)^2\,\kappa_1K^2\,(1+o(1))`$ with $`\kappa_1=\int_0^1\!\!\int_0^1\frac{xy}{(x+y)^2}\,dx\,dy=\ln2-\tfrac12`$. In particular $`\mathcal B`$ is not Hilbert–Schmidt.*

</div>

<div id="lem:unif" class="lemma">

**Lemma 3.5** (Uniform bounds on the whole generator). *Let $`[a,b]=[\epsilon,1]`$. For every $`K\ge1`$: (a) $`A_K\ge c_AD`$ with $`c_A=\dfrac{2\pi^2}{(1-\epsilon)s_p}`$; (b) $`\mathcal M_K\ge\epsilon\,\mathrm{diag}(A_K,\overline{A_K})`$; equivalently $`G_K=\overline{A_K}^{-1/2}(2B_K)A_K^{-1/2}`$ has $`\|G_K\|\le1-\epsilon`$; (c) every frequency satisfies $`\omega_i\ge c_A`$; (d) $`\|V_K\|_{\mathrm{HS}}\le C_V(1+\ln K)`$ with $`C_V=2b_*(1-\epsilon)/(\epsilon\pi^2)`$, $`b_*`$ as in Lemma 3.1 with $`a=\epsilon`$.*

</div>

Part (d) uses the theorem of Nam, Napiórkowski and Solovej (2016, Theorem 1): if $`\|G\|<1`$ and $`G`$ is Hilbert–Schmidt then $`\|V\|_{\mathrm{HS}}\le\frac{2}{1-\|G\|}\|G\|_{\mathrm{HS}}`$. On proper subintervals no bound of the kind (a)–(c) holds uniformly in $`K`$, because trigonometric polynomials of high degree can be concentrated outside the subinterval.

The numerical values confirm the constants: at $`\epsilon=0.1`$, $`s_p=1`$ the remainders in Lemma 3.1 are at most $`18.5`$ on $`[\epsilon,1]`$ against the bound $`212.5`$, and $`5.4`$ on $`[0.4,0.7]`$ against $`13.3`$; the spectrum of $`D^{-1/2}A(1)D^{-1/2}`$ at $`K=512`$ lies in $`[22.01,\,214.3]`$, against $`c_A=21.93`$ and $`C_A=5199`$; $`1-\|G_K\|=0.61,\,0.49,\,0.40,\,0.34`$ at $`K=8,\,32,\,128,\,512`$, against the bound $`0.1`$; the lowest frequency is $`35.2/s_p`$ against $`c_A=21.93/s_p`$; $`\|V_K\|_{\mathrm{HS}}^2=0.032,\,0.056,\,0.083,\,0.111`$; and $`\mathrm{Im}\,\mathcal B_{KK}=-5.9146,\,-7.6309,\,-7.7944,\,-7.8388,\,-7.8502,\,-7.8537`$ at $`K=4,16,32,64,128,512`$, against the limit $`-\pi/(4\epsilon)=-7.8540`$ (`check_kernels.py`, `check_expdomain.py`).

# 4. Theorem A: Gaussian states live on configurations of infinite focusing

> **Assumes:** the commutator (7) only. **Delivers:** for every Gaussian state, the classical focusing integral is infinite with probability one, on every subinterval. **Mechanism:** local; the ends of the interval and the cap play no part. **Used in:** Proposition 5.1 and Section 11.

## 4.1 Why this is the first question

The source computes the classical limit of the clock by evaluating the classical functional (10) on the Wigner density of a Gaussian state, (S 5.8), (S 5.9), (S C.15). That is legitimate if the Wigner density is carried by shear profiles for which the functional is finite, for example smooth ones. The Wigner density of a Gaussian state of a quantum field is a Gaussian measure on a space of generalised functions, and whether it sees square-integrable profiles is a quantitative matter decided by the commutator. Theorem A decides it.

## 4.2 Configurations, the focusing functional, and Gaussian measures

*Test functions.* Let $`\mathcal T\subset\mathcal T_0`$ be a countable vector space over $`\mathbb Q`$ of admissible test functions (12) that contains the pairs of Lemma 4.2 for all rational centres and widths and is such that, for every open interval $`I`$ with rational end points, $`\mathcal T_I=\{e\in\mathcal T:\operatorname{supp}e\subset I\}`$ is dense in the closure of $`\{e\in\mathcal T_0:\operatorname{supp}e\subset I\}`$ in $`L^2(I)`$. That closure is the orthogonal complement in $`L^2(I)`$ of the single function $`w^{-3/2}`$.

*Configurations.* A configuration is a $`\mathbb Q`$-linear map $`y:\mathcal T\to\mathbb R`$. The set $`Y`$ of configurations carries the $`\sigma`$-algebra generated by the evaluations $`y\mapsto y(e)`$. Every locally integrable shear profile is a configuration through $`y(e)=\int ye\,dw`$. Adding a constant to $`x`$ changes $`y`$ by a multiple of $`w^{-3/2}`$, which no admissible test function detects: configurations describe the shear up to the pinning constant, and nothing below depends on the choice of $`\mathcal T`$.

*The focusing functional.* For an open interval $`I\subseteq(\epsilon,1)`$ define
``` math
\begin{equation}
\tag{20}
\Xi^0_I(y)=\sup\Big\{\frac{y(e)^2}{\|e\|_{L^2}^2}:\ e\in\mathcal T_I,\ e\ne0\Big\}\in[0,\infty].
\end{equation}
```
If $`y\in L^2(I)`$ then $`\Xi^0_I(y)=\min_c\int_I(y-c\,w^{-3/2})^2dw`$, the focusing integral minimised over the pinning constant. In particular
``` math
\begin{equation}
\tag{21}
\Xi^0_I(y)\ \le\ \Xi_I(y)=\int_Iy^2\,dw ,
\end{equation}
```
and if $`\Xi^0_I(y)=\infty`$ then $`y`$ is not square-integrable on $`I`$ for any value of the pinning constant, by the Riesz representation theorem. $`\Xi^0_I`$ is measurable, being a countable supremum. Let $`e_1,e_2\in\mathcal T_I`$ be linearly independent over $`\mathbb R`$. The restriction of a configuration to $`\mathbb Qe_1+\mathbb Qe_2`$ is $`\mathbb Q`$-linear, so it has a unique real-linear extension to $`E=\mathrm{span}_{\mathbb R}\{e_1,e_2\}`$, again written $`y`$. The quotient $`y(e)^2/\|e\|^2`$ is continuous on $`E\setminus\{0\}`$ and the rational combinations $`pe_1+qe_2`$, which lie in $`\mathcal T_I`$, are dense in $`E`$. Hence, if $`\hat e_1,\hat e_2`$ is the Gram–Schmidt orthonormalisation of $`e_1,e_2`$ in $`L^2`$ (whose coefficients need not be rational),
``` math
\begin{equation}
\tag{22}
\Xi^0_I(y)\ \ge\ \sup_{e\in E\setminus\{0\}}\frac{y(e)^2}{\|e\|^2}=\sup_{(p,q)\ne0}\frac{(p\,y(\hat e_1)+q\,y(\hat e_2))^2}{p^2+q^2}=y(\hat e_1)^2+y(\hat e_2)^2 .
\end{equation}
```
The random variables $`y(\hat e_1),y(\hat e_2)`$ are fixed real linear combinations of $`y(e_1),y(e_2)`$, so under a Gaussian measure on $`Y`$ they are jointly Gaussian; their covariance and the bilinear extension of the commutator $`\gamma`$ below transform by the same change of basis $`T`$, the determinant of the covariance by $`(\det T)^2`$ and $`\gamma`$ by $`\det T`$, so the inequality (23) below carries over to them.

*Gaussian measures.* A $`\mathbb Q`$-linear mean $`m`$ on $`\mathcal T`$ and a symmetric positive semi-definite $`\mathbb Q`$-bilinear covariance $`\Sigma`$ on $`\mathcal T`$ determine, by Kolmogorov’s extension theorem, a unique probability measure $`\mu`$ on $`\mathbb R^{\mathcal T}`$ under which the evaluations are jointly Gaussian with these moments. It satisfies $`\mu(Y)=1`$, because each of the countably many linearity relations has variance zero. When both $`m`$ and $`\Sigma`$ extend continuously to $`\mathcal T_0`$ with the topology of $`C_c^\infty`$, the measure is carried by the dual of that space, by Minlos’s theorem (Bogachev, 1998); this is not needed.

*States.* For a state $`\omega`$ with finite second moments of the operators $`\widehat y(e)`$, $`e\in\mathcal T_0`$, put $`m(e)=\omega(\widehat y(e))`$ and $`\Sigma(e,e')=\tfrac12\omega(\{\widehat y(e)-m(e),\widehat y(e')-m(e')\})`$. The Gaussian measure with these moments is the Wigner measure of the quasi-free state with the same moments (S C.15a). The Fock vacuum has finite second moments on $`\mathcal T_0`$ by Lemma 2.1(a). Whatever the state, the Robertson–Schrödinger inequality gives
``` math
\begin{equation}
\tag{23}
\Sigma(e,e)\,\Sigma(e',e')-\Sigma(e,e')^2\ \ge\ \tfrac14\,\gamma(e,e')^2,\qquad[\widehat y(e),\widehat y(e')]=i\gamma(e,e').
\end{equation}
```

## 4.3 The commutator of two smeared focusing fields

<div id="lem:gamma" class="lemma">

**Lemma 4.1** (Commutator formula). *For $`\psi_1,\psi_2\in C_c^\infty((\epsilon,1);\mathbb R)`$,
``` math
\gamma(e_{\psi_1},e_{\psi_2})=\frac{\pi}{2s_p}\int\psi_1''\,\psi_2'\,dw,\qquad\|e_\psi\|_{L^2}^2=\int\Big(w\,\psi'^2+\frac{\psi^2}{w}\Big)dw .
```*

</div>

<div class="proof">

*Proof.* By (12), $`\widehat y(e_\psi)=-\tfrac12x(\psi'')`$ and $`\int\psi''=0`$. By (7), $`[x(\psi_1''),x(\psi_2'')]=\frac{i\pi}{s_p}\int\psi_1''(w)\big[\int\operatorname{sgn}(w-w')\psi_2''(w')dw'\big]dw`$, and the inner integral is $`2\psi_2'(w)`$. For the norm, $`e_\psi^2=w\psi'^2-(\psi^2)'+\psi^2/w`$ and the middle term integrates to zero. ◻

</div>

<div id="lem:gammabound" class="lemma">

**Lemma 4.2** (Lower bound). *Fix a real $`\Psi\in C_c^\infty(-\tfrac12,\tfrac12)`$, $`\Psi\ne0`$. For a centre $`w_0`$ and width $`r`$ with $`a=w_0-\tfrac r2\ge\epsilon`$ and $`b=w_0+\tfrac r2\le1`$ let
``` math
\psi_2(w)=\Psi\big((w-w_0)/r\big),\qquad\psi_1=r\,\psi_2',\qquad e_i=e_{\psi_i},\qquad\hat\gamma_r=\frac{\gamma(e_1,e_2)}{\|e_1\|\,\|e_2\|}.
```
Then
``` math
|\hat\gamma_r|\ \ge\ \frac{\pi^2}{2\,s_p\,r\,\big(b+r^2/(\pi^2a)\big)} ,
```
and the orthonormal pair $`\hat e_1=e_1/\|e_1\|`$, $`\hat e_2=(e_2-\langle\hat e_1,e_2\rangle\hat e_1)/\|e_2-\langle\hat e_1,e_2\rangle\hat e_1\|`$ obtained by the Gram–Schmidt procedure satisfies $`|\gamma(\hat e_1,\hat e_2)|\ge|\hat\gamma_r|`$.*

</div>

<div class="proof">

*Proof.* $`\int\psi_1''\psi_2'=r\int\psi_2'''\psi_2'=-r\|\psi_2''\|^2=-\|\Psi''\|^2/r^2`$. By Lemma 4.1, $`\|e_2\|^2\le b\|\Psi'\|^2/r+r\|\Psi\|^2/a`$ and $`\|e_1\|^2\le b\|\Psi''\|^2/r+r\|\Psi'\|^2/a`$. Wirtinger’s inequality for functions vanishing at the ends of an interval of length one gives $`\|\Psi\|\le\|\Psi'\|/\pi`$ and $`\|\Psi'\|\le\|\Psi''\|/\pi`$, so $`\|e_1\|\|e_2\|\le\|\Psi'\|\|\Psi''\|\,(b+r^2/(\pi^2a))/r`$ and $`|\hat\gamma_r|\ge\frac{\pi}{2s_pr}\frac{\|\Psi''\|}{\|\Psi'\|}\big(b+\frac{r^2}{\pi^2a}\big)^{-1}`$. Use Wirtinger once more. For the last claim, $`\gamma(\hat e_1,\cdot)`$ is unchanged by adding a multiple of $`\hat e_1`$ to the second argument, and the Gram–Schmidt step does not increase the norm of $`e_2`$. ◻

</div>

Numerically, with $`\Psi(u)=\exp[-1/(1-4u^2)]`$, $`w_0=0.5`$, $`\epsilon=0.1`$, $`s_p=1`$: $`|\hat\gamma_r|=160.4,\ 322.6,\ 646.0,\ 1292.5`$ at $`r=0.2,\,0.1,\,0.05,\,0.025`$, computed from Lemma 4.1 and independently from the mode sum, which agree to six digits; the lower bounds are $`40.4,\ 89.4,\ 187.8,\ 385.1`$ (`check_gaussian.py`; Figure 2A).

## 4.4 The theorem

<div id="thm:A" class="mainthm">

**Theorem A** (Gaussian roughness). *Let $`\mu`$ be a Gaussian measure on $`Y`$ whose covariance satisfies (23); in particular, let $`\mu`$ be the Wigner measure of any quasi-free state of the model with finite second moments on $`\mathcal T_0`$, pure or mixed, with any mean: the Fock vacuum, coherent states, squeezed states in the Fock space, thermal states. Let $`I\subseteq(\epsilon,1)`$ be an open interval. Then for every $`T>0`$ and every pair of Lemma 4.2 with rational centre and width supported in $`I`$,
``` math
\mu\{y:\Xi^0_I(y)\le T\}\ \le\ \frac{T}{|\hat\gamma_r|},
```
and therefore $`\mu\{\Xi^0_I<\infty\}=0`$. With probability one, $`\Xi_{(\epsilon,v)}(y)\ge\Xi^0_{(\epsilon,v)}(y)=\infty`$ for all $`v\in(\epsilon,1]`$ at once, and the clock functional (10) is $`+\infty`$.*

</div>

*Idea of the proof.* Two smeared fields with commutator $`i\gamma`$ behave like a position and a momentum with Planck constant $`\gamma`$: no state can make both variances small. Lemma 4.2 produces, inside any interval, an orthonormal pair whose commutator is as large as we like, of order $`1/r`$. A two-dimensional Gaussian whose covariance has determinant at least $`\gamma^2/4`$ has density at most $`1/(\pi\gamma)`$, so it gives probability at most $`T/\gamma`$ to the disc $`P^2+Q^2\le T`$. Since $`\Xi^0_I\ge P^2+Q^2`$, the probability that $`\Xi^0_I\le T`$ is at most $`T/\gamma`$, for every $`\gamma`$.

<div class="proof">

*Proof.* Write $`P=y(\hat e_1)`$, $`Q=y(\hat e_2)`$, $`\gamma=\gamma(\hat e_1,\hat e_2)`$, so $`|\gamma|\ge|\hat\gamma_r|`$. Under $`\mu`$ the vector $`(P,Q)`$ is Gaussian with covariance matrix $`C`$, and $`\det C\ge\gamma^2/4`$ by (23). Its density is bounded by $`(2\pi\sqrt{\det C})^{-1}\le(\pi|\gamma|)^{-1}`$ whatever the mean, so $`\mu\{P^2+Q^2\le T\}\le\pi T/(\pi|\gamma|)=T/|\gamma|`$. By (22), $`\Xi^0_I\ge P^2+Q^2`$, which gives the displayed bound. Letting $`r\to0`$ through rationals, Lemma 4.2 gives $`|\hat\gamma_r|\to\infty`$, so $`\mu\{\Xi^0_I\le T\}=0`$ for each $`T`$, and the union over $`T\in\mathbb N`$ is null. Every interval $`(\epsilon,v)`$ contains an interval with rational end points, $`\Xi^0`$ is monotone in the interval, and there are countably many rational intervals; hence almost surely $`\Xi^0_{(\epsilon,v)}=\infty`$ for all $`v`$. By (21), $`\Xi_{(\epsilon,v)}=\infty`$ and $`u=\int_\epsilon^1e^{\Xi_{(\epsilon,v)}}dv=\infty`$. ◻

</div>

<div id="rem:Ascope" class="remark">

*Remark 4.3* (Scope). (i) The proof uses the commutator of mean-zero smearings on the open interval only. It is therefore insensitive to the boundary conditions (6), to the choice of vacuum, to the mean of the state, and to anything done at the cap or the corner. Smoothing the lower limit of the focusing integral does not change it. (ii) No zero–one law or integrability theorem for Gaussian measures is needed. (iii) In the Fock vacuum the unsmeared amplitude $`\chi(\epsilon)`$ has infinite variance (Lemma 2.1(c)), so $`y`$ also has an infinite-variance component along $`w^{-3/2}`$. That is a second, independent reason for $`\Xi=\infty`$, special to the pinned field; the theorem does not use it, since $`\Xi^0`$ is blind to that component. (iv) For non-Gaussian states the Wigner functional is not a measure, and the appropriate statement is Proposition 5.1, which holds for every state.

</div>

# 5. Theorem B: the Weyl-ordered clock diverges

> **Assumes:** Lemmas 3.1, 3.2 and 4.2. **Delivers:** (i) without any regulator, the Weyl-ordered focusing form is $`+\infty`$ on every state; (ii) with $`K`$ modes, the lowest eigenvalue with its sharp constant; (iii) the fate of the clock; (iv) at fixed resolution, concentration of the classical focusing integral near its mean $`Z_K`$. **Mechanism:** local.

## 5.1 Without a regulator

The Weyl quantisation of the classical function $`y(e)^2`$ is the operator $`\widehat y(e)^2`$. The Weyl-ordered version of the focusing integral on $`I`$, modulo the pinning constant, is therefore the form
``` math
\begin{equation}
\tag{24}
\Xi^W_I[\omega]=\sup\Big\{\sum_{i=1}^N\omega\big(\widehat y(e_i)^2\big):\ N\ge1,\ e_1,\dots,e_N\in\mathcal T_0\ \text{supported in $I$ and orthonormal in }L^2(I)\Big\}.
\end{equation}
```
Admitting test functions outside $`\mathcal T_0`$ can only increase the supremum.

<div id="prop:weylform" class="proposition">

**Proposition 5.1**. *$`\Xi^W_I[\omega]=+\infty`$ for every open interval $`I\subseteq(\epsilon,1)`$ and every state $`\omega`$ for which the second moments exist. More precisely, the supremum over families of $`2n`$ functions is at least $`\dfrac{\pi^2n^2}{2s_p|I|\,\big(1+|I|^2/(\pi^2an^2)\big)}`$, where $`a`$ is the left end of $`I`$.*

</div>

<div class="proof">

*Proof.* Divide $`I`$ into $`n`$ subintervals of length $`r=|I|/n`$ and place an orthonormal pair $`\hat e_1,\hat e_2`$ of Lemma 4.2 in each. The $`2n`$ functions are orthonormal. For each pair, $`\omega(\widehat y(\hat e_1)^2)+\omega(\widehat y(\hat e_2)^2)\ge\mathrm{Var}+\mathrm{Var}\ge2\sqrt{\mathrm{Var}\cdot\mathrm{Var}}\ge|\gamma(\hat e_1,\hat e_2)|`$ by Robertson’s inequality. Sum the bound of Lemma 4.2 over the pairs, using $`b\le1`$. ◻

</div>

The growth $`n^2`$ in the number of test functions is the regulator-free counterpart of the $`K^2`$ law that follows.

## 5.2 With $`K`$ radial modes: the sharp constant

Let $`\widehat\Xi^{W}_{K,[a,b]}=\,:\!\Xi_{K,[a,b]}\!:+Z_K`$ be the Weyl-ordered operator (13) on the Fock space of the first $`K`$ modes, and $`E_0^W(K)`$ the bottom of its spectrum.

<div id="thm:B" class="mainthm">

**Theorem B** (Weyl ordering). *Let $`\epsilon\le a<b\le1`$ and $`K\ge1`$. Then*

1.  *$`E_0^W(K)=\tfrac14\big\|\mathcal M^{1/2}\,\eta\,\mathcal M^{1/2}\big\|_1`$, with $`\mathcal M,\eta`$ as in (16);*

2.  *$`Z_K-2\sqrt{b_*Z_K/s_p}\;K^{3/4}\ \le\ E_0^W(K)\ \le\ Z_K`$, with $`b_*`$ as in Lemma 3.1;*

3.  *consequently
    ``` math
    E_0^W(K)=\frac{\pi^2\ln(b/a)}{2s_p(1-\epsilon)^2}\,K^2\,\big(1+O(K^{-1/4})\big)\qquad(K\to\infty).
    ```*

</div>

*Idea of the proof.* The zero-point constant $`Z_K=\tfrac12\operatorname{Tr}A`$ is what the lowest eigenvalue would be if the pair terms $`B`$ were absent, and by Lemma 3.2 it grows like $`K^2`$. The pair terms can only lower the eigenvalue. To show that they lower it by a smaller order, write the lowest eigenvalue as a trace norm (i), which turns the comparison between $`\mathcal M`$ and its block-diagonal part into a comparison between their square roots. The Powers–Størmer inequality bounds the difference of square roots in Hilbert–Schmidt norm by the trace norm of the difference of the matrices, which is $`4\|B\|_1`$. Because the entries of $`B`$ are bounded (Lemma 3.1), $`\|B\|_1\le K^{3/2}b_*/s_p`$, and the correction is of order $`K^{7/4}`$.

<div class="proof">

*Proof.* (i) By (17) the operator is $`\sum_i\omega_i(b_i^\dagger b_i+\tfrac12)`$ and $`E_0^W=\tfrac12\sum_i\omega_i`$. The numbers $`\pm\omega_i`$ are the eigenvalues of $`\eta\mathcal M`$, hence of the Hermitian matrix $`\mathcal M^{1/2}\eta\mathcal M^{1/2}`$, whose trace norm is therefore $`2\sum_i\omega_i`$.

\(ii\) Upper bound: $`\langle\Omega,:\!\Xi_K\!:\Omega\rangle=0`$, so $`E_0^W\le Z_K`$. Lower bound: let $`\mathcal M^0=\mathrm{diag}(A,\overline A)`$, $`R=\mathcal M^{1/2}`$, $`R_0=(\mathcal M^0)^{1/2}`$. Then $`\tfrac14\|R_0\eta R_0\|_1=\tfrac14\|\mathrm{diag}(A,-\overline A)\|_1=\tfrac12\operatorname{Tr}A=Z_K`$. By the triangle and Hölder inequalities,
``` math
\big|\|R\eta R\|_1-\|R_0\eta R_0\|_1\big|\le\|(R-R_0)\eta R\|_1+\|R_0\eta(R-R_0)\|_1\le\|R-R_0\|_{\mathrm{HS}}\big(\|R\|_{\mathrm{HS}}+\|R_0\|_{\mathrm{HS}}\big),
```
and $`\|R\|_{\mathrm{HS}}^2=\operatorname{Tr}\mathcal M=4Z_K=\|R_0\|_{\mathrm{HS}}^2`$. The Powers–Størmer inequality (Powers & Størmer, 1970, Lemma 4.1) states $`\|R-R_0\|_{\mathrm{HS}}^2\le\|\mathcal M-\mathcal M^0\|_1`$ for positive operators; for completeness, a proof in the matrix case: put $`C=R-R_0`$, $`S=R+R_0`$, let $`E`$ be the spectral projection of $`C`$ for $`[0,\infty)`$, $`E^\perp=1-E`$ and $`W=E-E^\perp`$. Then $`\mathcal M-\mathcal M^0=\tfrac12(CS+SC)`$, $`WC=CW=|C|`$, and since $`W`$ is unitary, $`\|\mathcal M-\mathcal M^0\|_1\ge\operatorname{Tr}\big(\tfrac12(CS+SC)W\big)=\operatorname{Tr}(S|C|)=\operatorname{Tr}(ESE\cdot ECE)-\operatorname{Tr}(E^\perp SE^\perp\cdot E^\perp CE^\perp)`$. Now $`ESE-ECE=2ER_0E\ge0`$ with $`ECE\ge0`$, and $`E^\perp SE^\perp+E^\perp CE^\perp=2E^\perp RE^\perp\ge0`$ with $`-E^\perp CE^\perp\ge0`$; so the right side is at least $`\operatorname{Tr}[(ECE)^2]+\operatorname{Tr}[(E^\perp CE^\perp)^2]=\operatorname{Tr}C^2`$. The difference $`\mathcal M-\mathcal M^0`$ has off-diagonal blocks $`2\overline B`$ and $`2B`$, so its trace norm is $`4\|B\|_1\le4\sqrt K\|B\|_{\mathrm{HS}}\le4K^{3/2}b_*/s_p`$. Combining, $`|E_0^W-Z_K|\le\tfrac14\cdot4\sqrt{Z_K}\cdot2K^{3/4}\sqrt{b_*/s_p}`$.

\(iii\) Insert Lemma 3.2: $`Z_K=cK^2(1+O(K^{-1}))`$ and the correction in (ii) is $`O(K^{7/4})`$. ◻

</div>

<div id="cor:clockB" class="corollary">

**Corollary 5.2** (The clock leaves every window). *On the Fock space of $`K`$ modes let $`u^W_K`$ be the form $`\psi\mapsto\int_\epsilon^1\|\exp(\tfrac12\widehat\Xi^{W}_{K,[\epsilon,v]})\psi\|^2dv`$, with values in $`[0,\infty]`$. For every unit vector $`\psi`$,
``` math
u^W_K[\psi]\ \ge\ \int_\epsilon^1\exp\big(E_0^W(K;[\epsilon,v])\big)\,dv,\qquad\liminf_{K\to\infty}\frac{1}{K^2}\log\inf_{\|\psi\|=1}u^W_K[\psi]\ \ge\ \frac{\pi^2\ln(1/\epsilon)}{2s_p(1-\epsilon)^2}.
```
For every $`\ell<\infty`$ there is no non-zero vector with $`u^W_K[\psi]\le\ell\|\psi\|^2`$ once $`K`$ is large enough.*

</div>

<div class="proof">

*Proof.* By Jensen’s inequality for the spectral measure of $`\widehat\Xi^W_{K,[\epsilon,v]}`$ in the state $`\psi`$, $`\|e^{\Xi/2}\psi\|^2\ge e^{\langle\psi,\Xi\psi\rangle}\ge e^{E_0^W}`$ (with both sides possibly infinite). For the second statement restrict the integral to $`v\in[1-\delta,1]`$, apply Theorem B(iii) with $`[a,b]=[\epsilon,1-\delta]`$ and monotonicity in the interval, and let $`\delta\to0`$. ◻

</div>

*Numerical confirmation* (`check_weyl.py`; Figure 2B). At $`\epsilon=0.1`$, $`s_p=1`$ on $`[\epsilon,1]`$ the leading coefficient is $`14.03`$. The ratio $`E_0^W/(14.03K^2)`$ is $`1.0805`$, $`1.0243`$, $`1.0067`$, $`1.0017`$ at $`K=8`$, $`32`$, $`128`$, $`512`$; the difference $`Z_K-E_0^W`$ is $`6.8`$, $`34.5`$, $`150.7`$, $`618.5`$, far below the trace-norm bound ($`4.5\times10^3`$ to $`6.3\times10^6`$), which is not sharp but suffices. On $`[0.4,0.7]`$ the ratio at $`K=512`$ is $`1.0015`$. For other cap positions the coefficient is $`16.38`$, $`12.41`$, $`12.56`$ at $`\epsilon=0.05`$, $`0.2`$, $`0.4`$, and the ratio at $`K=256`$ is $`1.003`$ to $`1.004`$ in each case (`check_sensitivity.py`).

## 5.3 At fixed resolution: no uniform bound on the classical clock

With $`K`$ modes every configuration is a trigonometric polynomial and its focusing integral is finite. The source’s bound (S 5.8) is of this kind. The bound is not uniform in the resolution, and the next statement quantifies this.

<div id="prop:conc" class="proposition">

**Proposition 5.3** (Concentration at resolution $`K`$). *Let $`\mu_K`$ be the Wigner measure of the vacuum on the first $`K`$ modes, under which the $`a_n`$ are independent complex Gaussians with $`\mathbb E|a_n|^2=\tfrac12`$, and let $`\Xi_K`$ be the classical focusing integral (13) on $`[a,b]`$. Then $`\mathbb E\,\Xi_K=Z_K`$,
``` math
\mathrm{Var}\,\Xi_K=\tfrac14\|A_K\|_{\mathrm{HS}}^2+\|B_K\|_{\mathrm{HS}}^2\le\tfrac12C_AK\,Z_K+\frac{b_*^2K^2}{s_p^2},\qquad\mu_K\{\Xi_K\le\tfrac12Z_K\}\le\frac{4\,\mathrm{Var}\,\Xi_K}{Z_K^2}=O\Big(\frac1K\Big).
```*

</div>

<div class="proof">

*Proof.* $`\Xi_K=\sum A_{mn}\bar a_ma_n+2\,\mathrm{Re}\sum B_{nm}a_na_m`$. The mean is $`\tfrac12\operatorname{Tr}A`$. By Wick’s rule for complex Gaussians the two parts are uncorrelated, with variances $`\tfrac14\operatorname{Tr}A^2`$ and $`2\cdot\tfrac14\cdot2\|B\|_{\mathrm{HS}}^2`$. Then $`\operatorname{Tr}A^2\le\lambda_{\max}(A)\operatorname{Tr}A\le C_AK\cdot2Z_K`$ by Lemma 3.3, $`|B_{nm}|\le b_*/s_p`$ by Lemma 3.1, and Chebyshev’s inequality gives the last bound. ◻

</div>

At $`\epsilon=0.1`$ on $`[\epsilon,1]`$ the ratio $`4\mathrm{Var}/Z_K^2`$ is $`0.447`$, $`0.122`$, $`0.031`$, $`0.0079`$ at $`K=16`$, $`64`$, $`256`$, $`1024`$, that is about $`8.1/K`$. So at resolution $`K`$ the classical focusing integral is within a factor two of $`14.03\,K^2/s_p`$ with probability $`1-O(1/K)`$, and the classical clock reading exceeds $`\int_\epsilon^1\exp(Z_K[\epsilon,v]/2)\,dv`$ with the same probability. The finite reading (S 5.8) holds for each configuration at each $`K`$ but grows without bound along the sequence of Wigner measures; the smoothness asserted in (S C.15), which the source states for a finite set of reduced canonical pairs, holds at each fixed resolution but does not survive the limit, by Theorem A.

<div id="rem:Bscale" class="remark">

*Remark 5.4* (Scale). All kernels are proportional to $`1/s_p`$, so $`E_0^W(K,s_p)=E_0^W(K,1)/s_p`$ exactly. The zero-point focusing is of order one when $`14K^2/s_p\approx1`$, that is at $`K\approx0.27\sqrt{s_p}`$ for $`\epsilon=0.1`$. Section 10.2 compares this with the scales of the other obstructions and discusses regulators that grow with the area.

</div>

# 6. Theorem C: normal ordering

> **Assumes:** Lemmas 3.1, 3.3, 3.5. **Delivers:** a two-sided bound on the lowest eigenvalue of the normal-ordered focusing operator; three statements about what normal ordering does and does not define; the failure of constant and of local counterterms. **Mechanism:** the sharp ends of the integral. §6.8 states exactly what is and is not shown.

Removing the constant $`Z_K`$ cures the divergence of Theorem B, but it destroys the property the clock needs. Classically $`\Xi\ge0`$, which is the focusing theorem: shear can only delay the clock. The normal-ordered operator is not positive, and the next theorem shows how negative it becomes.

<div id="thm:C" class="mainthm">

**Theorem C** (Normal ordering). *Let $`\epsilon\le a<b\le1`$, $`K\ge1`$, and let $`E_0(K)=E_0^W(K)-Z_K`$ be the bottom of the spectrum of $`:\!\Xi_{K,[a,b]}\!:`$. Then*

1.  *$`-2\,\operatorname{Tr}\big(B_KA_K^{-1}\overline{B_K}\big)\ \le\ E_0(K)\ \le\ -\dfrac{\|B_K\|_{\mathrm{HS}}^2}{\lambda_{\max}(A_K)}`$;*

2.  *$`\|B_K\|_{\mathrm{HS}}\ge\dfrac{\alpha}{32\,s_p}\Big(\dfrac1a-\dfrac1b\Big)K-\dfrac{17(1+\ln K)}{8a^2s_p}`$ and $`\lambda_{\max}(A_K)\le C_AK`$, so that
    ``` math
    \limsup_{K\to\infty}\frac{E_0(K)}{K}\ \le\ -\frac{\alpha^2}{1024\,s_p^2\,C_A}\Big(\frac1a-\frac1b\Big)^2<0 .
    ```*

3.  *On the whole generator, $`[a,b]=[\epsilon,1]`$, for every $`K\ge1`$,
    ``` math
    \begin{align*}
    E_0(K)\ &\ge\ -\frac{2}{c_A}\sum_{n,m\le K}\frac{|B_{nm}|^2}{m}\\
    &\ge\ -\frac{1}{s_p}\Big[\frac{(1+\epsilon)^2}{2\epsilon^2(1-\epsilon)}\,K+\frac{289\,(1-\epsilon)\,\zeta(2)}{32\pi^2\epsilon^4}\,(1+\ln K)\Big],
    \end{align*}
    ```
    with $`c_A`$ as in Lemma 3.5. Together with (ii), $`-C_1K-C_2\ln K\le E_0(K)\le-cK`$ for large $`K`$: $`-E_0(K)=\Theta(K)`$ at fixed $`\epsilon`$ and $`s_p`$; neither the existence nor the value of a limiting slope follows.*

*The theorem concerns the Fock realisation of Section 2: normal ordering, and hence $`E_0`$, depends on the choice of vacuum.*

</div>

*Idea of the proof.* Upper bound: a trial state. Any complex symmetric matrix has a Takagi factorisation $`B=V_T\Sigma V_T^{T}`$ with $`V_T`$ unitary and $`\Sigma`$ the diagonal matrix of singular values. In the rotated modes the pair term is diagonal, $`\sum_i\sigma_i(b_i^2+b_i^{\dagger2})`$. Squeeze each rotated mode separately. A single mode with Hamiltonian $`\tilde A\,b^\dagger b+\sigma(b^2+b^{\dagger2})`$ has ground energy $`\tfrac12(\sqrt{\tilde A^2-4\sigma^2}-\tilde A)\le-\sigma^2/\tilde A`$, and in a product of such states the cross terms vanish. This gives $`E_0\le-\sum_i\sigma_i^2/\tilde A_{ii}\le-\|B\|_{\mathrm{HS}}^2/\lambda_{\max}(A)`$. The Hilbert–Schmidt norm of $`B`$ grows like $`K`$ because its entries do not decay (Lemma 3.1), while $`\lambda_{\max}(A)\le C_AK`$ (Lemma 3.3); the quotient grows like $`K`$. Lower bound: complete the square.

<div class="proof">

*Proof.* *Upper bound in* (i). Let $`B=V_T\Sigma V_T^{T}`$ be a Takagi factorisation and $`W=\overline{V_T}`$. The operators $`b_i=\sum_n\overline{W_{ni}}a_n`$ satisfy the canonical commutation relations and annihilate $`\Omega`$, and $`:\!\Xi_K\!:=\sum_{ij}\tilde A_{ij}b_i^\dagger b_j+\sum_i\sigma_i(b_i^2+b_i^{\dagger2})`$ with $`\tilde A=W^\dagger AW`$. Let $`\chi=\bigotimes_i\chi_i`$, where $`\chi_i`$ is the ground state of $`h_i=\tilde A_{ii}b_i^\dagger b_i+\sigma_i(b_i^2+b_i^{\dagger2})`$; it exists because $`\mathcal M>0`$ implies $`\tilde A_{ii}>2\sigma_i`$. Each $`\chi_i`$ is an even state, so $`\langle b_i\rangle=0`$ and $`\langle b_i^\dagger b_j\rangle=0`$ for $`i\ne j`$. Hence $`\langle\chi,:\!\Xi_K\!:\chi\rangle=\sum_i\tfrac12(\sqrt{\tilde A_{ii}^2-4\sigma_i^2}-\tilde A_{ii})\le-\sum_i\sigma_i^2/\tilde A_{ii}`$, using $`\sqrt{1-t}\le1-t/2`$. Finally $`\tilde A_{ii}\le\lambda_{\max}(A_K)`$ and $`\sum\sigma_i^2=\|B_K\|_{\mathrm{HS}}^2`$.

*Lower bound in* (i). Put $`G'=2A^{-1}\overline B`$ and $`d_n=a_n+\sum_mG'_{nm}a_m^\dagger`$. Expanding, and using $`[a_k,a_l^\dagger]=\delta_{kl}`$,
``` math
\tfrac12\sum A_{mn}d_m^\dagger d_n=\tfrac12a^\dagger Aa+\big(Baa+\text{h.c.}\big)+2\,a^\dagger\big(BA^{-1}\overline B\big)^{T}a+2\operatorname{Tr}\big(BA^{-1}\overline B\big).
```
Positivity of $`\mathcal M`$ is equivalent, by a Schur complement, to $`4BA^{-1}\overline B\le\overline A`$, that is $`2a^\dagger(BA^{-1}\overline B)^{T}a\le\tfrac12a^\dagger Aa`$. Therefore $`:\!\Xi_K\!:=\tfrac12d^\dagger Ad+\big[\tfrac12a^\dagger Aa-2a^\dagger(BA^{-1}\overline B)^{T}a\big]-2\operatorname{Tr}(BA^{-1}\overline B)\ge-2\operatorname{Tr}(BA^{-1}\overline B)`$.

\(ii\) By Lemma 3.1 the leading part of $`B_{nm}`$ has modulus at least $`\frac{\alpha}{4s_p}\frac{\sqrt{nm}}{n+m}(\frac1a-\frac1b)`$, and $`\sum_{n,m\le K}nm/(n+m)^2\ge K^2/64`$ (restrict to $`n,m>K/2`$). The remainder has Hilbert–Schmidt norm at most $`\frac{17}{8a^2s_p}\sum_{n\le K}\frac1n`$. The bound on $`\lambda_{\max}`$ is Lemma 3.3 with $`D\le K`$.

\(iii\) By Lemma 3.5(a), $`A_K\ge c_AD`$, so $`A_K^{-1}\le c_A^{-1}D^{-1}`$, and since $`X\mapsto\operatorname{Tr}(BXB^\dagger)`$ is monotone on positive matrices and $`\overline{B}=B^\dagger`$ for symmetric $`B`$, the lower bound in (i) gives $`E_0\ge-\frac{2}{c_A}\operatorname{Tr}(BD^{-1}B^\dagger)=-\frac2{c_A}\sum_{n,m}|B_{nm}|^2/m`$. By Lemma 3.1 with $`a=\epsilon`$, $`b=1`$, $`|B_{nm}|\le C_1'\frac{\sqrt{nm}}{n+m}+\frac{C_2'}{\sqrt{nm}}`$ with $`C_1'=\frac{\alpha(1+1/\epsilon)}{4s_p}`$ and $`C_2'=\frac{17}{8\epsilon^2s_p}`$, so $`|B_{nm}|^2\le2C_1'^2\frac{nm}{(n+m)^2}+\frac{2C_2'^2}{nm}`$, which accounts for the cross term. Now $`\sum_{m\ge1}\frac{n}{(n+m)^2}\le n\int_n^\infty\frac{dt}{t^2}=1`$ for each $`n`$, so $`\sum_{n,m\le K}\frac{nm}{(n+m)^2m}\le K`$, and $`\sum_{n,m\le K}\frac{1}{nm^2}\le\zeta(2)(1+\ln K)`$. Insert $`c_A=2\pi^2/((1-\epsilon)s_p)`$ and $`\alpha^2=4\pi^2/(1-\epsilon)^2`$. ◻

</div>

*Numerical values* (`check_weyl.py`; Figure 2C), $`\epsilon=0.1`$, $`s_p=1`$, interval $`[\epsilon,1]`$. All entries are negative:

<div class="center">

| $`K`$ | lower bound (i) | $`E_0(K)`$ | Takagi product state | $`-\|B\|^2_{\mathrm{HS}}/\lambda_{\max}(A)`$ |
|---:|---:|---:|---:|---:|
| 32 | $`-106.3`$ | $`-34.55`$ | $`-24.23`$ | $`-11.60`$ |
| 128 | $`-483.2`$ | $`-150.70`$ | $`-98.57`$ | $`-37.93`$ |
| 512 | $`-2011.4`$ | $`-618.48`$ | $`-391.40`$ | $`-131.81`$ |

</div>

All four columns are linear in $`K`$. The slope of $`E_0`$ between $`K=256`$ and $`512`$ is $`-1.219`$; for $`\epsilon=0.05`$, $`0.2`$, $`0.4`$ it is $`-2.873`$, $`-0.462`$, $`-0.139`$. The rigorous constants are far from sharp: $`7.4\times10^{-4}`$ in (ii), and $`67.2`$ for the slope in (iii), at $`\epsilon=0.1`$; the intermediate bound $`-\frac2{c_A}\sum|B_{nm}|^2/m`$ in (iii) is $`-3768.6`$ and $`-7727.5`$ at $`K=256`$ and $`512`$ (`check_revision.py`). The exact slope is open; its value above is a numerical finding.

## 6.1 The normal-ordered form is not an operator on finite-particle vectors

<div id="prop:notop" class="proposition">

**Proposition 6.1**. *Let $`\epsilon\le a<b\le1`$. There is no linear operator $`T`$ whose domain contains $`\mathcal D`$ and whose matrix elements between vectors of $`\mathcal D`$ are those of the form $`:\!\Xi_{[a,b]}\!:`$. Indeed the two-particle component of $`:\!\Xi_K\!:\Omega`$ has norm $`\sqrt2\,\|B_K\|_{\mathrm{HS}}`$, which grows linearly in $`K`$.*

</div>

<div class="proof">

*Proof.* This is the form of Helfer’s (1996) observation that the normal-ordered Hamiltonian is not an operator on a domain containing the vacuum. $`:\!\Xi\!:\Omega=\sum\overline{B_{nm}}a_m^\dagger a_n^\dagger\Omega`$, so the components of $`T\Omega`$ on the orthonormal vectors $`a^\dagger_na^\dagger_m\Omega`$ ($`n<m`$) and $`a_n^{\dagger2}\Omega/\sqrt2`$ would have squared sum $`2\sum_{n,m}|B_{nm}|^2=\infty`$ by Theorem C(ii). ◻

</div>

At $`\epsilon=0.1`$, $`s_p=1`$: $`\|:\!\Xi_K\!:\Omega\|/K=9.11`$, $`9.67`$, $`9.76`$, $`9.77`$ at $`K=16`$, $`64`$, $`256`$, $`1024`$.

## 6.2 The exponential, at finite resolution

With $`K`$ modes $`:\!\Xi_K\!:`$ is a self-adjoint operator and its exponential is a positive self-adjoint operator (§2.4). A positive operator need not have a given vector in its form domain.

<div id="prop:exp" class="proposition">

**Proposition 6.2** (No finite-particle vector in the form domain). *Let $`H_K=\,:\!\Xi_{K,[\epsilon,1]}\!:`$ be the normal-ordered total focusing operator on the Fock space of the first $`K`$ modes, and $`\mathcal D_K`$ the finite-particle vectors of that space. There is $`K_0=K_0(\epsilon,s_p)`$ such that for all $`K\ge K_0`$
``` math
\mathcal D_K\cap\mathrm{Dom}\big(e^{H_K/2}\big)=\{0\}.
```
In particular $`\langle\Omega,e^{H_K+r}\Omega\rangle=+\infty`$ for every real constant $`r`$, and the same holds for the Weyl-ordered operator $`H_K+Z_K`$.*

</div>

*Idea of the proof.* In the normal modes of (17), $`e^{H_K/2}`$ multiplies a state with occupation numbers $`(m_i)`$ by $`e^{\sum m_i\omega_i/2}`$, and the vacuum of the $`a`$’s is a squeezed state of the $`b`$’s whose amplitude for $`k`$ pairs decays only geometrically in $`k`$. The exponential weight wins as soon as some combination of modes has frequency large compared with the logarithm of its squeezing. Frequencies grow linearly with the mode number, while the squeezing produced by the sharp ends decays only like a power: by (17) and Theorem C, $`\sum\omega_i\|v_i\|^2=|E_0|\ge cK`$ although $`\sum\|v_i\|^2=O(\ln^2K)`$ (Lemma 3.5). The proof is in Appendix C.

For the criterion used in the proof, the smallest $`K`$ at which it is met is $`K_0=1,\,2,\,3,\,5,\,8`$ for $`s_p=10,\,20,\,50,\,100,\,200`$ at $`\epsilon=0.1`$, and $`K_0=4,\,5,\,6,\,8`$ for $`\epsilon=0.05,\,0.1,\,0.2,\,0.4`$ at $`s_p=100`$ (`check_expdomain.py`, `check_sensitivity.py`): numerically $`K_0\approx0.04\,s_p`$. The proposition is proved for the whole generator $`[\epsilon,1]`$ only. It concerns $`e^{\widehat\Xi(1)}`$, the factor by which the expansion at the corner is reduced in (1), which is the integrand of the clock at the single point $`v=1`$. A divergence at one end point does not by itself make the integral $`\int_\epsilon^1\langle\psi,e^{\widehat\Xi(v)}\psi\rangle dv`$ diverge, and no statement about the integrated normal-ordered clock is made. For proper subintervals the uniform bounds of Lemma 3.5 fail and the corresponding statement is not proved; the truncated problem is then too ill-conditioned for a reliable numerical test.

## 6.3 No constant counterterm is both positive and finite

<div id="cor:dich" class="corollary">

**Corollary 6.3** (Dichotomy). *Fix $`v\in(\epsilon,1]`$ and let $`r_K\in\mathbb R`$ be any sequence of constants. Put $`\Xi^{\rm ren}_K=\,:\!\Xi_{K,[\epsilon,v]}\!:+r_K`$. Then at least one of the following holds:
``` math
\text{(a)}\ \ \inf\operatorname{spec}\,\Xi^{\rm ren}_K\to-\infty\ \text{ along a subsequence};\qquad
\text{(b)}\ \ \langle\Omega,e^{\Xi^{\rm ren}_K}\Omega\rangle\to+\infty .
```
For $`v=1`$, (b) holds for every sequence $`r_K`$, with the expectation equal to $`+\infty`$ for $`K\ge K_0`$.*

</div>

<div class="proof">

*Proof.* If (a) fails, $`\Xi^{\rm ren}_K\ge-M`$ for all large $`K`$, so $`r_K\ge-E_0(K)-M\to\infty`$ by Theorem C(ii). By Jensen’s inequality $`\langle\Omega,e^{\Xi^{\rm ren}_K}\Omega\rangle\ge e^{\langle\Omega,\Xi^{\rm ren}_K\Omega\rangle}=e^{r_K}`$. The last sentence is Proposition 6.2. ◻

</div>

In words: a constant large enough to restore the focusing inequality $`\Xi\ge0`$ makes the vacuum clock reading infinite, and a constant small enough to leave it finite at low resolution leaves a focusing operator that is unbounded below in the limit.

## 6.4 The additivity law, and why the positive counterterm is an endpoint effect

Classically the focusing integral is additive under subdivision, $`\Xi_{[a,b]}=\Xi_{[a,c]}+\Xi_{[c,b]}`$; the integration of the Raychaudhuri equation (S 3.26) rests on this. The normal-ordered operators inherit it exactly, because their kernels (14) are integrals over the interval. A family of constant counterterms $`r_K(a,b)`$ preserves it if and only if
``` math
\begin{equation}
\tag{25}
r_K(a,b)=r_K(a,c)+r_K(c,b)\qquad\text{for all }a<c<b .
\end{equation}
```
The bottom of the spectrum is superadditive, so $`\Delta_K(c)=E_0[\epsilon,1]-E_0[\epsilon,c]-E_0[c,1]\ge0`$; this much is exact. Numerically the defect grows linearly:

<div class="center">

| $`K`$             |    16 |    32 |     64 |    128 |    256 |
|:------------------|------:|------:|-------:|-------:|-------:|
| $`\Delta_K(0.4)`$ | 33.06 | 65.96 | 132.05 | 264.13 | 528.63 |
| $`\Delta_K(0.7)`$ | 25.99 | 51.71 | 103.50 | 207.54 | 415.62 |

</div>

that is $`\Delta_K(0.4)\approx2.06K`$ and $`\Delta_K(0.7)\approx1.62K`$ (units $`1/s_p`$). Strict positivity and linear growth of $`\Delta_K`$ are numerical statements. If they hold, the minimal positive choice $`r_K=-E_0`$ violates (25), and an additive family that keeps every segment operator non-negative must pay a cost of order $`K`$ at each interior division point. This is consistent with Lemma 3.1, where the non-decaying part of the pair kernel is a pure boundary term.

## 6.5 No local bilinear counterterm at the cap

One may try an operator counterterm localised at the cap. A local bilinear expression in the field and finitely many derivatives at $`w=\epsilon`$ contributes to the pair kernel a term $`P(n,m)/(s_p\sqrt{nm})`$, where $`P`$ is a polynomial: the $`k`$-th derivative of the annihilation part of $`\chi`$ at $`\epsilon`$ is $`\sum_n(i\alpha n)^kc_n`$.

<div id="prop:local" class="proposition">

**Proposition 6.4**. *For every polynomial $`P`$ in two variables, $`\displaystyle\sum_{n,m\ge1}\Big|\mathcal B_{nm}-\frac{P(n,m)}{s_p\sqrt{nm}}\Big|^2=\infty`$. No local bilinear counterterm at the cap with cutoff-independent coefficients makes the integrated pair kernel Hilbert–Schmidt.*

</div>

The proposition excludes a fixed polynomial counterterm only. It does not exclude counterterms whose coefficients depend on the cutoff, or non-local ones; the kernel $`\mathcal B`$ itself is such a non-local counterterm.

<div class="proof">

*Proof.* By Lemma 3.4, $`s_p\sqrt{nm}\,\mathcal B_{nm}=\kappa\,nm/(n+m)+\rho_{nm}`$ with $`\kappa=-i\alpha(1-\epsilon)/(4\epsilon)\ne0`$ and $`|\rho_{nm}|\le c\,(1+nm/(n+m)^2)`$. Sum over the block $`R\le n,m<2R`$. The remainder contributes $`O(1)`$ to the block sum of $`|\cdot|^2/(nm)`$. If $`P`$ has degree $`d\ge2`$ with top-degree part $`P_d\ne0`$, the block sum of $`|P(n,m)|^2/(nm)`$ equals $`R^{2d}\big[\int_1^2\!\!\int_1^2|P_d(x,y)|^2\frac{dx\,dy}{xy}+o(1)\big]`$, which dominates the contribution of $`\kappa\,nm/(n+m)`$, of order $`R^2`$, and tends to infinity. If $`d\le1`$, it is $`R^2\int_1^2\!\!\int_1^2|\kappa\frac{xy}{x+y}-p_1x-p_2y|^2\frac{dx\,dy}{xy}+O(R)`$, and the integral is positive because $`xy/(x+y)`$ is not a linear function. ◻

</div>

## 6.6 Smooth windows: the pinned cap amplitude

A smooth switch-on of the focusing integrand removes the end-point pair kernel, but not every obstruction. Let $`h\in C_c^\infty((\epsilon,1))`$, $`h\ge0`$, $`h\ne0`$, and let $`\Xi^{(h)}=\int h\,y^2dw`$, with kernels (14) in which $`\int_a^b`$ is replaced by $`\int h\,\cdot\,dw`$; write $`B^{(h)}`$ for its pair kernel.

<div id="prop:smooth" class="proposition">

**Proposition 6.5** (Smoothing does not remove the pinned amplitude). *There are $`c_h=\frac14\int h(w)\,w^{-3}dw>0`$ and, for every $`N`$, constants $`C_N`$ such that
``` math
s_p\sqrt{nm}\,B^{(h)}_{nm}=c_h+\rho_n+\rho_m+\rho_{nm},\qquad|\rho_n|\le C_Nn^{-N},\quad|\rho_{nm}|\le C_N(n+m)^{-N}.
```
Consequently $`B^{(h)}`$ is not Hilbert–Schmidt: each dyadic block $`R<n,m\le2R`$ contributes $`\frac{c_h^2}{s_p^2}(\ln2)^2(1+o(1))`$ to $`\|B^{(h)}\|_{\mathrm{HS}}^2`$. The normal-ordered smoothed focusing form is therefore not an operator on any domain containing the vacuum: the two-particle component of $`:\!\Xi^{(h)}_K\!:\Omega`$ has norm $`\sqrt2\|B^{(h)}_K\|_{\mathrm{HS}}`$, and $`s_p^2\|B^{(h)}_K\|_{\mathrm{HS}}^2=c_h^2H_K^2+O(H_K)`$ with $`H_K=\sum_{n\le K}1/n`$, because $`\sum_n|\rho_n|/n<\infty`$ and $`\rho_{nm}`$ is absolutely summable with weight $`1/(nm)`$.*

</div>

<div class="proof">

*Proof.* By (11), $`f_n=\big[(i\alpha n-\tfrac1w)e^{i\theta_n}+\tfrac1w\big]/(2\sqrt w)`$, so
``` math
4w\,f_nf_m=\big(i\alpha n-\tfrac1w\big)\big(i\alpha m-\tfrac1w\big)e^{i(\theta_n+\theta_m)}+\tfrac1w\big(i\alpha n-\tfrac1w\big)e^{i\theta_n}+\tfrac1w\big(i\alpha m-\tfrac1w\big)e^{i\theta_m}+\tfrac1{w^2}.
```
Multiply by $`h/(4w)`$ and integrate. The last term gives $`c_h`$. The middle terms are $`\int g_{n}(w)e^{i\alpha n(w-\epsilon)}dw`$ with $`g_n`$ smooth, compactly supported in $`(\epsilon,1)`$ and affine in $`n`$; $`N+1`$ integrations by parts give $`\rho_n=O(n^{-N})`$, and likewise $`\rho_m`$. The first term has an amplitude quadratic in $`(n,m)`$ and phase $`\alpha(n+m)(w-\epsilon)`$; $`N+2`$ integrations by parts give $`\rho_{nm}=O((n+m)^{-N})`$. Choose $`R_0`$ with $`|\rho_n|,|\rho_m|,|\rho_{nm}|\le c_h/6`$ for $`n,m\ge R_0`$; then $`|s_p\sqrt{nm}B^{(h)}_{nm}|\ge c_h/2`$ there, and the dyadic blocks with $`R\ge R_0`$ contribute at least $`\frac{c_h^2}{4s_p^2}\big(\sum_{R<n\le2R}\frac1n\big)^2\ge\frac{c_h^2}{16s_p^2}`$ each; their sum diverges. The asymptotic value of a block follows from the same expansion. The last statement is the computation in the proof of Proposition 6.1. ◻

</div>

The constant $`c_h`$ comes from the non-oscillating term $`1/w^2`$, that is from the profile $`\chi(\epsilon)/(2w^{3/2})`$ of the pinned cap amplitude in $`y=y_\chi+\chi(\epsilon)/(2w^{3/2})`$ (§2): $`\Xi^{(h)}`$ contains $`c_h\,\chi(\epsilon)^2`$, and $`\chi(\epsilon)`$ has infinite variance in the Fock vacuum (Lemma 2.1(c)). If $`x`$ is replaced by the periodic field $`\chi`$, so that the pinned amplitude is absent, the same kernel decays faster than any power and is Hilbert–Schmidt. At $`\epsilon=0.1`$, with $`h`$ a standard bump on $`[0.3,0.8]`$, $`c_h=0.2063`$, the deviation $`|s_p\sqrt{nm}B^{(h)}_{nm}-c_h|`$ is below $`8.3\times10^{-6}`$ for $`128<n,m\le256`$, and each dyadic block carries $`c_h^2(\sum1/n)^2`$ to six digits, while the kernel built from $`\chi`$ has $`\|B\|_{\mathrm{HS}}^2=3.366`$ at $`K=64`$ and $`K=256`$ (`check_revision.py`).

The proposition concerns the normal-ordered quadratic form only. It does not show that the smoothed Wick-ordered clock is completely singular: the null sequence of Theorem D needs a pair kernel whose coherent sum against vectors of vanishing weighted norm stays bounded away from zero while $`\langle\Psi,(D\otimes D)\Psi\rangle=\sum_{n,m}nm|y_{nm}|^2\to0`$, and for the rank-one kernel $`c_h/(s_p\sqrt{nm})`$ this fails, since $`\big|\sum_{n,m}y_{nm}/\sqrt{nm}\big|^2\le\zeta(2)^2\sum_{n,m}nm\,|y_{nm}|^2`$.

*Four mechanisms.* The results of this paper separate four sources of ultraviolet trouble, and a repair aimed at one leaves the others in place:

<div class="center">

| Mechanism | Consequence | Where |
|:---|:---|:---|
| local roughness | unsubtracted focusing diverges on every state | Theorems A, B |
| sharp end points | pair kernel of size $`\sqrt{nm}/(n+m)`$: linear descent of the normal-ordered ground value; complete singularity of the Wick-ordered clock | Theorems C, D |
| pinned cap amplitude | pair kernel $`c_h/\sqrt{nm}`$ survives smoothing: residual domain obstruction for the normal-ordered form | Proposition 6.5 |
| angular proliferation | ground subtraction of the cap cost diverges in the sum over harmonics | Theorem G |

</div>

## 6.7 Relation to quantum energy inequalities

For a chiral boson and a smooth sampling function $`g`$, the normal-ordered square of the current smeared with $`g^2`$ is bounded below by a fixed multiple of $`-\|g'\|^2_{L^2}`$ (Fewster & Hollands, 2005, Theorem 4.1, for the stress tensor of a conformal field theory), and the source’s (S D.28) writes the corresponding positive quantity as $`E_g=\int g^2\langle:\!\widehat\sigma^2\!:\rangle+\tfrac{c_f}{2}\|\partial_ug\|_2^2`$. If the indicator of $`[a,b]`$ is smoothed over the shortest wavelength resolved by $`K`$ modes, of order $`1/K`$, then $`\|g'\|^2`$ is of order $`K`$. Theorem C shows that linear growth is what happens for the sharp window, with matching upper and lower bounds on the whole generator. The focusing field $`y`$ is not exactly the current: it also contains the pinned amplitude, which Proposition 6.5 shows is not tamed by smoothing. In the framework of Hollands and Wald (2001) the Wick square of the current is an operator-valued distribution and an indicator function is not an admissible test function for it; by Proposition 6.5 the pinned $`:\!y^2\!:`$ is not one in the vacuum-domain sense even for smooth tests.

## 6.8 What this section shows, and what it does not

<div class="center">

| Claim | Status |
|:---|:---|
| The lowest eigenvalue of $`:\!\Xi_K\!:`$ tends to $`-\infty`$, at least linearly in $`K`$; on $`[\epsilon,1]`$ at most linearly | proved (Theorem C) |
| The form $`:\!\Xi\!:`$ on $`\mathcal D`$ is not the form of an operator defined on $`\mathcal D`$ | proved (Proposition 6.1) |
| For large $`K`$ no finite-particle vector lies in the form domain of $`e^{:\Xi_K(1):+r}`$ | proved (Proposition 6.2) |
| No constant counterterm gives both $`\Xi^{\rm ren}\ge0`$ and a finite vacuum clock | proved (Corollary 6.3) |
| No cutoff-independent local bilinear cap counterterm makes $`\mathcal B`$ Hilbert–Schmidt | proved (Proposition 6.4) |
| With a smooth window the pair kernel is still not Hilbert–Schmidt | proved (Proposition 6.5) |
| The integrated normal-ordered clock diverges on finite-particle vectors | not shown |
| Cutoff-dependent or non-local counterterms fail | not shown |
| No self-adjoint operator, on some other domain or in another representation, has the formal expression $`:\!\Xi\!:`$ | not shown |
| No clock based on normal ordering can exist | not shown |

</div>

A self-adjoint operator need not be bounded below, and the exponential of any self-adjoint operator is a positive operator, so unboundedness below is not by itself an obstruction, and these results do not exclude every self-adjoint realisation. What is established is that normal ordering does not provide the required clock with the specified domain and physical properties: by Corollary 6.3 the focusing inequality and a finite reading on the Fock vacuum cannot be kept together by a constant counterterm, and additivity fails as well if the numerical growth of the defect in §6.4 holds.

# 7. Theorem D: the Wick-ordered clock form is completely singular

> **Assumes:** Lemmas 3.1 and 3.3. **Delivers:** the Wick-ordered clock is a well-defined positive quadratic form on finite-particle vectors with vacuum reading $`1-\epsilon`$; it is not closable; its regular part is zero. **Mechanism:** the cap pair kernel (19).

## 7.1 Why Wick ordering is the natural last resort

Wick ordering of the whole exponential (18) avoids both earlier failures at once. There is no zero-point constant, so the vacuum reading is exactly classical. And $`:\!e^{\Xi}\!:=e^X\Gamma(1+A)e^{X^\dagger}`$ is manifestly non-negative as a form, because $`A\ge0`$. Under the identification discussed in §1.3 it is also what covariant normal ordering (Freidel & Kirklin, 2026) gives in this model. When the pair kernel $`B`$ is Hilbert–Schmidt with $`\|2B\|<1`$, the vector $`e^X\Omega`$ exists (§2.4), and Wick-ordered exponentials of this kind are the normal forms of implementers of Bogoliubov transformations (cf. Ruijsenaars, 1978). By Lemma 3.1 the pair kernel here satisfies neither condition, and the question is whether the positive form nevertheless belongs to an operator.

## 7.2 The form

For $`\varphi,\psi\in\mathcal D`$ define
``` math
\begin{equation}
\tag{26}
q(\varphi,\psi)=\int_\epsilon^1\big\langle e^{X(v)^\dagger}\varphi,\ \Gamma\big(1+A(v)\big)\,e^{X(v)^\dagger}\psi\big\rangle\,dv,\qquad q[\psi]=q(\psi,\psi),
\end{equation}
```
with $`X(v)^\dagger=\sum_{n,m}B_{nm}(v)a_na_m`$. On $`\mathcal D`$ every ingredient is a finite sum: $`X^\dagger`$ lowers the particle number and involves only the finitely many modes present in $`\psi`$, and $`\Gamma(1+A)`$ enters through finitely many matrix elements of $`A`$.

<div id="lem:q" class="lemma">

**Lemma 7.1** (Properties of $`q`$). *(a) $`q`$ does not depend on a mode cutoff: if $`\varphi,\psi`$ involve only the first $`K`$ modes, the Wick-ordered clock built from any $`K'\ge K`$ modes has the matrix element $`q(\varphi,\psi)`$. (b) $`q\ge0`$ and $`q[\Omega]=1-\epsilon`$. (c) There are a Hilbert space $`\mathcal G`$ and a linear map $`T:\mathcal D\to\mathcal G`$ with $`q[\psi]=\|T\psi\|^2`$, namely
``` math
\begin{gather*}
\mathcal G=L^2\big((\epsilon,1);\,\Gamma_s(\ell^2\oplus L^2(\epsilon,1))\big),\qquad(T\psi)(v)=\Gamma\big(J(v)\big)\,e^{X(v)^\dagger}\psi,\\
J(v)c=c\oplus\sqrt{2/s_p}\,\mathbf 1_{[\epsilon,v]}F_c .
\end{gather*}
```
(d) For a two-particle vector $`\psi=\frac1{\sqrt2}\sum_{n,m}\psi_{nm}a_n^\dagger a_m^\dagger\Omega`$ with $`\psi_{nm}`$ symmetric,
``` math
\begin{gather*}
(T\psi)(v)=\sqrt2\,\beta_\psi(v)\,\Omega\ \oplus\ J(v)^{\otimes2}\psi,\qquad\beta_\psi(v)=\sum_{n,m}B_{nm}(v)\psi_{nm},\\
\|J(v)^{\otimes2}\psi\|^2=\langle\psi,(1+A(v))^{\otimes2}\psi\rangle .
\end{gather*}
```*

</div>

<div class="proof">

*Proof.* (a) Modes above $`K`$ are annihilated by $`X^\dagger`$ on such vectors, and $`\langle\varphi,S^{\otimes k}\psi\rangle`$ involves only the compression of $`S`$ to the first $`K`$ modes; the entries $`A_{mn},B_{nm}`$ do not depend on the cutoff. (b) Each integrand is $`\|\Gamma(J)e^{X^\dagger}\psi\|^2`$, and $`e^{X^\dagger}\Omega=\Omega`$. (c) By (15), $`J(v)^\dagger J(v)=1+A(v)`$, so $`\Gamma(1+A)=\Gamma(J)^\dagger\Gamma(J)`$. (d) $`X^\dagger\psi=\frac1{\sqrt2}\sum B_{nm}\psi_{kl}(\delta_{mk}\delta_{nl}+\delta_{ml}\delta_{nk})\Omega=\sqrt2\beta_\psi\Omega`$, and $`e^{X^\dagger}\psi=\psi+X^\dagger\psi`$. ◻

</div>

A positive form $`\psi\mapsto\|T\psi\|^2`$ is *closable* if $`\psi_k\to0`$ and $`T(\psi_k-\psi_l)\to0`$ imply $`T\psi_k\to0`$; this is the condition under which the form extends to a closed form and so determines a self-adjoint operator (Kato, 1995, Ch. VI; Reed & Simon, 1980, §VIII.6). Every positive form has a largest closable form below it, its *regular part* (Simon, 1978). We use only the elementary statement proved below: every closable positive form $`q'\le q`$ on $`\mathcal D`$ vanishes. It holds when every vector of $`\mathcal D`$ is a limit of vectors $`\psi_k\in\mathcal D`$ with $`q[\psi_k]\to0`$, and we then say that $`q`$ is *completely singular*.

*Lower semicontinuity.* If $`q'`$ is closable, its closure is $`\psi\mapsto\|S\psi\|^2`$ for a closed operator $`S`$. If $`\psi_k\to\psi`$ and $`\liminf\|S\psi_k\|<\infty`$, choose a subsequence along which $`\|S\psi_k\|`$ tends to the $`\liminf`$ and, passing to a further subsequence, $`S\psi_k`$ converges weakly to some $`\phi`$. The graph of $`S`$ is closed and convex, hence weakly closed, so $`S\psi=\phi`$ and $`\|S\psi\|\le\liminf\|S\psi_k\|`$.

## 7.3 The theorem

For $`M\ge0`$ and $`K>M`$ let
``` math
\begin{equation}
\tag{27}
Y_{M,K}=\frac{1}{\sqrt2}\sum_{M<n,m\le K}\frac{c_{M,K}}{\sqrt{nm}\,(n+m)}\,a_n^\dagger a_m^\dagger,\qquad c_{M,K}=\Big[\sum_{M<n,m\le K}\frac{1}{(n+m)^2}\Big]^{-1},
\end{equation}
```
and $`\Psi_K=Y_{0,K}\Omega`$, $`c_K=c_{0,K}`$.

<div id="thm:D" class="mainthm">

**Theorem D** (The Wick-ordered clock form). *(i) (Not closable.) As $`K\to\infty`$:*

1.  *$`c_K\le\big(\ln(K+2)-\pi^2/6\big)^{-1}\to0`$ and $`\|\Psi_K\|\le(\pi^2/12)\,c_K\to0`$;*

2.  *$`\langle\Psi_K,(D\otimes D)\Psi_K\rangle=c_K`$, and $`\int_\epsilon^1\langle\Psi_K,(1+A(v))^{\otimes2}\Psi_K\rangle\,dv\le(1-\epsilon)(1+C_A)^2c_K\to0`$;*

3.  *$`\beta_{\Psi_K}\to\beta_0`$ in $`L^2(\epsilon,1)`$, with $`\|\beta_{\Psi_K}-\beta_0\|_{L^2}\le c_K\sqrt{1-\epsilon}\,\Big[\dfrac{\alpha}{4s_p\epsilon}\sqrt{\tfrac{\pi^2}{6}-1}+\dfrac{17\,\zeta(3)}{4\epsilon^2s_p}\Big]`$.*

*Hence $`\Psi_K\to0`$ while $`T\Psi_K\to\sqrt2\,\beta_0\,T\Omega\ne0`$ in $`\mathcal G`$, and $`q[\Psi_K]\to2|\beta_0|^2(1-\epsilon)=\dfrac{\pi^2}{2s_p^2\epsilon^2(1-\epsilon)}>0`$. The map $`T`$ and the form $`q`$ are not closable.*

*(ii) (Regular part zero.) Let $`\psi\in\mathcal D`$ involve only modes $`n\le M`$, and put $`t=-1/(\sqrt2\beta_0)`$. Then
``` math
\psi_K=\psi+t\,Y_{M,K}\,\psi\ \longrightarrow\ \psi\qquad\text{and}\qquad q[\psi_K]\ \longrightarrow\ 0\qquad(K\to\infty).
```
Consequently $`q`$ is completely singular: every closable positive form below $`q`$ vanishes on $`\mathcal D`$, so its regular part is zero.*

</div>

The theorem concerns the Fock realisation of Section 2: the Wick ordering and the vector space $`\mathcal D`$ are defined by its vacuum.

*Idea of the proof.* (i) The cap pair kernel (19) annihilates a pair of quanta in modes $`n,m`$ into the vacuum with amplitude $`\beta_0\sqrt{nm}/(n+m)`$, which does not decay at high frequency. Spread a two-particle vector thinly over very many pairs, with coefficients proportional to $`1/(\sqrt{nm}(n+m))`$. Its norm is small. The number-conserving part of the clock, which by Lemma 3.3 is controlled by $`D\otimes D`$, also sees it as small, because $`\sum nm\cdot\frac{1}{nm(n+m)^2}`$ diverges only logarithmically and the normalisation $`c_K`$ beats it. But the amplitudes for annihilating the pairs add coherently: $`\sum\frac{\sqrt{nm}}{n+m}\cdot\frac{c_K}{\sqrt{nm}(n+m)}=1`$ exactly. The vacuum component of $`T\Psi_K`$ therefore stays equal to $`\sqrt2\beta_0`$, up to an oscillating part and a remainder that vanish in $`L^2(dv)`$.

\(ii\) Do the same on top of an arbitrary vector $`\psi`$, using only modes above those that $`\psi`$ occupies. The added pair is annihilated coherently and gives back $`\sqrt2\beta_0`$ times whatever $`T`$ does to $`\psi`$. The only new terms are contractions between a quantum of $`\psi`$ and a quantum of the pair, and these are small because the pair kernel between a fixed low mode $`n`$ and a high mode $`m`$ decays like $`m^{-1/2}`$. With $`t\sqrt2\beta_0=-1`$ the two contributions to $`T\psi_K`$ cancel.

<div class="proof">

*Proof of (i).* (a) Grouping by $`p=n+m`$, $`\sum_{n,m\le K}(n+m)^{-2}\ge\sum_{p=2}^{K+1}(p-1)/p^2\ge\ln(K+2)-\pi^2/6`$. Since $`(n+m)^2\ge4nm`$, $`\|\Psi_K\|^2=c_K^2\sum\frac{1}{nm(n+m)^2}\le\frac{c_K^2}{4}\zeta(2)^2`$.

\(b\) $`\langle\Psi_K,(D\otimes D)\Psi_K\rangle=c_K^2\sum_{n,m\le K}(n+m)^{-2}=c_K`$. Lemma 3.3 and $`1\le D`$ give $`1+A(v)\le(1+C_A)D`$ as forms, and for positive operators $`0\le S\le S'`$ implies $`S\otimes S\le S'\otimes S'`$.

\(c\) Insert (19). The cap term gives $`\beta_0c_K\sum(n+m)^{-2}=\beta_0`$ exactly. The oscillating term gives
``` math
\frac{i\alpha c_K}{4s_pv}\sum_{p=2}^{2K}\frac{N_p}{p^2}\,e^{i\alpha p(v-\epsilon)},\qquad N_p=\#\{(n,m):n+m=p,\ n,m\le K\}\le p-1 .
```
The exponentials are orthogonal on $`(\epsilon,1)`$ with squared norm $`1-\epsilon`$, and $`1/v\le1/\epsilon`$, so its $`L^2`$ norm is at most $`\frac{\alpha c_K}{4s_p\epsilon}\big[(1-\epsilon)\sum_{p\ge2}p^{-2}\big]^{1/2}`$. The remainder is bounded pointwise by $`\frac{17}{8\epsilon^2s_p}c_K\sum\frac{1}{nm(n+m)}=\frac{17}{8\epsilon^2s_p}c_K\cdot2\zeta(3)`$.

By Lemma 7.1(d), $`T\Psi_K=\sqrt2\beta_{\Psi_K}\Omega\oplus J^{\otimes2}\Psi_K`$. The second component tends to zero in $`\mathcal G`$ by (b) and the first tends to $`\sqrt2\beta_0\Omega`$ by (c); and $`(T\Omega)(v)=\Omega`$. ◻

</div>

*The cancellation in one line.* For $`\psi`$ supported in the modes $`n\le M`$ and $`Y=Y_{M,K}`$, Steps 2–4 below show
``` math
T(\psi+tY\psi)(v)=\big(1+\sqrt2\,t\,\beta_Y(v)\big)\,(T\psi)(v)+\mathcal E_K(v),\qquad\beta_Y\to\beta_0\ \text{in }L^2(\epsilon,1),\qquad\|\mathcal E_K\|_{\mathcal G}=O\big(\sqrt{c_{M,K}}\big),
```
so the choice $`t=-1/(\sqrt2\beta_0)`$ cancels the leading term while $`\|tY\psi\|=O(c_{M,K})`$.

<div class="proof">

*Proof of (ii).* Write $`Y=Y_{M,K}`$, $`c=c_{M,K}`$, $`y_{kl}=c/(\sqrt{kl}(k+l))`$ and $`H=\{M+1,\dots,K\}`$. Let $`\psi`$ have at most $`N`$ quanta. All constants below depend on $`\psi`$, $`M`$, $`N`$, $`\epsilon`$, $`s_p`$ but not on $`K`$.

*Step 0: $`c\to0`$.* The number of pairs $`(k,l)\in H^2`$ with $`k+l=p`$ is $`p-2M-1`$ for $`2M+2\le p\le K+M+1`$, so $`\sum_{H^2}(k+l)^{-2}\ge\sum_p\frac1p-(2M+1)\sum_p\frac1{p^2}\ge\ln\frac{K+M+2}{2M+2}-1`$.

*Step 1: $`\|Y\psi\|\to0`$.* The modes of $`Y`$ and of $`\psi`$ are disjoint, so $`Y\psi=\psi\otimes Y\Omega`$ in the factorisation of Fock space into low and high modes, and $`\|Y\psi\|=\|\psi\|\,\|Y\Omega\|\le(\pi^2/12)\,c\,\|\psi\|`$ as in (i)(a).

*Step 2: commuting $`Y`$ through $`e^{X^\dagger}`$.* From $`[a_na_m,a_k^\dagger a_l^\dagger]=\delta_{mk}(a_l^\dagger a_n+\delta_{nl})+\delta_{ml}(a_k^\dagger a_n+\delta_{nk})+\delta_{nk}a_l^\dagger a_m+\delta_{nl}a_k^\dagger a_m`$ one finds
``` math
\begin{align*}
[X^\dagger,Y]&=\sqrt2\,\beta_Y+R_1,& \beta_Y(v)&=\sum_{k,l\in H}B_{kl}(v)\,y_{kl},& R_1&=2\sqrt2\sum_{n}\sum_{l\in H}(By)_{nl}\,a_l^\dagger a_n,\\
[X^\dagger,R_1]&=R_2,& (By)_{nl}&=\sum_{m\in H}B_{nm}y_{ml},& R_2&=4\sqrt2\sum_{n,p}(ByB)_{np}\,a_pa_n,
\end{align*}
```
with $`(ByB)_{np}=\sum_{l\in H}(By)_{nl}B_{lp}`$, and $`[X^\dagger,R_2]=0`$. Hence, on $`\mathcal D`$,
``` math
e^{X^\dagger}Y=\big(Y+\sqrt2\beta_Y+R_1+\tfrac12R_2\big)e^{X^\dagger}.
```
Put $`\phi_v=e^{X(v)^\dagger}\psi`$. It involves only modes $`\le M`$ and at most $`N`$ quanta, $`\sup_v\|\phi_v\|<\infty`$, and $`\Gamma(J(v))\phi_v=(T\psi)(v)`$. Therefore
``` math
\begin{equation}
\tag{28}
T(Y\psi)(v)=\sqrt2\,\beta_Y(v)\,(T\psi)(v)+\Gamma(J)\,Y\phi_v+\Gamma(J)R_1\phi_v+\tfrac12\Gamma(J)R_2\phi_v ,
\end{equation}
```
and in $`R_1\phi_v`$, $`R_2\phi_v`$ only the terms with $`n,p\le M`$ survive.

*Step 3: the three error terms.* Let $`C=1+C_A`$, so that $`\Gamma(J)^\dagger\Gamma(J)=\Gamma(1+A)\le\Gamma(CD)`$, and $`\Gamma(CD)`$ is diagonal in the occupation-number basis, with $`\Gamma(CD)\le(CM)^N`$ on vectors with modes $`\le M`$ and at most $`N`$ quanta.

First, $`\|\Gamma(J)Y\phi_v\|^2\le\langle Y\phi_v,\Gamma(CD)Y\phi_v\rangle=\langle Y\Omega,(CD)^{\otimes2}Y\Omega\rangle\,\langle\phi_v,\Gamma(CD)\phi_v\rangle=C^2c\,\langle\phi_v,\Gamma(CD)\phi_v\rangle`$, since $`\sum_{H^2}kl\,y_{kl}^2=c^2\sum_{H^2}(k+l)^{-2}=c`$.

Second, for $`n\le M<m`$ Lemma 3.1 gives $`|B_{nm}(v)|\le b_1/\sqrt m`$ with $`b_1=\frac1{s_p}\big[\frac{\alpha\sqrt M}{2\epsilon}+\frac{17}{8\epsilon^2}\big]`$, because $`\sqrt{nm}/(n+m)\le\sqrt{n/m}`$. Hence, for $`n\le M`$ and $`l\in H`$,
``` math
|(By)_{nl}|\le\frac{b_1c}{\sqrt l}\sum_{m\ge1}\frac{1}{m(m+l)}\le\frac{b_1c\,(1+\ln l)}{l^{3/2}},\quad|(ByB)_{np}|\le b_1^2c\sum_{l\ge1}\frac{1+\ln l}{l^2}\le3\,b_1^2c\ \ (n,p\le M).
```
The vector $`R_1\phi_v`$ is a sum over $`l\in H`$ of mutually orthogonal vectors $`a_l^\dagger\phi^{(l)}`$ with $`\phi^{(l)}=2\sqrt2\sum_{n\le M}(By)_{nl}a_n\phi_v`$, so
``` math
\|\Gamma(J)R_1\phi_v\|^2\le\sum_{l\in H}Cl\,(CM)^N\|\phi^{(l)}\|^2\le8NM^2C(CM)^Nb_1^2c^2\|\phi_v\|^2\sum_{l\ge1}\frac{(1+\ln l)^2}{l^2},
```
and the last sum is less than $`6`$. Third, $`\|\tfrac12\Gamma(J)R_2\phi_v\|\le(CM)^{N/2}\cdot2\sqrt2\,M^2\cdot3b_1^2c\cdot N\|\phi_v\|`$. All three are bounded by a constant times $`\sqrt c`$, uniformly in $`v`$.

*Step 4: the main term.* $`\beta_Y\to\beta_0`$ in $`L^2(\epsilon,1)`$, with the bound of (i)(c) and $`c`$ in place of $`c_K`$: the cap term of (19) gives $`\beta_0\,c\sum_{H^2}(k+l)^{-2}=\beta_0`$ exactly, and the other two terms are estimated as before, the sums over $`H`$ being bounded by the sums over all modes. Since $`\sup_v\|(T\psi)(v)\|<\infty`$, $`\|(\beta_Y-\beta_0)\,T\psi\|_{\mathcal G}\le\sup_v\|(T\psi)(v)\|\,\|\beta_Y-\beta_0\|_{L^2}\to0`$.

*Conclusion.* By (28), $`T(Y\psi)\to\sqrt2\beta_0\,T\psi`$ in $`\mathcal G`$, so $`T\psi_K=T\psi+tT(Y\psi)\to(1+\sqrt2\,t\beta_0)T\psi=0`$, while $`\psi_K\to\psi`$ by Step 1. If $`q'\le q`$ is a closable positive form on $`\mathcal D`$, its closure is a closed form and closed positive forms are lower semicontinuous (the paragraph before the theorem), so $`q'[\psi]\le\liminf q'[\psi_K]\le\lim q[\psi_K]=0`$. ◻

</div>

## 7.4 Consequences

<div id="cor:noop" class="corollary">

**Corollary 7.2** (No operator). *(i) There is no positive self-adjoint operator $`U`$ with $`\mathcal D\subseteq\mathrm{Dom}(U^{1/2})`$ and $`\|U^{1/2}\psi\|^2=q[\psi]`$ on $`\mathcal D`$. (ii) There is no symmetric operator $`U`$ with $`\mathcal D\subseteq\mathrm{Dom}(U)`$ and $`\langle\psi,U\psi\rangle=q[\psi]`$ on $`\mathcal D`$. (iii) If $`U\ge0`$ is self-adjoint with $`\mathcal D\subseteq\mathrm{Dom}(U^{1/2})`$ and $`\|U^{1/2}\psi\|^2\le q[\psi]`$ on $`\mathcal D`$, then $`U=0`$. (iv) The functional $`\varphi\mapsto q(\varphi,\Omega)`$ is unbounded on $`\mathcal D`$: its supremum over unit two-particle vectors in the first $`K`$ modes is $`\sqrt2\,\|\mathcal B_K\|_{\mathrm{HS}}\sim\sqrt{2\kappa_1}\,|\beta_0|(1-\epsilon)\,K`$.*

</div>

<div class="proof">

*Proof.* (i) The form of a positive self-adjoint operator is closed, and a restriction of a closed form is closable. (ii) The form of a positive symmetric operator is closable (Reed & Simon, 1975, Theorem X.23). (iii) The form $`\psi\mapsto\|U^{1/2}\psi\|^2`$ on $`\mathcal D`$ is closable and lies below $`q`$, so it vanishes on $`\mathcal D`$ by Theorem D(ii); $`U^{1/2}`$ is closed and vanishes on a dense subspace, hence everywhere. (iv) For a two-particle $`\varphi`$, Lemma 7.1(d) gives $`q(\varphi,\Omega)=\sqrt2\sum\overline{\mathcal B_{nm}\varphi_{nm}}`$; apply Lemma 3.4. ◻

</div>

Part (iv) is the form in which the vacuum fails to be in the domain of any operator realisation. It is stated for the form, because with $`K`$ modes the vector $`:\!e^{\Xi_K}\!:\Omega=e^{X_K}\Omega`$ exists only while $`\|2B_K\|<1`$ (§2.4).

<div id="cor:relax" class="corollary">

**Corollary 7.3** (No vector has a stable clock reading). *For every $`\psi\in\mathcal D`$ and every $`\eta>0`$ there is $`\psi'\in\mathcal D`$ with $`\|\psi'-\psi\|<\eta`$ and $`q[\psi']<\eta`$. In particular there are unit vectors $`\Omega_K\to\Omega`$ with $`q[\Omega_K]\to0`$, although $`q[\Omega]=1-\epsilon`$.*

</div>

This is the sharpest way to state the result physically. The Wick-ordered clock assigns the flat-space reading $`1-\epsilon`$ to the vacuum, and a definite finite reading to every finite-particle state, but arbitrarily close to each of these states in Hilbert-space norm there are states whose reading is arbitrarily close to zero, below the classical minimum. No reading is stable under small perturbations of the state, and any operator that lies below the Wick-ordered clock as a form is zero.

## 7.5 Numerical illustration, and the scale at which the effect appears

The proof predicts convergence at the rate $`c_K\sim1/\ln K`$, which is slow but visible (`check_closability.py`, `check_singular.py`; Figure 2D). At $`\epsilon=0.1`$, $`s_p=1`$, where $`2|\beta_0|^2(1-\epsilon)=548.3`$, the sequence of part (i) gives

<div class="center">

| $`K`$ | $`\|\Psi_K\|`$ | $`\dfrac{\|\beta_{\Psi_K}-\beta_0\|}{\|\beta_0\|}`$ | $`2\|\beta_{\Psi_K}\|^2`$ | two-particle part | $`\min_tq[\Omega+t\Psi_K]`$ |
|---:|:--:|:--:|:--:|:--:|:--:|
| 8 | 0.479 | 0.604 | 252.4 | 1758.9 | 0.790 |
| 32 | 0.267 | 0.435 | 325.1 | 1459.6 | 0.738 |
| 128 | 0.179 | 0.320 | 373.9 | 1188.0 | 0.686 |
| 512 | 0.134 | 0.247 | 406.8 | 985.2 | 0.638 |
| 2048 | 0.107 | 0.199 | 429.9 | 836.8 | 0.595 |

</div>

The first two columns tend to zero in proportion to $`c_K`$. The two-particle part is large in absolute terms because $`1+A\approx56\,D`$ at $`s_p=1`$, but it decreases in proportion to $`c_K`$; its ratio to $`c_K`$ stays below $`5.8\times10^3`$, against the proved bound $`(1-\epsilon)(1+C_A)^2=2.4\times10^7`$. The last column is the lowest clock expectation on the line $`\Omega+t\Psi_K`$: at $`K=2048`$ an admixture of norm $`0.0017`$ lowers the reading from $`0.900`$ to $`0.595`$.

For part (ii), take $`\psi=e_1`$, for which $`q[e_1]=23.41`$, and $`\chi_K=e_1+\tau\,t\,Y_{1,K}e_1`$. At $`\tau=1`$ the vacuum-like component is cancelled and $`q[\chi_K]/\|\chi_K\|^2=401.0`$, $`204.5`$, $`123.6`$, $`84.2`$ at $`K=8`$, $`32`$, $`128`$, $`512`$, which is $`267`$–$`381`$ times $`c_{1,K}`$, as Step 3 predicts; it tends to zero like $`1/\ln K`$. The best admixture lowers the reading at every $`K`$, to $`17.74`$ at $`K=512`$ with norm $`6\times10^{-4}`$.

*Dependence on the pixel weight.* The vacuum component scales like $`1/s_p`$ and $`\|\Psi_K\|`$ does not depend on $`s_p`$, so for a larger pixel the same sequence works more slowly. At $`K=2048`$ the lowest clock expectation on the line $`\Omega+t\Psi_K`$ is $`0.595`$, $`0.597`$ and $`0.668`$ for $`s_p=1`$, $`4`$ and $`100`$. The admixture in Corollary 7.3 has norm $`|t|\,\|\Psi_K\|`$ with $`|t|=\sqrt2\,s_p\epsilon(1-\epsilon)/\pi`$ and $`\|\Psi_K\|\sim0.74/\ln K`$, which is small only when $`\ln K\gg s_p\epsilon`$, far beyond any physical cutoff for a macroscopic pixel. Theorem D concerns whether the continuum clock exists as an operator, which is what (3) requires, not the size of the effect at accessible scales.

<div id="rem:cap" class="remark">

*Remark 7.4* (Where the obstruction sits). The term responsible is the $`v`$-independent cap pair kernel in (19). The pair kernel generated at the moving upper limit $`v`$ oscillates and is harmless after integration over $`v`$ in (26); the one generated at the fixed cap is not. A heuristic remark, not used anywhere: to first order in $`B`$ the transformation that would diagonalise $`:\!\Xi\!:`$ has pair block $`B_{nm}/(A_{nn}+A_{mm})\sim\sqrt{nm}/(n+m)^2`$, whose Hilbert–Schmidt norm diverges logarithmically, matching the computed growth of $`\|V_K\|^2_{\mathrm{HS}}`$ in Section 3; by Shale’s condition this suggests, without proving it, that the limiting transformation is not unitarily implementable on this Fock space.

</div>

![Figure 2](figure.png)

**Figure 2.** Numerical companions to the theorems, at $`\epsilon=0.1`$. Legends say for each curve whether it is a computed value, a proved bound or leading term, or a fitted coefficient. **A**: the normalised commutator $`|\hat\gamma_r|`$ of the admissible pair of Lemma 4.2 (computed) and its proved lower bound. **B**: lowest eigenvalue of the Weyl-ordered focusing operator on $`[\epsilon,1]`$ and the difference $`Z_K-E_0^W`$ (computed), the proved leading term of Theorem B, and the proved upper bound on $`Z_K-E_0^W`$. **C**: magnitude of the negative normal-ordered ground value (computed), the proved bounds of Theorem C(i), and the value in the Takagi trial state (computed). **D**: Theorem D, all computed: norm of $`\Psi_K`$, distance of the vacuum component from its limit, and the lowest value of the clock form reached near the vacuum and near a one-particle vector, relative to its value at that vector. **E**: one-particle count of the cap cost (computed), the proved constant of Theorem E, and the fitted $`E^3`$ coefficient. **F**: Theorem G, computed: squared Hilbert–Schmidt norm of the Bogoliubov block and scaled ground value of the cap cost for one harmonic of degree $`j`$.

# 8. Beyond the linearised sector

> **Status: conditional.** This section states a weak hypothesis under which the local obstruction (Theorem B) persists in a theory with both polarisations and their non-linear coupling, shows that its classical counterpart holds under two regularity assumptions, and says what is missing. The boundary obstructions (Theorems C, D, G) are not extended.

## 8.1 What changes

In the full theory the focusing operator is (S 4.22),
``` math
\widehat\Xi_y(v)=\frac14\int_\epsilon^vs\Big[(\partial_s\widehat z^1)^\dagger\partial_s\widehat z^1+(\partial_s\widehat z^2)^\dagger e^{2\widehat z^1}\partial_s\widehat z^2\Big]ds .
```
The source has ordered the second term so that it is manifestly non-negative. Positivity is therefore not in question, and
``` math
\begin{equation}
\tag{29}
\widehat\Xi_y(v)\ \ge\ \widehat\Xi^1_y(v)=\int_\epsilon^v\widehat y^1(w)^\dagger\,\widehat y^1(w)\,dw,\qquad\widehat y^1=\tfrac12\sqrt w\,\partial_w\widehat z^1,
\end{equation}
```
as forms. A divergence of $`\widehat\Xi^1`$ implies a divergence of $`\widehat\Xi`$. What the linearisation supplied in Sections 4 and 5 was not positivity but a commutator: the fact that $`[\widehat y(\hat e_1),\widehat y(\hat e_2)]`$ is a number of size $`1/r`$. In the full theory this commutator is an operator. The smeared fields make sense as before: for $`e=e_\psi`$, $`\widehat y^1(e_\psi)=-\tfrac12\int w\,\psi''(w)\,\widehat z^1(w)\,dw`$.

<div class="hypothesis">

**Hypothesis (H)**. For the state $`\omega`$ and the interval $`I`$: for pairs $`\hat e_1,\hat e_2`$ of Lemma 4.2 of width $`r`$ supported in $`I`$,
``` math
\frac1r\,\inf_{w_0}\big|\omega\big(i[\widehat y^1(\hat e_1),\widehat y^1(\hat e_2)]\big)\big|\ \longrightarrow\ \infty\qquad(r\to0).
```

</div>

In the linearised theory the left side is of order $`r^{-2}`$ for every state. Hypothesis (H) therefore holds unless the expected commutator of the shear, smeared at scale $`r`$, is smaller than its canonical value by more than two powers of $`r`$. It holds, for example, if the expected commutator is merely bounded away from zero.

<div id="prop:nonlinear" class="proposition">

**Proposition 8.1** (Conditional extension). *Assume (S1) and (H) for $`\omega`$ and $`I`$, and that $`\omega`$ has finite second moments of the fields involved. Then the Weyl-ordered form (24) of $`\widehat\Xi^1`$ on $`I`$ is $`+\infty`$ on $`\omega`$, and hence so is that of the full $`\widehat\Xi`$ of (S 4.22).*

</div>

<div class="proof">

*Proof.* Robertson’s inequality (1929) holds for any two symmetric operators: $`\omega(P^2)+\omega(Q^2)\ge|\omega(i[P,Q])|`$. Place $`n`$ pairs of width $`r=|I|/n`$ in $`I`$ as in the proof of Proposition 5.1. If $`\phi(r)`$ denotes the infimum in (H), the sum over the pairs is at least $`n\,\phi(|I|/n)=|I|\,\phi(r)/r\to\infty`$. ◻

</div>

Proposition 8.1 is a sufficient condition and nothing more. If (H) fails, nothing follows from this argument: (H) can fail because the commutator is small at some positions $`w_0`$, or because the ratio stays bounded only along a subsequence of scales, and in neither case does the proof say anything about the focusing form. A discrete spectrum of the area element of the kind proposed by Ciambelli, Freidel and Leigh (2024) is one setting in which the short-distance commutator could differ from its canonical value.

## 8.2 The classical counterpart of (H)

The source’s reduced bracket (S A.36) at fixed area element is
``` math
\{z^\alpha(v),z^\beta(w)\}=-\frac{\operatorname{sgn}(v-w)}{2\mathscr K(y)\,vw}\,\mathsf P^\alpha{}_\gamma(v,w)\,\mathsf g^{\gamma\beta}(z(w))+\mathsf k_\partial^{\alpha\beta}(v,w),
```
where $`\mathsf P(v,w)`$ is parallel transport in the target space along the curve $`z(\cdot)`$ and $`\mathsf k_\partial`$ is fixed by the conditions at the cuts and corners. For the target metric $`\mathrm{diag}(1,e^{2z^1})`$ one has $`\mathsf g^{11}=1`$, $`\mathsf g^{12}=0`$, and the transport equation gives $`\mathsf P^1{}_1(v,w)=1+\rho(v,w)`$ with $`\rho`$ and its first derivatives vanishing on the diagonal and $`|\rho(v,w)|\le\tfrac12\sup\big(e^{2z^1}(\partial z^2)^2\big)\,(v-w)^2`$. So the singular part of $`\{z^1,z^1\}`$ is exactly that of the linearised theory, on any background, up to the factor $`1+\rho`$.

*Regularity needed.* Two assumptions are used, and they are independent: (a) the background $`z`$ is $`C^1`$ along the generator, so that $`\rho\,\operatorname{sgn}(v-w)`$ has bounded mixed first derivatives $`\partial_v\partial_w`$ in the interior; and (b) the boundary kernel $`\mathsf k_\partial`$ has bounded mixed first derivatives in the interior. Assumption (b) does not follow from (a) and is not established in the source. Smearing with $`w\psi_1''/2`$ and $`w\psi_2''/2`$ and integrating by parts once in each variable, the contribution of these terms to $`\{y^1(e_1),y^1(e_2)\}`$ is bounded by a constant times $`\|\psi_1'\|_{L^1}\|\psi_2'\|_{L^1}=O(1)`$, while $`\|e_1\|\|e_2\|`$ is of order $`1/r`$. Hence, classically,
``` math
\{y^1(\hat e_1),y^1(\hat e_2)\}=\gamma(\hat e_1,\hat e_2)+O(r)\qquad\text{under (a) and (b)},
```
with $`\gamma`$ the linearised value of Lemma 4.1: under (a) and (b) the classical counterpart of (H) holds. (A merely bounded $`\mathsf k_\partial`$ would not suffice; the derivative bound is what is used.)

*What is missing.* Control of the classical bracket is not control of the quantum commutator. In a quantum theory the commutator is $`i\hbar`$ times the bracket only to leading order, and the remainder is an operator built from the fields. A proof of (H) needs control of that operator at short distance in the interacting theory, which is part of constructing the theory and is not attempted here. The corner area density is a further operator; assumption (S1) treats it as a number. In (S A.14) it enters the radiative term only as a coefficient, which suggests that the leading commutator is $`\pi/\widehat s_p`$ with $`\widehat s_p>0`$, and then (H) holds fibrewise. Finally, the reduced bracket above is at fixed area element; the source notes that when the area element varies the variation $`\delta(\varrho^2)`$ must be included before inverting, which adds terms that are non-local along the generator but again smoother than the leading singularity.

# 9. The cap cost: counting, and the representation in which it holds

> **Assumes:** Section 2 only. **Delivers:** the normalisation of the source’s harmonics (§9.1); the one-particle counting function of the cap cost with its constant, also with a clock window (Theorem E); the number of occupation-number configurations (Theorem F); the fact that the cost summed over harmonics is not bounded below on the Fock space (Theorem G); the state $`\omega_Q`$ in whose GNS representation the count is realised, whose inequivalence with the Fock realisation is established only at fixed radial cutoff; and two cautions about combining the cost with the clock.

The source bounds the dimension of the diamond Hilbert space with the help of a second quantity, the cost of radiation in the cap region, (S D.39), (S D.40):
``` math
\begin{equation}
\tag{30}
Q[h]=\sum_I\int_\epsilon^1\Big(|\varpi_I|^2+\frac{v^2}{8}|\partial_vh_I|^2\Big)dv,\qquad\partial_v(v^2\varpi_I)=-\frac{t_j}{2}v^2\partial_vh_I,\qquad t_j^2=\frac{(j-1)(j+2)}{2},
\end{equation}
```
where $`I=(j,m,p)`$ labels tensor harmonics of degree $`j\ge2`$, order $`|m|\le j`$ and polarisation $`p\in\{1,2\}`$, “normalized on the unit sphere”. It argues that if a graviton in mode $`i`$ increases $`Q`$ by $`\nu_i`$, then the number of modes with $`\nu_i\le\nu`$ is at most $`C_\epsilon(s\nu)^3`$, and that the number $`d`$ of occupation-number configurations with $`\sum n_i\nu_i\le Q_*`$ obeys $`\log d\lesssim1+(sQ_*)^{3/4}`$ (S D.46).

## 9.1 Which normalisation the source’s harmonics carry

The commutator of the coefficients $`h_I`$ depends on the inner product in which the tensor harmonics are normalised, which the source does not state. Its formulas determine it.

<div id="lem:norm" class="lemma">

**Lemma 9.1**. *Let $`Y`$ be a scalar spherical harmonic of degree $`j\ge2`$ with $`\int Y^2d\Omega=1`$, and
``` math
Y_A=\frac{D_AY}{\sqrt{j(j+1)}},\qquad Y_{AB}=\frac{D_AD_BY-\tfrac12\gamma_{AB}D^2Y}{N_j},\qquad N_j^2=\tfrac12(j-1)j(j+1)(j+2).
```
Then $`\int Y_AY^A=1=\int Y_{AB}Y^{AB}`$ and $`D^BY_{AB}=-t_j\,Y_A`$ with $`t_j^2=(j-1)(j+2)/2`$. If instead $`\int Y_{AB}Y^{AB}=2`$, the coefficient is $`\sqrt2\,t_j`$.*

</div>

<div class="proof">

*Proof.* On the unit sphere $`D^2Y=-j(j+1)Y`$ and $`[D^2,D_B]Y=D_BY`$. Hence $`\int D_AD_BY\,D^AD^BY=-\int D^BY\,D^2D_BY=(j(j+1)-1)\,j(j+1)`$, and subtracting the trace part $`\tfrac12j^2(j+1)^2`$ gives $`N_j^2`$. Next $`D^A(D_AD_BY-\tfrac12\gamma_{AB}D^2Y)=\tfrac12D_BD^2Y+D_BY=-\tfrac12(j-1)(j+2)D_BY`$, and dividing by $`N_j`$ gives $`-t_jY_B`$. ◻

</div>

Since (30) contains $`t_j`$ and not $`\sqrt2\,t_j`$, the source’s $`h_I`$ are coefficients with respect to harmonics of unit tensor norm, $`\delta\bar q_{AB}=\sum_Ih_IY^I_{AB}`$ with $`\int Y^I_{AB}Y^{J\,AB}d\Omega=\delta^{IJ}`$. A second check agrees: integrated over the sphere, (S 3.26a) reads $`-\frac v8\sum_I|\partial_vh_I|^2`$ in this normalisation, which is the coefficient $`\tfrac18`$ of the shear term in (30). Now by (S 4.21b), $`\mathsf g_{\alpha\beta}\delta z^\alpha\delta z^\beta=\tfrac12\delta\bar q^{AB}\delta\bar q_{AB}`$, so in (4) the harmonic coefficients enter with half the weight that unit-normalised polarisation coordinates would have. With $`x_I=v\,h_I`$,
``` math
\begin{equation}
\tag{31}
\kappa_h=\frac12\cdot\frac{\varrho_S^2}{16\pi G_N}=\frac{\hbar s}{32\pi^2},\qquad[x_I(w),x_J(w')]=\frac{8\pi^2i}{s}\,\delta_{IJ}\,\operatorname{sgn}(w-w'),\qquad[c_n,c_n^\dagger]=\frac{8\pi}{s\,n},
\end{equation}
```
in the sense of (7); this is the pixel formula with $`s_p`$ replaced by $`s/8\pi`$. All numbers in this section use (31). Were the harmonics normalised to $`\int Y_{AB}Y^{AB}=2`$ instead, every frequency below would be halved, the constant in Theorem E multiplied by $`8`$ and the coefficient in Theorem F by $`8^{1/4}`$; the exponents would not change.

## 9.2 The cost as a quadratic form in $`x`$

<div id="lem:Qform" class="lemma">

**Lemma 9.2**. *With $`h_I=x/v`$, $`x(\epsilon)=x(1)=0`$ and $`X(v)=\int_\epsilon^vx\,dw`$, the contribution of one harmonic of degree $`j`$ is
``` math
Q_j[x]=\frac18\int_\epsilon^1|x'|^2\,dv+\frac{t_j^2}{4}\int_\epsilon^1\frac{|vx-2X|^2}{v^4}\,dv .
```*

</div>

<div class="proof">

*Proof.* $`v^2h'=vx'-x`$ and $`\int_\epsilon^v(wx'-x)\,dw=vx-2X`$, so $`v^2\varpi=-\tfrac{t_j}{2}(vx-2X)`$. Also $`v^2|h'|^2=|x'-x/v|^2`$, and $`\int|x'-x/v|^2=\int|x'|^2-\int(|x|^2)'/v+\int|x|^2/v^2=\int|x'|^2`$ after an integration by parts. ◻

</div>

*Frequencies.* Let $`P=-i\,d/dw`$. Complexify: a vector $`z=(\alpha,\beta)`$ of the doubled space corresponds to the complex function $`x=\sum_n(\alpha_n\varphi_n+\beta_n\overline{\varphi_n})\sqrt{8\pi/(sn)}`$, and then $`\langle z,\eta z\rangle=\frac{s}{16\pi^2}\langle x,Px\rangle`$, while $`\langle z,\mathcal Mz\rangle`$ is twice the Hermitian form $`Q_j[x]`$. Since the frequencies are the stationary values of $`\langle z,\mathcal Mz\rangle/\langle z,\eta z\rangle`$, the one-particle frequencies $`\nu_{j,1}\le\nu_{j,2}\le\dots`$ of $`Q_j`$ are the positive stationary values of
``` math
\begin{equation}
\tag{32}
s\nu=\frac{32\pi^2\,Q_j[x]}{\langle x,Px\rangle}\qquad\text{on complex }x\in H^1_0(\epsilon,1),
\end{equation}
```
and by Sylvester’s law of inertia ($`\mathcal M-\lambda\eta`$ is congruent to $`\mathrm{diag}(\omega_i-\lambda,\omega_i+\lambda)`$) the number of them strictly below $`E/s`$ is the largest dimension of a subspace of $`H^1_0`$ on which $`Q_j-\tfrac{E}{32\pi^2}P`$ is negative:
``` math
\begin{equation}
\tag{33}
N_j(E)=\#\{i:s\nu_{j,i}<E\}=\operatorname{ind}\Big(Q_j-\frac{E}{32\pi^2}P\Big).
\end{equation}
```
Counting with $`\le`$ instead of $`<`$ changes $`N_j`$ only at the countably many values $`E=s\nu_{j,i}`$ and does not affect any asymptotic statement.

The kinetic part of $`Q_j`$ is diagonal in the modes: $`\tfrac18\int(x')^2`$ contributes $`\kappa_Q\sum_nn\,a_n^\dagger a_n`$ with $`\kappa_Q=8\pi^3/((1-\epsilon)s)`$ and no pair terms, because $`\int_\epsilon^1e^{i(\theta_n+\theta_m)}=0`$. Pair terms arise only from the angular term, and their size relative to $`\kappa_Q`$ grows like $`t_j^2`$; this is what Theorem G is about. The lowest frequencies are $`s\nu=348.52`$ ($`j=2`$), $`607.90`$ ($`j=5`$), $`1932.55`$ ($`j=20`$), and the radial spacing tends to $`\kappa_Qs=275.6`$ (`check_counting.py`).

## 9.3 The Weyl law

Let $`N(E)=\sum_{j\ge2}2(2j+1)N_j(E)`$ count one-particle levels with $`s\nu<E`$ over all harmonics and both polarisations. We state the result for a class of forms that contains the cap cost and the combination of cost and clock window used in §9.6.

<div id="thm:E" class="mainthm">

**Theorem E** (One-particle Weyl law). *Let $`p\in C^1[\epsilon,1]`$ with $`p>0`$, let $`U_0\in L^\infty(\epsilon,1)`$ be real and $`c_0>0`$, and for $`j\ge2`$ let
``` math
h_j[x]=\int_\epsilon^1\big(p\,|x'|^2+U_0|x|^2\big)\,dv+c_0\,t_j^2\int_\epsilon^1\frac{|vx-2X|^2}{v^4}\,dv,\qquad N_j(E)=\operatorname{ind}\Big(h_j-\frac{E}{32\pi^2}P\Big).
```
Then, as $`E\to\infty`$,
``` math
N(E)=\sum_{j\ge2}2(2j+1)N_j(E)=\frac{E^3}{3\pi c_0\,(32\pi^2)^3}\int_\epsilon^1\frac{v^2}{p(v)^2}\,dv+O\big(E^{8/3}\big),
```
and if $`p`$ is constant and $`U_0=0`$ the remainder is $`O(E^{5/2})`$. For the cap cost ($`p=\tfrac18`$, $`c_0=\tfrac14`$, $`U_0=0`$):
``` math
N(E)=\frac{1-\epsilon^3}{1152\,\pi^7}\,E^3+O_\epsilon\big(E^{5/2}\big).
```*

</div>

*Idea of the proof.* After the change of variable $`x=e^{iS(w)}\xi`$ with $`S'=E/(64\pi^2p)`$, the form $`h_j-\frac{E}{32\pi^2}P`$ becomes $`\int p|\xi'|^2-\frac{\lambda^2}{4p}|\xi|^2`$ with $`\lambda=E/(32\pi^2)`$, plus the angular term. Up to a non-local piece that is small on the complement of a subspace of bounded dimension, the angular term is the potential $`c_0t_j^2|\xi|^2/v^2`$. So $`N_j(E)`$ is the number of negative eigenvalues of a Sturm–Liouville operator on $`(\epsilon,1)`$, which by the one-dimensional Weyl law is $`\pi^{-1}\int_\epsilon^1[\lambda^2/(4p^2)-c_0t_j^2/(v^2p)]_+^{1/2}dv`$. Summing over $`j`$ with multiplicity $`2(2j+1)`$ gives the stated integral. For the cap cost the local dispersion relation is $`s\nu\simeq4\pi^2\big(k+j^2/(v^2k)\big)`$ for radial wavenumber $`k`$ at position $`v`$. The proof, with all error terms, is in Appendix B.

*Numerical confirmation.* Per harmonic, at $`E=12000`$: computed counts $`43`$, $`42`$, $`34`$, $`22`$ for $`j=2`$, $`10`$, $`30`$, $`60`$, against the integral $`43.5`$, $`42.5`$, $`34.1`$, $`22.0`$. In total, a fit of $`N(E)`$ to $`CE^3+C'E^2+C''E`$ over $`1000\le E\le11869`$ with $`j\le140`$ and $`K=64`$ gives $`C=2.847\times10^{-7}`$ against $`(1-\epsilon^3)/(1152\pi^7)=2.871\times10^{-7}`$ (Figure 2E). For $`\epsilon=0.05`$ and $`0.2`$ the ratio of fitted to analytic constant is $`0.973`$ and $`0.995`$.

## 9.4 The number of occupation-number configurations

``` math
\begin{equation}
\tag{34}
D(E)=\#\Big\{(n_i)_{i\ge1}:\ n_i\in\mathbb N_0,\ \sum_in_i\,s\nu_i\le E\Big\},\qquad E=sQ_* .
\end{equation}
```
This is the quantity the source bounds in (S D.46).

<div id="thm:F" class="mainthm">

**Theorem F** (Count). *If $`N(E)=CE^3(1+o(1))`$, then $`\log D(E)=\tfrac43\big(18\,\zeta(4)\,C\big)^{1/4}E^{3/4}\,(1+o(1))`$. With Theorem E,
``` math
\log D(sQ_*)=\frac43\Big[\frac{1-\epsilon^3}{5760\,\pi^3}\Big]^{1/4}(sQ_*)^{3/4}\,(1+o(1)),
```
and the coefficient is $`0.0648`$ at $`\epsilon=0.1`$.*

</div>

*Idea of the proof.* This is the entropy of a gas of bosons whose one-particle density of states grows like $`E^2`$. The partition function gives an upper bound by Chernoff’s inequality, and a lower bound because, at the temperature at which the mean energy is just below $`E`$, most of the Gibbs weight sits on configurations with energy below $`E`$ and each such configuration has weight at most $`e^{-\beta H}/\mathcal Z`$.

<div class="proof">

*Proof.* Two properties of the spectrum are used. *Gap*: every frequency satisfies $`s\nu_i\ge s\kappa_Q=8\pi^3/(1-\epsilon)`$, because the angular part of $`\mathcal M`$ is non-negative and the kinetic part is $`\kappa_Q\,\mathrm{diag}(D,D)\ge\kappa_Q`$, so that $`\langle z,\mathcal Mz\rangle\ge\kappa_Q\langle z,\eta z\rangle`$ whenever $`\langle z,\eta z\rangle>0`$ (as in Lemma 3.5(c)). *Finite multiplicity*: $`N(E)<\infty`$ for every $`E`$, because only harmonics with $`j\le J_*(E)`$ contribute (Appendix B, B.1) and each $`N_j(E)`$, an index of a form that is positive on a subspace of finite codimension, is finite. With $`N(E)=O(E^3)`$ from Theorem E, the product below converges for every $`\beta>0`$. Let $`\mathcal Z(\beta)=\prod_i(1-e^{-\beta s\nu_i})^{-1}`$. Integrating by parts against $`N`$ and using $`N(E)\sim CE^3`$ with dominated convergence,
``` math
\log\mathcal Z(\beta)\sim6\zeta(4)C\beta^{-3},\quad U(\beta)=-\partial_\beta\log\mathcal Z\sim18\zeta(4)C\beta^{-4},\quad\sigma^2(\beta)=\partial_\beta^2\log\mathcal Z\sim72\zeta(4)C\beta^{-5}
```
as $`\beta\to0`$. *Upper bound.* For every $`\beta>0`$, $`D(E)\le e^{\beta E}\mathcal Z(\beta)`$. Minimising $`\beta E+6\zeta(4)C\beta^{-3}`$ gives $`\beta=(18\zeta(4)C/E)^{1/4}`$ and the value $`\tfrac43(18\zeta(4)C)^{1/4}E^{3/4}`$. *Lower bound.* Under the Gibbs distribution on occupation numbers, the energy $`H`$ has mean $`U`$ and variance $`\sigma^2`$, so by Chebyshev’s inequality the set $`\{|H-U|\le2\sigma\}`$ has probability at least $`\tfrac34`$. Each configuration in it has probability at most $`e^{-\beta(U-2\sigma)}/\mathcal Z`$ and energy at most $`U+2\sigma`$. Hence $`\log D(U+2\sigma)\ge\log\mathcal Z+\beta U-2\beta\sigma-\log\tfrac43`$. Here $`\log\mathcal Z+\beta U\sim24\zeta(4)C\beta^{-3}`$ while $`\beta\sigma=O(\beta^{-3/2})`$ and $`\sigma/U=O(\beta^{3/2})`$. Choosing $`\beta`$ with $`U+2\sigma=E`$ gives the same leading term as the upper bound. ◻

</div>

*Four statements, four statuses.* (1) The dispersion relation and the constant it predicts are a principal-symbol computation. (2) Theorem E proves that prediction as a Weyl law with remainder. (3) The inequality $`\log D\le\min_\beta[\beta E+\log\mathcal Z(\beta)]`$ is exact for every $`E`$; evaluated on the computed spectrum it gives $`30.1`$, $`61.5`$, $`105.1`$, $`178.8`$ at $`E=4\times10^3`$, $`10^4`$, $`2\times10^4`$, $`4\times10^4`$, against the asymptotic values $`32.6`$, $`64.8`$, $`109.1`$, $`183.4`$. (4) Theorem F is the two-sided asymptotic.

*Comparison with the source.* Within the occupation-number count that the source uses, the exponent $`3/4`$ in (S D.46c) is correct and cannot be lowered, and the constant is $`0.0648`$ at $`\epsilon=0.1`$. Whether the Hilbert space of the diamond is counted by these configurations is a separate question, to which we now turn.

## 9.5 Theorem G: the cap cost in the Fock representation

Theorems E and F are statements about the frequencies $`\nu_i`$, which are defined by the classical form and the symplectic structure alone. To read $`D(E)`$ as the dimension of a subspace of the Fock space of Section 2, one needs the normal-ordered operator $`:\!Q\!:`$ to be bounded below there, so that “cost at most $`Q_*`$ above the ground value” has a meaning, and the normal modes to be related to the $`a_n`$ by a unitary. For one harmonic both hold. For the sum over harmonics the first fails, and the second fails at every fixed radial cutoff; with all radial modes the second is open.

Let $`\mathcal F`$ be the Fock space over all harmonics $`I`$ and radial modes $`n`$, with vacuum $`\Omega`$, and $`\mathcal D`$ its finite-particle vectors (finitely many harmonics and modes). Write $`A^{(j)},B^{(j)}`$ for the kernels of $`Q_j`$. They are affine in $`t_j^2`$:
``` math
\begin{equation}
\tag{35}
A^{(j)}=\kappa_QD+t_j^2A^1,\qquad B^{(j)}=t_j^2B^1,\qquad B^1_{nm}=\frac{2\pi}{s\sqrt{nm}}\int_\epsilon^1\frac{g_ng_m}{v^4}\,dv,\qquad g_n=v\varphi_n-2\!\int_\epsilon^v\!\varphi_n ,
\end{equation}
```
and $`A^1_{mn}=\frac{4\pi}{s\sqrt{nm}}\int g_n\overline{g_m}v^{-4}dv`$. Since $`g_n(v)=v\,e^{i\theta_n}+(v-2\epsilon)+O(1/n)`$,
``` math
\begin{equation}
\tag{36}
\frac{s\,n}{2\pi}\,B^1_{nn}\ \longrightarrow\ G_0=\int_\epsilon^1\frac{(v-2\epsilon)^2}{v^4}\,dv>0,\qquad\frac{s\,n}{4\pi}A^1_{nn}\ \longrightarrow\ \frac1\epsilon-1+G_0\qquad(n\to\infty).
\end{equation}
```
The non-oscillating part $`(v-2\epsilon)`$ of $`g_n`$ is the contribution of the pinned amplitude $`\chi(\epsilon)`$, which enters the cost undifferentiated through $`vx-2X`$.

<div id="lem:square" class="lemma">

**Lemma 9.3** (One square). *For finitely many modes, $`\omega_n>0`$, $`\lambda\in\mathbb C^K`$ and $`g\ge0`$, with $`\hat\ell=\sum_n(\lambda_na_n+\overline{\lambda_n}a_n^\dagger)`$,
``` math
\sum_n\omega_na_n^\dagger a_n+g:\!\hat\ell^{\,2}\!:\ \ \ge\ -2g^2\sum_{n,m}\frac{|\lambda_n|^2|\lambda_m|^2}{\omega_n+\omega_m}.
```*

</div>

<div class="proof">

*Proof.* Rotating the phases of the $`a_n`$ we may take $`\lambda_n\ge0`$. In the variables $`a_n=(q_n+ip_n)/\sqrt2`$ rescaled by $`\sqrt{\omega_n}`$, the Weyl-ordered operator is $`\tfrac12(P,P)+\tfrac12(Q,(\omega^2+4g\,uu^{T})Q)`$ with $`u_n=\lambda_n\sqrt{\omega_n}`$, so the left side has lowest eigenvalue $`\tfrac12\operatorname{Tr}[(\omega^2+4guu^T)^{1/2}-\omega]-g\|\lambda\|^2`$. From $`\sqrt x=\frac2\pi\int_0^\infty\frac{x}{x+t^2}dt`$ and the rank-one resolvent formula, $`\tfrac12\operatorname{Tr}[\cdots]=\frac1{2\pi}\int_0^\infty\log(1+4gF(t))\,dt`$ with $`F(t)=\sum_n\lambda_n^2\omega_n/(\omega_n^2+t^2)`$. Use $`\log(1+x)\ge x-x^2/2`$, $`\frac1{2\pi}\int_0^\infty4gF=g\|\lambda\|^2`$ and $`\int_0^\infty F^2dt=\frac\pi2\sum\lambda_n^2\lambda_m^2/(\omega_n+\omega_m)`$. ◻

</div>

<div id="prop:oneharm" class="proposition">

**Proposition 9.4** (One harmonic). *For each $`j\ge2`$: (a) $`:\!Q_j\!:\ \ge-C_Q\,t_j^4/s`$ on $`\mathcal D`$, with $`C_Q=2592\,\zeta(3)(1-\epsilon)^3/(\pi\epsilon^8)`$; (b) $`G_j=\overline{A^{(j)}}^{-1/2}(2B^{(j)})(A^{(j)})^{-1/2}`$ satisfies $`\|G_j\|\le t_j^2(1-\epsilon)/(\epsilon^3+t_j^2(1-\epsilon))<1`$ and $`\|G_j\|_{\mathrm{HS}}\le t_j^2(1-\epsilon)/\epsilon^3`$, so the transformation that diagonalises $`Q_j`$ is implemented by a unitary on the Fock space of harmonic $`I`$ (Nam, Napiórkowski & Solovej, 2016, Theorem 1).*

</div>

<div class="proof">

*Proof.* (a) The angular term is $`t_j^2\int_\epsilon^1\ell_v(x)^2dv`$ with the real linear functional $`\ell_v(x)=(vx-2X)(v)/(2v^2)`$, whose coefficients are $`\lambda_n=g_n(v)\sqrt{8\pi/(sn)}/(2v^2)`$; $`|g_n|\le6`$ gives $`|\lambda_n|^2\le72\pi/(s\epsilon^4n)`$. Write $`\kappa_Q\sum na_n^\dagger a_n=\int_\epsilon^1\frac{\kappa_Q}{1-\epsilon}\sum na^\dagger_na_n\,dv`$, apply Lemma 9.3 for each $`v`$ with $`\omega_n=\kappa_Qn/(1-\epsilon)`$ and $`g=t_j^2`$, use $`\sum_{n,m}1/(nm(n+m))=2\zeta(3)`$, and integrate over $`v`$. A vector of $`\mathcal D`$ involves finitely many modes, and the form on it is that of the truncated operator. (b) The matrix $`G_j`$ is complex symmetric, so by Takagi’s factorisation its norm is $`\sup_a|a^{T}G_ja|/\|a\|^2`$, and with $`a=(A^{(j)})^{1/2}c`$ this is $`\sup_c|2\sum B^{(j)}_{nm}c_nc_m|/\langle c,A^{(j)}c\rangle`$. Since $`\mathcal M^1\ge0`$, $`|2\sum B^1_{nm}c_nc_m|\le\langle c,A^1c\rangle`$, and $`\langle c,A^1c\rangle\le\frac{8\pi^3}{s\epsilon^3}\langle c,Dc\rangle`$ by the Cauchy–Schwarz inequality with $`|g_n|\le6`$; since $`t\mapsto t/(\kappa_Q+t)`$ is increasing, this gives the bound on $`\|G_j\|`$. For the Hilbert–Schmidt norm, $`A^{(j)}\ge\kappa_QD`$ and $`|B^1_{nm}|\le24\pi/(s\epsilon^3\sqrt{nm})`$, so $`\|G_j\|_{\mathrm{HS}}\le\frac{2t_j^2}{\kappa_Q}\cdot\frac{24\pi}{s\epsilon^3}\zeta(2)`$. ◻

</div>

Consistently, the computed ground value of $`:\!Q_2\!:`$ converges as the radial cutoff grows: $`-3.27`$, $`-3.87`$, $`-4.31`$, $`-4.60`$, $`-4.78`$ (units $`1/s`$) at $`K=16,\dots,256`$.

<div id="thm:G" class="mainthm">

**Theorem G** (Angular obstruction). *Fix a radial mode $`n_0`$ with $`\mathsf b_1:=B^1_{n_0n_0}\ne0`$; by (36) every large $`n_0`$ qualifies. Put $`\mathsf a_0=\kappa_Qn_0`$, $`\mathsf a_1=A^1_{n_0n_0}`$ and $`c_G=|\mathsf b_1|^2/(\mathsf a_1+\mathsf a_0/2)`$.*

1.  **Unbounded below.* For every $`J\ge2`$,
    ``` math
    \inf\big\{\langle\psi,:\!Q\!:\psi\rangle:\ \psi\in\mathcal D_J,\ \|\psi\|=1\big\}\ \le\ \sum_{j=2}^J2(2j+1)\,e_j\ \le\ -\tfrac12\,c_G\,J^4,
    ```
    where $`\mathcal D_J\subset\mathcal D`$ consists of the vectors that involve only harmonics of degree at most $`J`$, and $`e_j=\tfrac12\big(\sqrt{(\mathsf a_0+\mathsf a_1t_j^2)^2-4|\mathsf b_1|^2t_j^4}-(\mathsf a_0+\mathsf a_1t_j^2)\big)\le-c_G\,t_j^2`$ is the ground value of $`:\!Q_j\!:`$ restricted to the mode $`n_0`$. By Proposition 9.4(a) the infimum is at least $`-C_Q\sum_{j\le J}2(2j+1)t_j^4/s`$, of order $`J^6`$.*

2.  **Not implementable at fixed radial cutoff.* With $`K\ge n_0`$ radial modes per harmonic, the Bogoliubov matrices $`V_{j,K}`$ of $`Q_j`$ satisfy, for every $`j\ge2`$,
    ``` math
    \|V_{j,K}\|_{\mathrm{HS}}\sqrt{1+\|V_{j,K}\|_{\mathrm{HS}}^2}\ \ge\ \delta_K:=\frac{c_G}{2\,\|B^1_K\|_{\mathrm{HS}}}>0 .
    ```
    Hence $`\sum_I\|V_I\|_{\mathrm{HS}}^2=\sum_j2(2j+1)\|V_{j,K}\|_{\mathrm{HS}}^2=\infty`$, and the transformation that diagonalises the cap cost is not unitarily implementable on the Fock space (Shale, 1962, Theorem 4.1; see also Nam, Napiórkowski & Solovej, 2016, eq. (14)).*

3.  **Infinite cost above the ground value.* Let $`Q^{(J,K)}`$ be the cost restricted to harmonics of degree $`\le J`$ and $`K\ge n_0`$ radial modes, and $`E_0(J,K)`$ its ground value. For every $`\psi\in\mathcal D`$, $`\langle\psi,(:\!Q^{(J,K)}\!:-E_0(J,K))\psi\rangle\ge\langle\psi,:\!Q\!:\psi\rangle+\tfrac12c_GJ^4\|\psi\|^2`$ once $`J`$ and $`K`$ exceed the harmonics and modes of $`\psi`$.*

</div>

*Idea of the proof.* The angular term of the cost acts on each harmonic like a potential of strength $`t_j^2\sim j^2/2`$, and a potential mixes positive and negative frequencies: it has pair terms as large as its number-conserving terms. The radial kinetic term, which would suppress pair creation, does not grow with $`j`$. So for large $`j`$ the ground state of harmonic $`j`$ is a squeezed state whose squeezing does not go to zero and whose energy below the Fock vacuum is of order $`j^2`$. There are $`2(2j+1)`$ harmonics of degree $`j`$, and the sums diverge.

<div class="proof">

*Proof.* (i) Restricted to mode $`n_0`$ of one harmonic, $`:\!Q_j\!:`$ is $`A\,a^\dagger a+(Ba^2+\text{h.c.})`$ with $`A=\mathsf a_0+\mathsf a_1t_j^2`$, $`B=\mathsf b_1t_j^2`$ by (35), with ground value $`e_j\le-|B|^2/A\le-c_Gt_j^2`$ since $`t_j^2\ge2`$. The product over harmonics of degree $`\le J`$ of the corresponding squeezed states, with all other modes in the vacuum, has $`\langle:\!Q\!:\rangle=\sum_j2(2j+1)e_j`$, because cross terms between a squeezed mode and a mode in its vacuum vanish. With finitely many modes the operator is self-adjoint and $`\mathcal D`$ is a form core, so the infimum over $`\mathcal D`$ is at most this value. Finally $`\sum_{j=2}^J(2j+1)(j-1)(j+2)\ge J^4/2`$.

\(ii\) For any finite system (17), the relation $`2Bu_i+\overline Av_i=-\omega_iv_i`$ and $`\overline A\ge0`$ give $`\omega_i\|v_i\|\le2\|Bu_i\|`$, hence
``` math
\begin{equation}
\tag{37}
|E_0|=\sum_i\omega_i\|v_i\|^2\le2\sum_i\|v_i\|\,\|Bu_i\|\le2\|V\|_{\mathrm{HS}}\|B\|_{\mathrm{HS}}\|U\|\le2\|B\|_{\mathrm{HS}}\,\|V\|_{\mathrm{HS}}\sqrt{1+\|V\|_{\mathrm{HS}}^2}.
\end{equation}
```
For $`Q_j`$ with $`K`$ modes, $`\|B\|_{\mathrm{HS}}=t_j^2\|B^1_K\|_{\mathrm{HS}}`$ exactly and $`|E_0|\ge|e_j|\ge c_Gt_j^2`$ by (i). The diagonalising transformation of the direct sum has off-diagonal block $`\bigoplus_IV_I`$, and a symplectic transformation is implementable if and only if that block is Hilbert–Schmidt.

\(iii\) $`E_0(J,K)\le\sum_{j\le J}2(2j+1)e_j`$ by (i), and $`\langle\psi,:\!Q^{(J,K)}\!:\psi\rangle=\langle\psi,:\!Q\!:\psi\rangle`$ once the cutoffs exceed the modes of $`\psi`$. ◻

</div>

*Numerical values* (`check_angular.py`; Figure 2F), $`\epsilon=0.1`$, $`s=1`$, where $`G_0=2.52`$. For $`n_0=1`$: $`\mathsf a_0=275.6`$, $`\mathsf a_1=41.53`$, $`|\mathsf b_1|=6.838`$, and $`e_j/t_j^2=-0.261`$, $`-1.025`$, $`-1.152`$, $`-1.157`$, $`-1.158`$ at $`j=2`$, $`10`$, $`50`$, $`100`$, $`500`$, with limit $`-1.1585`$; $`\sum_{j\le J}2(2j+1)e_j/J^4=-0.672`$, $`-0.601`$, $`-0.582`$ at $`J=10`$, $`100`$, $`1000`$. With $`K`$ radial modes:

<div class="center">

|  | $`E_{0,j}/t_j^2`$, $`j=2`$ | $`j=10`$ | $`j=50`$ | $`j=200`$ | $`\|V_{j,K}\|_{\mathrm{HS}}^2`$, $`j=2`$ | $`j=10`$ | $`j=50`$ | $`j=200`$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| $`K=8`$ | $`-1.26`$ | $`-6.62`$ | $`-8.54`$ | $`-8.68`$ | 0.004 | 0.100 | 0.203 | 0.217 |
| $`K=32`$ | $`-1.94`$ | $`-12.9`$ | $`-20.0`$ | $`-20.8`$ | 0.004 | 0.137 | 0.398 | 0.476 |
| $`K=128`$ | $`-2.30`$ | $`-17.8`$ | $`-34.6`$ | $`-38.0`$ | 0.004 | 0.145 | 0.559 | 0.808 |

</div>

The bound of (ii) holds with $`\delta_K=0.0054`$, $`0.0031`$, $`0.0021`$. It decreases like $`1/\ln K`$ and so proves nothing when all radial modes are kept; but the computed $`\|V_{j,K}\|_{\mathrm{HS}}^2`$ increase with both $`j`$ and $`K`$. Non-implementability with all radial modes is therefore a numerical statement, and an open problem. The obstacle is visible in (37): with all radial modes $`\|B^1\|_{\mathrm{HS}}=\infty`$, because the pinned amplitude gives $`B^1_{nm}\approx(2\pi G_0/s)/\sqrt{nm}`$ for large $`n,m`$ (as in Proposition 6.5), and the inequality no longer bounds $`\|V_j\|_{\mathrm{HS}}`$ from below. What is needed is the divergence of $`\sum_j2(2j+1)\|V_j\|_{\mathrm{HS}}^2`$ for the untruncated blocks; $`\liminf_j\|V_j\|_{\mathrm{HS}}>0`$ would suffice.

*The state in which the count holds.* For each harmonic $`I`$ with all radial modes, Proposition 9.4(b) and the theorem of Nam, Napiórkowski and Solovej give a Bogoliubov transformation $`a=U_Ib+\overline{V_I}b^\dagger`$ with $`V_I`$ Hilbert–Schmidt that diagonalises $`Q_I`$; its implementer maps the Fock vacuum $`\Omega_I`$ to the vector $`\Omega_{Q,I}`$ annihilated by the $`b_i`$, which we take as the definition of the $`Q`$-vacuum of harmonic $`I`$ (its identification with a ground vector of the closed form of $`:\!Q_I\!:`$ is not needed below), and whose two-point functions are $`\langle a_n^\dagger a_m\rangle=(V_IV_I^\dagger)_{nm}`$ and $`\langle a_na_m\rangle=(U_IV_I^\dagger)_{nm}`$.

<div id="prop:omegaQ" class="proposition">

**Proposition 9.5** (The $`Q`$-vacuum). *Let $`S=\bigoplus_IS_I`$ be the algebraic direct sum of the one-harmonic radiative phase spaces, with symplectic form $`\sigma=\bigoplus_I\sigma_I`$, and let $`\mu_I`$ be the real inner product on $`S_I`$ given by the symmetrised two-point function of $`\Omega_{Q,I}`$. Then $`\mu=\bigoplus_I\mu_I`$ satisfies $`\tfrac14\sigma(x,y)^2\le\mu(x,x)\mu(y,y)`$, and there is a unique quasi-free state $`\omega_Q`$ on the Weyl algebra of $`(S,\sigma)`$ with two-point function $`\mu+\tfrac i2\sigma`$. It is pure, its restriction to each harmonic is the vector state of $`\Omega_{Q,I}`$, and in its GNS representation $`\pi_Q`$ the operator $`\sum_i\nu_ib_i^\dagger b_i`$ is self-adjoint, positive, with discrete spectrum, and the number of its eigenvalues not exceeding $`Q_*`$, counted with multiplicity, is $`D(sQ_*)`$ of Theorem F.*

</div>

<div class="proof">

*Proof.* Each $`\mu_I`$ is the two-point function of a pure state, so $`\tfrac14\sigma_I(x,y)^2\le\mu_I(x,x)\mu_I(y,y)`$, with the purity equality $`\mu_I(x,x)=\tfrac14\sup_\xi\sigma_I(x,\xi)^2/\mu_I(\xi,\xi)`$. For $`x=\oplus x_I`$, $`y=\oplus y_I`$ (finitely many non-zero), $`|\sigma(x,y)|\le\sum_I2\sqrt{\mu_I(x_I)\mu_I(y_I)}\le2\sqrt{\mu(x,x)\mu(y,y)}`$ by the Cauchy–Schwarz inequality. The existence and uniqueness of a quasi-free state with two-point function $`\mu+\tfrac i2\sigma`$ under this inequality, and the criterion for purity, are Proposition 3.1 and Lemma A.2 of Kay and Wald (1991), stated for an arbitrary symplectic space (see also Khavkine & Moretti, 2015, Proposition 11 and Theorem 2). For purity, $`\sup_\xi\big(\sum_I\sigma_I(x_I,\xi_I)\big)^2/\sum_I\mu_I(\xi_I)=\sum_I\sup_{\xi_I}\sigma_I(x_I,\xi_I)^2/\mu_I(\xi_I)`$ (choose each $`\xi_I`$ nearly optimal for its summand and scale it in proportion), which equals $`4\mu(x,x)`$. A pure quasi-free state has a Fock GNS representation over the one-particle space completed from $`(S,\mu,\sigma)`$, in which the $`b_i`$ of all harmonics are the annihilation operators; $`\sum_i\nu_ib_i^\dagger b_i`$ is then a second quantisation with the gap and finite multiplicities established in the proof of Theorem F, and its eigenvalues are the sums $`\sum_in_i\nu_i`$. ◻

</div>

*Which representation the count refers to.* The operator $`\sum_i\nu_ib_i^\dagger b_i`$ in $`\pi_Q`$ is a renormalised cap cost, and the source’s count (S D.46) is a count of its eigenvalues. Theorem G shows what this means in the Fock realisation of Section 2: the normal-ordered cost has no ground value there, every finite-particle vector has a ground-subtracted cost that diverges as the cutoffs are removed, and for every sufficiently large fixed radial cutoff the $`Q`$-vacuum of the truncated cost is not a Fock vector. The count is realised in the GNS representation of $`\omega_Q`$; whether it is unitarily inequivalent to the Fock realisation when all radial modes are kept is open (it is supported numerically), and Theorem G does not exclude every renormalised version of the cost on the Fock space. The clock results of Sections 4–7 were obtained in the Fock realisation, and in the linearised sector no single representation examined here is shown to support both the clock and the cost. That a classically positive quadratic Hamiltonian can be unbounded below and non-implementable in a given Fock representation is the phenomenon of Helfer (1996, 1999) and of Torre and Varadarajan (1999); here it is produced by the angular term of the cost. Lill (2025) implements such transformations on extensions of Fock space; whether the clock can be defined there is open.

## 9.6 Clock window and cap cost together

To first order in the focusing integral, the clock of one generator exceeds its vacuum value by $`\int_\epsilon^1\Xi_{[\epsilon,v]}dv=\int_\epsilon^1(1-w)\,y^2\,dw`$. Averaged over the sphere, with the harmonics of §9.1, $`y_I=\tfrac12\sqrt w\,h_I'`$ and (S 3.26c), the *linearised clock excess* is
``` math
\begin{equation}
\tag{38}
W=\frac{1}{8\pi}\sum_I\int_\epsilon^1(1-w)\,y_I(w)^2\,dw=\sum_I\int_\epsilon^1\varrho_W\,\big|x_I'-x_I/w\big|^2dw,\qquad\varrho_W(w)=\frac{1-w}{32\pi w},
\end{equation}
```
and a clock window $`\bar u_*\le(1-\epsilon)(1+\delta)`$ becomes $`W\le(1-\epsilon)\delta`$. Integrating by parts, $`W=\sum_I\int\varrho_W|x_I'|^2-\frac{1}{32\pi}\int|x_I|^2/w^3`$. A single quadratic constraint that combines window and cost is
``` math
H=\frac{W}{(1-\epsilon)\delta}+\frac{Q}{Q_*}\ \le\ 1 .
```
Per harmonic $`H`$ is a form of the class of Theorem E, with $`p=\frac{1}{8Q_*}+\frac{\varrho_W}{(1-\epsilon)\delta}`$, $`c_0=\frac{1}{4Q_*}`$ and $`U_0=-\frac{1}{32\pi w^3(1-\epsilon)\delta}`$. Hence $`N_H(E)=C_HE^3+O(E^{8/3})`$ with
``` math
\begin{equation}
\tag{39}
C_H=\frac{1}{6\pi}\int_\epsilon^1\frac{dv}{a(v)^2\,b(v)},\qquad a(v)=\frac{4\pi^2}{Q_*}+\frac{\pi(1-v)}{v(1-\epsilon)\delta},\qquad b(v)=\frac{4\pi^2}{Q_*v^2},
\end{equation}
```
where $`a=32\pi^2p`$; in local terms $`s\nu_H\simeq a(v)\,k+b(v)\,j^2/k`$. For $`\delta\to\infty`$ this reduces to $`Q_*^3(1-\epsilon^3)/(1152\pi^7)`$. Theorem F converts $`C_H`$ into a coefficient of $`s^{3/4}`$.

<div class="center">

|  | $`Q_*=0.5`$, fitted | $`Q_*=0.5`$, eq. (39) | $`Q_*=1`$, fitted | $`Q_*=1`$, eq. (39) | $`Q_*=2`$, fitted | $`Q_*=2`$, eq. (39) |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|
| $`\delta=0.05`$ | 0.0340 | 0.0343 | 0.0533 | 0.0541 | 0.0820 | 0.0836 |
| $`\delta=0.2`$ | 0.0367 | 0.0370 | 0.0599 | 0.0603 | 0.0960 | 0.0970 |
| cap cost only | 0.0386 |  | 0.0648 |  | 0.1091 |  |

</div>

**Table 3.** Coefficient of $`s^{3/4}`$ in $`\log D_H`$ at $`\epsilon=0.1`$. “Fitted” is a fit to the computed spectrum with $`K=48`$, $`j\le120`$ (`check_combined.py`); the largest relative difference from the proved constant is $`1.9\%`$, a finite-range effect.

Three qualifications apply. *First*, $`D_H`$ counts occupation numbers of the normal modes of $`H`$, that is excitations above the ground value of $`H`$ in the representation defined by $`H`$; it does not count states that satisfy the window and the cost bound separately. The comparison with the cap cost alone is the following.

<div id="lem:mono" class="lemma">

**Lemma 9.6** (Monotonicity of frequencies). *If $`\mathcal M_1\ge\mathcal M_2>0`$ are two classical quadratic forms on the same modes, their ordered frequencies satisfy $`\omega_k(\mathcal M_1)\ge\omega_k(\mathcal M_2)`$ for every $`k`$. Consequently $`D_H(E)\le D_{Q/Q_*}(E)`$ for every $`E`$.*

</div>

<div class="proof">

*Proof.* $`\#\{k:\omega_k(\mathcal M)<\lambda\}=\operatorname{ind}(\mathcal M-\lambda\eta)`$, as in (33), and the index is non-increasing in $`\mathcal M`$. ◻

</div>

This is an inequality between counts of excitations, each above its own ground value. It does not follow from the operator min–max principle, since the two operators have different ground values and ground states. The computed frequencies satisfy it level by level in every case. *Second*, Theorem G applies to $`H`$ as it does to $`Q`$. *Third*, by the mechanism of Theorem C the normal-ordered $`\widehat W`$ is not bounded below on the Fock space even for one harmonic, since its pair kernel is the kernel $`\mathcal B`$ of Lemma 3.4.

## 9.7 The two constraints do not commute

The source needs states that satisfy the clock window and the cost bound together. The forms $`W`$ and $`Q`$ have different kernels and do not commute, and three readings of “together” differ.

<div class="description">

the intersection of the spectral subspaces $`\{\widetilde W\le1\}`$ and $`\{\widetilde Q\le1\}`$. Nothing is proved here about this intersection. In a truncation (one harmonic with $`j=2`$, three radial modes, at most seven quanta) the spans of the lowest $`n`$ levels of each operator have no common vector for $`n=3,6,10,15,20`$: the largest cosines between them are $`0.9905`$, $`0.9954`$, $`0.9982`$, $`0.9993`$, $`0.99994`$, none equal to one within $`10^{-9}`$ (`check_fock.py`). This is a numerical statement about that truncation, not an exact statement about the untruncated operators.

$`H\le1`$, as in §9.6. This defines a subspace, of the representation defined by $`H`$.

$`\langle\widetilde W\rangle\le1`$ and $`\langle\widetilde Q\rangle\le1`$. These define a convex set of states, not a subspace, and give no dimension.

</div>

## 9.8 The clock excess alone has soft modes

<div id="prop:soft" class="proposition">

**Proposition 9.7**. *For every $`E>0`$ the form $`W-\frac{E}{32\pi^2}P`$ of one harmonic is negative on an infinite-dimensional subspace of $`H^1_0(\epsilon,1)`$. Consequently, for every $`E>0`$ and every $`n`$ there is $`K`$ such that the clock excess truncated to $`K`$ radial modes has at least $`n`$ one-particle costs below $`E/s`$: zero is an accumulation point of the one-particle costs of the linearised clock excess.*

</div>

<div class="proof">

*Proof.* Let $`\tau=-\ln(1-w)`$ and, for $`T>0`$ and $`\tau_m`$ with $`1-e^{-\tau_m}\ge w_1:=\max(\epsilon,\tfrac12)`$, let $`x(w)=g(\tau)e^{i\pi\tau/T}`$ with $`g(\tau)=\sin(\pi(\tau-\tau_m)/T)`$ on $`[\tau_m,\tau_m+T]`$ and zero elsewhere. Then $`x\in H^1_0`$, $`|x'|^2=(g'^2+\pi^2g^2/T^2)/(1-w)^2`$, and since $`d\tau=dw/(1-w)`$,
``` math
W[x]\le\int\varrho_W|x'|^2dw\le\frac{1}{32\pi w_1}\int\Big(g'^2+\frac{\pi^2}{T^2}g^2\Big)d\tau=\frac{\pi}{32\,w_1T},\qquad\langle x,Px\rangle=\frac\pi T\int g^2d\tau=\frac\pi2 .
```
So $`32\pi^2W[x]/\langle x,Px\rangle\le2\pi^2/(w_1T)<E`$ when $`T>2\pi^2/(w_1E)`$. The forms $`W`$ and $`P`$ are local, so functions of this kind with disjoint windows $`[\tau_m,\tau_m+T]`$, $`m=1,2,\dots`$, span a subspace on which the form is negative definite. The trigonometric polynomials of §2.2 are dense in $`H^1_0`$ and both forms are continuous in the $`H^1`$ norm, so the form is negative on an $`n`$-dimensional subspace of the first $`K`$ modes when $`K`$ is large. ◻

</div>

The soft modes are oscillations with local wavenumber proportional to $`1/(1-w)`$, spread over many scales next to the corner: shear that arrives just before the corner has almost no affine time left in which to delay the clock. The proof suggests a lowest cost of about $`2\pi^2/\ln K`$ with $`K`$ modes. The computed one-particle costs of $`W`$ in one harmonic are

<div class="center">

| $`K`$      |    32 |    64 |   128 |   256 |   512 |  1024 |
|:-----------|------:|------:|------:|------:|------:|------:|
| $`s\nu_1`$ | 4.502 | 3.832 | 3.334 | 2.952 | 2.650 | 2.406 |
| $`s\nu_2`$ | 10.72 |  8.94 |  7.67 |  6.72 |  5.99 |  5.40 |

</div>

and $`1/(s\nu_1)`$ grows linearly in $`\ln K`$ with slope $`0.056`$, against $`1/(2\pi^2)=0.051`$. The costs do not depend on $`j`$, $`m`$ or $`p`$, and are the same in either normalisation of §9.1. Any window that admits one quantum therefore admits arbitrarily many in each of infinitely many harmonics; the clock window alone does not bound any count. In (39) it is the cap cost, through the term $`4\pi^2/Q_*`$ in $`a(v)`$, that removes the soft modes.

# 10. Finite truncations, and how the limits are taken

> **Status: illustration and discussion.** With finitely many modes the Weyl- and normal-ordered operators exist, and with the occupation numbers truncated as well everything is a finite matrix. This section records what the objects look like there, at what scales the obstructions set in, and how the conclusions depend on the order of limits and on the cap position.

## 10.1 Illustrations

With $`K`$ modes the one-particle frequencies of $`\Xi_{[\epsilon,1]}`$ converge ($`s_p\omega_1=35.29`$ at $`K=64`$ and $`35.20`$ at $`K=1024`$); Section 6 shows that this does not make $`:\!\Xi\!:`$ an operator in the limit. Shifting each $`:\!\Xi_{K,[\epsilon,v]}\!:`$ by its lowest eigenvalue gives a positive clock at each cutoff, but by §6.4 the shift is not additive and grows like $`K`$, and by Corollary 6.3 the vacuum reading diverges: it is a cutoff model, not a renormalisation. With $`K`$ modes and at most $`n_{\max}`$ quanta the compression of the Wick-ordered form $`q`$ is a finite matrix with vacuum entry $`0.9000000000`$; its lowest eigenvalue at $`s_p=200`$ is $`0.8922`$, $`0.8869`$ and $`0.8815`$ for $`(K,n_{\max})=(2,10)`$, $`(3,8)`$ and $`(4,6)`$, the small-$`K`$ beginning of the descent of Corollary 7.3.

## 10.2 Scales and the order of limits

This subsection compares the scales at which the obstructions set in and treats the limit in which the cutoff grows with the area. The quadratic kernels of the focusing integral are proportional to $`1/s_p`$, and all cost kernels to $`1/s`$; the exponential clock is not homogeneous in $`s_p`$, so clock readings do not simply scale. The mode numbers at which the obstructions become of order one are therefore simple functions of the area (values for $`\epsilon=0.1`$):

<div class="center">

| Quantity | of order one when | status of the scale |
|:---|:---|:---|
| zero-point focusing $`Z_K\approx14.0\,K^2/s_p`$ (Thm B) | $`K\approx0.27\sqrt{s_p}`$ | proved |
| vacuum leaves the form domain of $`e^{\widehat\Xi_K(1)}`$ (Prop. 6.2) | $`K_0\approx0.04\,s_p`$ | numerical; proved for large $`K`$ |
| normal-ordered ground value $`\approx-1.22K/s_p`$ (Thm C) | $`K\approx0.8\,s_p`$ | slope numerical |
| instability of the Wick-ordered reading (Thm D) | $`\ln K\gtrsim s_p\,\epsilon`$ | from the proof |
| cap cost below the Fock vacuum, at least $`0.58J^4/s`$ (Thm G) | $`J\approx1.1\,s^{1/4}`$ | proved, from one radial mode |

</div>

The theorems are statements about the limit in which the cutoff is removed at fixed area: $`K\to\infty`$ at fixed $`s_p`$, or $`J\to\infty`$ at fixed $`s`$. That is the limit the construction needs, because the spectral projection (3) is meant to be a projection in a Hilbert space that carries the full radiative algebra. They say nothing against a theory with a physical cutoff that grows slowly enough with the area. For Theorem B there are three regimes: $`K^2/s_p\to0`$ (no effect), $`K^2/s_p\to\infty`$ (divergence), and the joint limit $`K^2/s_p\to\lambda\in(0,\infty)`$, in which the classical vacuum-Wigner clock reading tends in probability to a finite value larger than the classical one.

<div id="prop:joint" class="proposition">

**Proposition 10.1** (Joint limit). *Let $`K\to\infty`$ and $`s_p\to\infty`$ with $`K^2/s_p\to\lambda\in(0,\infty)`$, and put
``` math
d=\frac{\pi^2\lambda}{2(1-\epsilon)^2},\qquad u_\lambda=\int_\epsilon^1e^{d\ln(v/\epsilon)}\,dv=\frac{\epsilon^{-d}-\epsilon}{d+1}.
```
(a) $`\sup_{v\in[\epsilon,1]}\big|Z_K[\epsilon,v]-d\ln(v/\epsilon)\big|\to0`$, and the same holds for $`E^W_0(K;[\epsilon,v])`$. (b) Under the vacuum Wigner measures $`\mu_K`$ of Proposition 5.3, $`\sup_v|\Xi_K[\epsilon,v]-d\ln(v/\epsilon)|\to0`$ in probability, so the classical clock $`\int_\epsilon^1e^{\Xi_K[\epsilon,v]}dv`$ tends to $`u_\lambda`$ in probability. (c) For the Weyl-ordered quantum clock of Corollary 5.2, $`\liminf\,\inf_{\|\psi\|=1}u^W_K[\psi]\ge u_\lambda`$.*

</div>

<div class="proof">

*Proof.* (a) By Lemma 3.2, $`Z_K[\epsilon,v]=\frac{\pi^2\ln(v/\epsilon)}{2s_p(1-\epsilon)^2}K(K+1)+\rho_K`$ with $`|\rho_K|\le3(1+\ln K)/(2\epsilon^2s_p)`$ uniformly in $`v`$, and $`K(K+1)/s_p\to\lambda`$, $`\ln K/s_p\to0`$. Since all kernels scale as $`1/s_p`$, Theorem B(ii) gives $`0\le Z_K-E^W_0\le2\sqrt{b_*Z_K(1)}\,K^{3/4}/s_p`$, where $`Z_K(1)`$ is the value at $`s_p=1`$; with $`a=\epsilon`$ the constant $`b_*`$ is the same for every $`v`$, and $`Z_K(1)\le\pi^2\ln(1/\epsilon)K^2/(1-\epsilon)^2`$ for large $`K`$, so the right side is $`O(K^{7/4}/s_p)=O(\lambda K^{-1/4})\to0`$. (b) By Proposition 5.3 and the scaling, $`\mathbb E\,\Xi_K[\epsilon,v]=Z_K[\epsilon,v]`$ and $`\mathrm{Var}\,\Xi_K[\epsilon,v]=O(K^3/s_p^2)=O(\lambda^2/K)`$ uniformly in $`v`$, so $`\Xi_K[\epsilon,v]\to g(v):=d\ln(v/\epsilon)`$ in probability for each $`v`$, by (a). Both $`\Xi_K[\epsilon,v]`$ and $`g`$ are non-decreasing in $`v`$ and $`g`$ is continuous: given $`\delta>0`$ choose $`\epsilon=v_0<\dots<v_M=1`$ with $`g(v_{i+1})-g(v_i)<\delta`$; then $`\sup_v|\Xi_K-g|\le\max_i|\Xi_K(v_i)-g(v_i)|+\delta`$. On the event $`\sup_v|\Xi_K-g|\le\eta\le1`$, $`\big|\int(e^{\Xi_K}-e^g)dv\big|\le(1-\epsilon)\epsilon^{-d}(e^\eta-1)`$. (c) Corollary 5.2 gives $`u^W_K[\psi]\ge\int_\epsilon^1\exp(E^W_0(K;[\epsilon,v]))dv`$ for every unit vector, and the right side tends to $`u_\lambda`$ by (a) and dominated convergence. ◻

</div>

The integrated reading $`u_\lambda`$ is smaller than the end-point factor $`e^{14.03\lambda}=\epsilon^{-d}`$ at $`\epsilon=0.1`$: at $`\lambda=0.1`$, $`u_\lambda=2.465`$, which is $`2.74`$ times the classical value $`1-\epsilon`$, while $`\epsilon^{-d}=4.067`$; at $`\lambda=0.5`$ and $`1`$, $`u_\lambda=274.8`$ and $`1.744\times10^5`$. Numerically, $`\int\exp(Z_K[\epsilon,v])dv`$ with $`s_p=K^2/\lambda`$ is $`2.467`$ at $`K=1024`$ for $`\lambda=0.1`$, and the lower bound of (c) computed from the exact $`E^W_0`$ on a grid of $`v`$ is $`2.479`$ at $`K=128`$ (`check_revision.py`). Part (c) bounds from below the infimum of the quantum clock form over unit vectors. A matching upper bound holds on the vacuum. Write $`H(v)=\,:\!\Xi_K[\epsilon,v]\!:`$. By Lemmas 3.3 and 3.1, $`\|A_K\|+\|B_K\|_{\mathrm{HS}}\le CK/s_p`$ uniformly in $`v`$, so on vectors with at most $`m`$ particles $`\|H(v)\psi\|\le C(m+2)(K/s_p)\|\psi\|`$, and since each application raises the particle number by at most two, $`\|H(v)^r\Omega\|\le r!\,(2CK/s_p)^r`$. As $`K/s_p=\lambda_K/K\to0`$, the vacuum is an analytic vector, $`e^{H(v)/2}\Omega=\sum_r H(v)^r\Omega/(2^rr!)`$, and $`\|e^{H(v)/2}\Omega-\Omega\|=O(K/s_p)`$ uniformly in $`v`$. Hence $`u^W_K[\Omega]=\int_\epsilon^1e^{Z_K[\epsilon,v]}\|e^{H(v)/2}\Omega\|^2dv\to u_\lambda`$ by (a), and with (c) the infimum over unit vectors tends to $`u_\lambda`$. The semiclassical limit $`s_p\to\infty`$ and the continuum limit $`K\to\infty`$ do not commute, and neither do the angular limits: refining the pixels at fixed total area lowers $`s_p=s/N`$ and brings every threshold down. The numbers in the table are asymptotic estimates within the model, not predictions of a physical cutoff. The source’s argument is uniform in none of these limits: its finite classical reading (S 5.8) is at fixed resolution, and by Proposition 5.3 it grows like $`\exp(cK^2/s_p)`$ along the vacuum Wigner measures.

## 10.3 Dependence on the cap position

<div class="center">

| $`\epsilon`$ | 0.05 | 0.1 | 0.2 | 0.4 |
|:---|---:|---:|---:|---:|
| Weyl coefficient $`\pi^2\ln(1/\epsilon)/(2(1-\epsilon)^2)`$ | 16.38 | 14.03 | 12.41 | 12.56 |
| ratio $`E_0^W/(cK^2)`$ at $`K=256`$ | 1.0029 | 1.0034 | 1.0037 | 1.0039 |
| normal-ordered slope $`s_pE_0/K`$ | $`-2.873`$ | $`-1.219`$ | $`-0.462`$ | $`-0.139`$ |
| $`\mathrm{Im}\,\mathcal B_{KK}`$ at $`K=512`$ | $`-15.706`$ | $`-7.8537`$ | $`-3.9270`$ | $`-1.9635`$ |
| limit $`-\pi/(4\epsilon)`$ | $`-15.708`$ | $`-7.8540`$ | $`-3.9270`$ | $`-1.9635`$ |
| angular limit of $`e_j/t_j^2`$ ($`n_0=1`$, $`s=1`$) | $`-1.545`$ | $`-1.158`$ | $`-0.669`$ | $`-0.304`$ |
| $`K_0`$ at $`s_p=100`$ | 4 | 5 | 6 | 8 |

</div>

The obstructions of Theorems C, D and G weaken as the cap moves outwards but are present for every $`\epsilon\in(0,1)`$; that of Theorem B is nearly independent of $`\epsilon`$ (`check_sensitivity.py`).

# 11. Consequences for the source’s argument

> This section compares the results with the source’s claims, one by one. Assumptions (S1)–(S3) apply throughout. Rows that rest on Theorem A or the regulator-free part of B hold beyond the Fock realisation, with the quantifiers stated there; the others concern the Fock realisation of Section 2.

<div class="center">

| Claim in the source | What is shown here | Result |
|:---|:---|:---|
| The clock form (S 4.27) is finite on a dense set (footnote to (S 4.27); (S C.11)) | Weyl ordering: without a regulator the focusing form is $`+\infty`$ on every state; with $`K`$ modes every unit vector has clock reading at least $`\int\exp(E^W_0(K;[\epsilon,v]))dv`$, which grows like $`\exp(cK^2/s_p)`$; the integrand at $`v=1`$ is $`+\infty`$ on every finite-particle vector for large $`K`$ | Prop. 5.1, Cor. 5.2, Prop. 6.2 |
| For finitely many reduced canonical pairs, almost every configuration under the Wigner density is smooth up to $`S`$ (S C.15) | True at fixed resolution; for the Wigner measure of the field, almost every configuration has $`\Xi=\infty`$ on every interval | Theorem A |
| Finite classical clock reading at fixed resolution (S 5.8) | True at each $`K`$; not uniform: $`\Xi_K\ge Z_K/2\sim7K^2/s_p`$ with probability $`1-O(1/K)`$ | Prop. 5.3 |
| $`P_{\mathscr D}=\mathbf 1_{[0,\ell]}(\widehat{\bar u}_*)`$ selects a subspace (S 5.2) | Weyl: no vector has $`u^W_K\le\ell`$ for large $`K`$. Wick: no self-adjoint clock with this form; every closable form below it is zero. Normal: the prescription does not give the required clock with the specified domain and properties (§6.8) | Cor. 5.2, Thm D, Thm C |
| Smooth-window bound (S D.28) | Correct for the current with smooth windows; the clock has a sharp window, for which the ground value falls linearly in $`K`$; and the pinned cap amplitude survives smoothing | Theorem C, Prop. 6.5 |
| Mode count $`\le C_\epsilon(s\nu)^3`$ (S D.46a) | $`N(E)=(1-\epsilon^3)E^3/(1152\pi^7)+O(E^{5/2})`$ | Theorem E |
| $`\log d\lesssim1+(sQ_*)^{3/4}`$ (S D.46c) | Two-sided, with constant $`0.0648`$ at $`\epsilon=0.1`$, for occupation numbers of the normal modes of $`Q`$ | Theorem F |
| These occupation numbers label states of the Hilbert space of (S 4.10) | They label eigenstates of the renormalised cost in the GNS representation of $`\omega_Q`$. In the Fock realisation $`:\!Q\!:`$ is unbounded below, and for every sufficiently large fixed radial cutoff the $`Q`$-vacuum of the truncated cost is not a Fock vector; inequivalence with all radial modes is not established | Theorem G, Prop. 9.5 |
| Clock window and cost bound hold together (S 5.36)–(S 5.39) | The two do not commute; the clock excess alone has soft modes; a combined constraint has a Weyl law with constant (39) | §9.6–9.8 |
| Entropy (S 5.65), $`q=257/302`$ (S 5.68) | Not examined, beyond a consistency check | §12 |

</div>

*The clock as a closed form.* The source caps the focusing operator, replacing $`\widehat\Xi_y(v)`$ by $`\min(\widehat\Xi_y(v),\Xi_*)`$, and shows in (S C.11) that the capped form lies between $`(1-\epsilon)\mathscr A\|\hat a^{-1/2}\psi\|^2`$ and $`e^{\Xi_*}`$ times that, where $`\hat a^{-1/2}`$ is its inverse area-density factor. This makes the capped form closed, because it is comparable to the closed form $`\|\hat a^{-1/2}\psi\|^2`$; it is bounded only if $`\hat a^{-1/2}`$ is, which in the round sector (S1) it is, since the area density is a fixed number there. Closedness and boundedness are different properties, and only closedness passes to the limit. The source then obtains the clock as the increasing limit $`\Xi_*\to\infty`$. An increasing limit of closed forms is closed, but it defines a self-adjoint operator on the whole space only if it is finite on a dense set. With $`K`$ radial modes, Theorem B gives $`\min(\widehat\Xi_K,\Xi_*)=\Xi_*`$ on the whole Fock space once $`E_0^W(K)\ge\Xi_*`$. Taking the continuum limit first, as the source does, the capped clock is the constant $`(1-\epsilon)e^{\Xi_*}`$ and its limit is $`+\infty`$ on every vector.

*What a repair would need.* By the four-mechanism table of §6.6, a viable clock in this sector would need a subtraction that removes the local divergence of Theorems A and B, a sampling of the focusing integrand that is smooth at both ends, a treatment of the pinned cap amplitude, and a representation in which the cap cost is bounded below as well. By Corollary 6.3 the subtraction cannot be a constant if the focusing inequality is to survive.

*What the results do not show.* They do not show that the programme of the source cannot be completed, and they are not a theorem about the non-linear theory. They show that, in the one sector where everything can be computed, and in a natural Fock realisation compatible with the source’s local ultraviolet behaviour, the three natural orderings fail to provide the required clock with the specified domain and physical properties, and the normal-ordered cap cost is not bounded below. Ways forward that remain open: a representation of the radiative algebra adapted to the cap and to the cost, inequivalent to the Fock one (the source leaves a choice of state extension open in its Section 4.2); a clock with a smooth profile and a local subtraction, at the price of changing its geometric meaning; a non-perturbative effect of the coupling $`e^{2z^1}`$ or of corner-area fluctuations that changes the short-distance commutator, contrary to (H); or a different observable in place of the exponential clock.

# 12. Two remarks on the area spectrum and the logarithm

This section makes two observations about the source’s entropy that follow from the counting results; neither is a main result.

<div id="prop:area" class="proposition">

**Proposition 12.1** (Conditional). *Let $`\mathcal N_{\mathscr A}(as_*)`$ be the cumulative number of area states of the source’s Section 5.3 below $`as_*`$, counted with multiplicity, and suppose $`\mathcal N_{\mathscr A}(as_*)=\exp[as_*+o(s_*)]`$. Suppose that every area eigenvalue in the clock window has multiplicity at most $`\exp[Cs^{3/4}]`$. Then the number $`M(as_*)`$ of distinct area eigenvalues below $`as_*`$ satisfies $`\log M(as_*)=as_*+o(s_*)`$.*

</div>

<div class="proof">

*Proof.* $`M\le\mathcal N_{\mathscr A}\le M\exp[C(as_*)^{3/4}]`$. ◻

</div>

Theorem F supports the multiplicity hypothesis only for linearised radiative excitations counted in $`\pi_Q`$, with $`C=0.0648\,Q_*^{3/4}`$; corner or non-linear degrees of freedom could add to the fixed-area sector. The proposition says nothing about the spacing of eigenvalues, which may cluster. What it shows is that, within this model, radiative excitations cannot supply the exponential growth that the source’s entropy requires, so that growth would have to come from the area spectrum of the chosen state.

*The logarithmic correction.* The source finds $`q=257/302`$ (S 5.68), from which $`q/[2(1-q)]-\tfrac12=106/45`$. This equals $`\tfrac12C_{\rm local}`$ with $`C_{\rm local}=212/45`$, Sen’s (2013) coefficient of $`\ln a`$ for pure gravity in four dimensions in the ensemble of fixed mass with angular momenta summed, since $`\mathscr A\propto a^2`$. Both numbers come from the same four-derivative heat-kernel coefficient, so the agreement checks that the Lorentzian trace reproduces the Euclidean one-loop term. It is not an independent count of microstates.

# 13. Open problems

The following questions are left open; the first is the one on which the fate of the construction in this sector depends.

1.  *A representation for clock and cost.* Is there a state on the Weyl algebra of the radiative field in whose representation the cap cost is bounded below and some ordering of $`\int_\epsilon^1e^{\Xi_{[\epsilon,v]}}dv`$, with or without a smooth cap, is a positive self-adjoint operator with a finite reading in that state? Is $`\omega_Q`$ such a state?

2.  *Theorem G with all radial modes.* Prove that $`\liminf_{j\to\infty}\|V_j\|_{\mathrm{HS}}>0`$ for the untruncated blocks, which with the angular multiplicity would give non-implementability; the inequality (37) does not reach this because the pinned amplitude makes $`B^1`$ non-Hilbert–Schmidt. Find the growth of the ground value between $`J^4`$ and $`J^6`$.

3.  *The slope in Theorem C.* Numerically $`E_0(K)\approx-1.22K/s_p`$ on $`[\epsilon,1]`$ at $`\epsilon=0.1`$, between the proved bounds $`-67.2K/s_p`$ (leading term) and a negative multiple of $`K`$. Find the constant as a function of $`a`$, $`b`$ and $`\epsilon`$, extend the lower bound to subintervals, and prove that the additivity defect of §6.4 grows linearly.

4.  *Smooth windows.* Decide whether the Wick-ordered clock with a smooth window is closable, and whether a realisation in which the pinned amplitude $`\chi(\epsilon)`$ has finite variance removes the obstruction of Proposition 6.5.

5.  *The joint limit.* Identify the bottom of the spectrum of a self-adjoint quantum clock, if one exists, when $`K^2/s_p\to\lambda`$; Proposition 10.1 and the remark after it give the limit of the infimum of the form.

6.  *Proposition 6.2 for subintervals*, and hence for the integrated normal-ordered clock; the dependence of $`K_0`$ on $`s_p`$.

7.  *Hypothesis (H).* Prove or refute it in a theory with both polarisations, and settle whether a sector with sharp corner area density exists (assumption (S1)).

8.  *Refinements of the counting.* The $`E^2`$ term in Theorem E; the rate $`2\pi^2/\ln K`$ of the soft modes.

9.  *Angles for the clock.* All clock results are per pixel or per harmonic. The limit of infinite angular resolution of the exponential clock is not addressed.

10. *Covariant normal ordering.* Determine the vacuum that the construction of Freidel and Kirklin selects on the segment $`[\epsilon,1]`$ with the data of this model, and whether Theorem D applies to it.

# Appendix A. Proofs of the kernel estimates

Throughout, $`\epsilon\le a<b\le1`$, $`p=n+m`$, and all integrals are over $`[a,b]`$ unless stated. The basic tool is the bound, for an integer $`k\ge1`$,
``` math
\begin{equation}
\tag{40}
\Big|\int_a^b\frac{e^{i\alpha k(w-\epsilon)}}{w^2}\,dw\Big|\le\frac{2}{\alpha k\,a^2},
\end{equation}
```
obtained by one integration by parts: the boundary terms are at most $`(\alpha k)^{-1}(a^{-2}+b^{-2})`$ and the remaining integral at most $`(\alpha k)^{-1}\int_a^b2w^{-3}dw=(\alpha k)^{-1}(a^{-2}-b^{-2})`$.

<div class="proof">

*Proof of Lemma 3.1.* Let $`M_{nm}=\int f_nf_m\,dw`$, so that $`B_{nm}=M_{nm}/(s_p\sqrt{nm})`$. From (11),
``` math
f_nf_m=\frac{1}{4w}\Big[-\alpha^2nm\,e^{i(\theta_n+\theta_m)}-\frac{i\alpha}{w}\big(n\,e^{i\theta_n}\varphi_m+m\,e^{i\theta_m}\varphi_n\big)+\frac{\varphi_n\varphi_m}{w^2}\Big],
```
and $`M_{nm}=T_1+T_2+T_3`$ accordingly.

*$`T_1`$.* Integrating by parts once, $`\int\frac{e^{i\alpha p(w-\epsilon)}}{w}dw=\Big[\frac{e^{i\alpha p(w-\epsilon)}}{i\alpha p\,w}\Big]_a^b+\frac{1}{i\alpha p}\int\frac{e^{i\alpha p(w-\epsilon)}}{w^2}dw`$. Hence
``` math
T_1=\frac{i\alpha\,nm}{4p}\Big[\frac{e^{i\alpha p(b-\epsilon)}}{b}-\frac{e^{i\alpha p(a-\epsilon)}}{a}\Big]+R_1,\qquad|R_1|\le\frac{\alpha nm}{4p}\cdot\frac{2}{\alpha p\,a^2}=\frac{nm}{2p^2a^2}\le\frac{1}{8a^2},
```
by (40) and $`nm\le p^2/4`$.

*$`T_2`$.* Since $`n\,e^{i\theta_n}\varphi_m+m\,e^{i\theta_m}\varphi_n=p\,e^{i(\theta_n+\theta_m)}-n\,e^{i\theta_n}-m\,e^{i\theta_m}`$, three applications of (40) give $`|T_2|\le\frac\alpha4\big[\frac{2}{\alpha a^2}+\frac{2}{\alpha a^2}+\frac{2}{\alpha a^2}\big]=\frac{3}{2a^2}`$.

*$`T_3`$.* $`|\varphi_n|\le2`$, so $`|T_3|\le\frac14\cdot4\int_a^\infty w^{-3}dw=\frac{1}{2a^2}`$.

Adding, $`|E_{nm}|\le\frac18a^{-2}+\frac32a^{-2}+\frac12a^{-2}=\frac{17}{8a^2}`$. For the bound on $`|B_{nm}|`$ use $`|[\cdots]|\le2/a`$ and $`\sqrt{nm}/p\le\tfrac12`$. ◻

</div>

<div class="proof">

*Proof of Lemma 3.2.* $`|f_n|^2=\frac{1}{4w}\big[\alpha^2n^2-\frac{2\alpha n\sin\theta_n}{w}+\frac{2-2\cos\theta_n}{w^2}\big]`$. The first term integrates to $`\frac{\alpha^2n^2}{4}\ln(b/a)`$. The second is bounded by $`\frac{\alpha n}{2}\cdot\frac{2}{\alpha na^2}=a^{-2}`$ by the imaginary part of (40), and the third by $`\int_a^\infty w^{-3}dw=\frac{1}{2a^2}`$. So $`\int|f_n|^2=\frac{\alpha^2n^2}{4}\ln(b/a)+E'_n`$ with $`|E'_n|\le\frac{3}{2a^2}`$, and $`A_{nn}=\frac{2}{s_pn}\int|f_n|^2`$. Summing, $`Z_K=\tfrac12\sum_{n\le K}A_{nn}=\frac{\alpha^2\ln(b/a)}{8s_p}K(K+1)+\sum_{n\le K}\frac{E'_n}{s_pn}`$, and $`\alpha^2/8=\pi^2/(2(1-\epsilon)^2)`$. ◻

</div>

<div class="proof">

*Proof of Lemma 3.3.* By (15), $`\langle c,A(v)c\rangle\le\frac{2}{s_p}\int_\epsilon^1|F_c|^2dw`$, and $`F_c=\frac{1}{2\sqrt w}\big[i\alpha S_1-S_2/w\big]`$ with $`S_1=\sum_nc_n\sqrt n\,e^{i\theta_n}`$ and $`S_2=\sum_n\frac{c_n}{\sqrt n}\varphi_n`$. Hence $`|F_c|^2\le\frac{1}{2\epsilon}\alpha^2|S_1|^2+\frac{1}{2\epsilon^3}|S_2|^2`$ on $`[\epsilon,1]`$. The exponentials $`e^{i\theta_n}`$ are orthogonal on $`[\epsilon,1]`$ with squared norm $`1-\epsilon`$, so $`\int|S_1|^2=(1-\epsilon)\langle c,Dc\rangle`$. Next $`|S_2|^2\le2|\sum\frac{c_n}{\sqrt n}e^{i\theta_n}|^2+2|\sum\frac{c_n}{\sqrt n}|^2`$; the first integrates to $`2(1-\epsilon)\sum|c_n|^2/n\le2(1-\epsilon)\langle c,Dc\rangle`$, and by the Cauchy–Schwarz inequality $`|\sum c_n/\sqrt n|^2=|\sum(c_n\sqrt n)\frac1n|^2\le\frac{\pi^2}{6}\langle c,Dc\rangle`$. Collecting terms gives the constant $`C_A`$. ◻

</div>

<div class="proof">

*Proof of Lemma 3.4.* By Fubini’s theorem $`\int_\epsilon^1dv\int_\epsilon^vF(w)\,dw=\int_\epsilon^1(1-w)F(w)\,dw`$, which gives the single-integral formula. Integrate (19) over $`v`$. The cap term gives $`(1-\epsilon)\beta_0\sqrt{nm}/p`$. For the oscillating term, an integration by parts as in (40) gives $`|\int_\epsilon^1e^{i\alpha p(v-\epsilon)}v^{-1}dv|\le\frac{2}{\alpha p\,\epsilon}`$, so it contributes at most $`\frac{1}{2s_p\epsilon}\frac{\sqrt{nm}}{p^2}`$. The remainder contributes at most $`\frac{17(1-\epsilon)}{8\epsilon^2s_p\sqrt{nm}}`$. On the diagonal $`\sqrt{nm}/p=\tfrac12`$, so $`\mathcal B_{nn}\to\tfrac12(1-\epsilon)\beta_0=-i\pi/(4s_p\epsilon)`$. For the Hilbert–Schmidt norm, $`\sum_{n,m\le K}\frac{nm}{(n+m)^2}=\kappa_1K^2(1+o(1))`$ as a Riemann sum, with $`\kappa_1=\ln2-\tfrac12`$, while the two error terms have squared norms $`\sum nm/p^4=O(\ln K)`$ and $`\sum1/(nm)=O(\ln^2K)`$. ◻

</div>

<div class="proof">

*Proof of Lemma 3.5.* Here $`[a,b]=[\epsilon,1]`$. For $`z=(c,d)\in\mathbb C^{2K}`$ put
``` math
x_+=\sum_{n\le K}\frac{c_n}{\sqrt{s_pn}}\,\varphi_n,\qquad x_-=\sum_{n\le K}\frac{d_n}{\sqrt{s_pn}}\,\overline{\varphi_n},\qquad x=x_++x_- ;
```
these are complex functions in $`H^1_0(\epsilon,1)`$. With $`y_x=(x'-x/w)/(2\sqrt w)=\sum_n(c_nf_n+d_n\overline{f_n})/\sqrt{s_pn}`$, expanding $`|y_x|^2`$ and comparing with (14) and (16) gives
``` math
\begin{equation}
\tag{41}
\langle z,\mathcal Mz\rangle=2\int_\epsilon^1|y_x|^2\,dw=\frac12\int_\epsilon^1\frac{|x'-x/w|^2}{w}\,dw ,
\end{equation}
```
and in particular $`\langle c,Ac\rangle`$ and $`\langle d,\overline Ad\rangle`$ are the same expression with $`x`$ replaced by $`x_+`$ and by $`x_-`$. Three facts are used.

1.  For $`u\in H^1_0(\epsilon,1)`$, $`\int|u'-u/w|^2=\int|u'|^2-\int(|u|^2)'/w+\int|u|^2/w^2=\|u'\|^2`$, by one integration by parts.

2.  $`x_+'=\frac{i\alpha}{\sqrt{s_p}}\sum c_n\sqrt n\,e^{i\theta_n}`$ and $`x_-'=-\frac{i\alpha}{\sqrt{s_p}}\sum d_n\sqrt n\,e^{-i\theta_n}`$. The functions $`e^{ik\alpha(w-\epsilon)}`$, $`k\in\mathbb Z`$, are orthogonal on $`[\epsilon,1]`$ with squared norm $`1-\epsilon`$, and $`\alpha^2(1-\epsilon)=4\pi^2/(1-\epsilon)`$. Hence
    ``` math
    \|x_+'\|^2=2c_A\langle c,Dc\rangle,\qquad\|x_-'\|^2=2c_A\langle d,Dd\rangle,\qquad\langle x_+',x_-'\rangle=0,\qquad\|x'\|^2=\|x_+'\|^2+\|x_-'\|^2 .
    ```

3.  $`1\le1/w\le1/\epsilon`$ on $`[\epsilon,1]`$.

\(a\) By (3), (1) and (2), $`\langle c,Ac\rangle\ge\frac12\int|x_+'-x_+/w|^2=\frac12\|x_+'\|^2=c_A\langle c,Dc\rangle`$.

\(b\) In the same way $`\langle z,\mathcal Mz\rangle\ge\frac12\|x'\|^2=\frac12\big(\|x_+'\|^2+\|x_-'\|^2\big)`$, while $`\langle c,Ac\rangle\le\frac{1}{2\epsilon}\|x_+'\|^2`$ and $`\langle d,\overline Ad\rangle\le\frac{1}{2\epsilon}\|x_-'\|^2`$ by the upper bound in (3). Therefore $`\langle z,\mathcal Mz\rangle\ge\epsilon\big(\langle c,Ac\rangle+\langle d,\overline Ad\rangle\big)`$. With $`S=\mathrm{diag}(A^{1/2},\overline A^{1/2})`$ one has $`S^{-1}\mathcal MS^{-1}=\big(\begin{smallmatrix}1&G^\dagger\\G&1\end{smallmatrix}\big)`$, whose eigenvalues are $`1\pm\sigma`$ for the singular values $`\sigma`$ of $`G`$; it is at least $`\epsilon`$ if and only if $`\|G\|\le1-\epsilon`$.

\(c\) The reciprocal of the smallest frequency is the largest eigenvalue of $`\mathcal M^{-1/2}\eta\mathcal M^{-1/2}`$, so the smallest frequency is the infimum of $`\langle z,\mathcal Mz\rangle/\langle z,\eta z\rangle`$ over $`z`$ with $`\langle z,\eta z\rangle>0`$. By the proof of (b), $`\langle z,\mathcal Mz\rangle\ge c_A\big(\langle c,Dc\rangle+\langle d,Dd\rangle\big)\ge c_A\big(\|c\|^2+\|d\|^2\big)\ge c_A\langle z,\eta z\rangle`$.

\(d\) By (a), $`\|D^{1/2}A^{-1/2}\|^2\le1/c_A`$, so by Lemma 3.1
``` math
\|G\|_{\mathrm{HS}}\le\frac{2}{c_A}\big\|D^{-1/2}BD^{-1/2}\big\|_{\mathrm{HS}}\le\frac{2b_*}{c_As_p}\sum_{n\le K}\frac1n\le\frac{b_*(1-\epsilon)}{\pi^2}\,(1+\ln K),
```
and the theorem of Nam, Napiórkowski and Solovej quoted after the lemma, with $`\|G\|\le1-\epsilon`$ from (b), gives $`\|V\|_{\mathrm{HS}}\le\frac2\epsilon\|G\|_{\mathrm{HS}}`$. ◻

</div>

The bound $`\langle c,Ac\rangle\le\frac{1}{2\epsilon}\|x_+'\|^2`$ used in (b) says that $`A[\epsilon,1]\le(c_A/\epsilon)D`$, which is sharper than Lemma 3.3: at $`\epsilon=0.1`$, $`s_p=1`$ it gives $`219.3`$ against $`C_A=5199`$, and the computed maximum is $`214.3`$. Replacing $`C_A`$ by $`c_A/\epsilon`$ in Theorem C(ii) improves its rigorous constant by the same factor.

# Appendix B. Proof of the Weyl law (Theorem E)

Throughout, $`\lambda=E/(32\pi^2)`$, all functions are complex, $`\|\cdot\|`$ is the norm of $`L^2(\epsilon,1)`$, and $`\operatorname{ind}(q)`$ is the largest dimension of a subspace of $`H^1_0(\epsilon,1)`$ on which the form $`q`$ is negative. Write $`p_-=\min p`$, $`p_+=\max p`$ and $`u_0=\|U_0\|_\infty`$; constants $`C`$ depend only on $`\epsilon`$, $`p`$, $`u_0`$ and $`c_0`$. The quantity to count is
``` math
N_j(E)=\operatorname{ind}(q_E),\qquad q_E[x]=\int_\epsilon^1\big(p|x'|^2+U_0|x|^2\big)\,dv+c_0t_j^2\int_\epsilon^1\frac{|vx-2X|^2}{v^4}\,dv-\lambda\langle x,Px\rangle .
```
The proof has five steps: large $`j`$ contribute nothing (B.1); a change of variable removes the first-order term (B.2); the non-local term is replaced by a potential at the cost of a bounded number of dimensions (B.3); the resulting one-dimensional problem is counted (B.4); the sum over $`j`$ is evaluated (B.5).

#### B.1. No levels for large $`j`$.

Let $`g=vx-2X`$. Since $`X'=x`$ and $`X(\epsilon)=0`$, solving $`X'-2X/v=g/v`$ gives $`X=v^2\int_\epsilon^vgw^{-3}dw`$ and $`x=g/v+2v\int_\epsilon^vgw^{-3}dw`$. By the Cauchy–Schwarz inequality $`\|x\|\le\big[\epsilon^{-1}+2(15)^{-1/2}\epsilon^{-5/2}\big]\|g\|`$. With $`c_\epsilon=\big[\epsilon^{-1}+2(15)^{-1/2}\epsilon^{-5/2}\big]^{-2}`$ and $`v\le1`$ this gives $`\int|vx-2X|^2v^{-4}dv\ge c_\epsilon\|x\|^2`$. Since $`|\langle x,Px\rangle|\le\|x\|\|x'\|`$ and $`\lambda\|x\|\|x'\|\le p_-\|x'\|^2+\frac{\lambda^2}{4p_-}\|x\|^2`$,
``` math
q_E[x]\ \ge\ \Big(c_0c_\epsilon t_j^2-u_0-\frac{\lambda^2}{4p_-}\Big)\|x\|^2\ \ge0\qquad\text{whenever }c_0c_\epsilon t_j^2\ge u_0+\frac{\lambda^2}{4p_-}.
```
So $`N_j(E)=0`$ for $`j>J_*`$, where $`J_*\le C(\lambda+1)`$.

#### B.2. Change of variable.

Let $`S(v)=\int_\epsilon^v\frac{\lambda}{2p}\,dw`$ and $`x=e^{iS}\xi`$. Then $`|x'|^2=|\xi'|^2+S'^2|\xi|^2+2S'\,\mathrm{Im}(\bar\xi\xi')`$ and $`\langle x,Px\rangle=\int\mathrm{Im}(\bar\xi\xi')+\int S'|\xi|^2`$. Because $`2pS'=\lambda`$, the terms in $`\mathrm{Im}(\bar\xi\xi')`$ cancel and $`pS'^2-\lambda S'=-\lambda^2/(4p)`$. Also $`vx-2X=e^{iS(v)}\big(v\xi-2L\xi\big)`$ with $`(L\xi)(v)=\int_\epsilon^ve^{i(S(w)-S(v))}\xi(w)\,dw`$. Hence
``` math
q_E[x]=\int_\epsilon^1\Big(p|\xi'|^2+\Big(U_0-\frac{\lambda^2}{4p}\Big)|\xi|^2\Big)dv+c_0t_j^2\int_\epsilon^1\frac{|v\xi-2L\xi|^2}{v^4}\,dv .
```
The operator $`L`$ is unitarily equivalent to the Volterra operator on $`L^2(\epsilon,1)`$, whose singular values are $`\sigma_k=2(1-\epsilon)/((2k-1)\pi)`$.

#### B.3. Replacing the non-local term by a potential.

Fix $`\eta\in(0,\tfrac12]`$ and let $`r`$ be the least integer with $`\sigma_{r+1}\le\eta\epsilon^2/2`$; then $`r\le2(1-\epsilon)/(\pi\eta\epsilon^2)+1`$. Let $`\mathcal W_r`$ be the span of the first $`r`$ right singular vectors of $`L`$. For $`\xi\perp\mathcal W_r`$, $`\int|2L\xi|^2v^{-4}dv\le4\epsilon^{-4}\sigma_{r+1}^2\|\xi\|^2\le\eta^2\int|\xi|^2v^{-2}dv`$. The elementary inequalities $`(1-\eta)|\mathsf a|^2-(\eta^{-1}-1)|\mathsf b|^2\le|\mathsf a-\mathsf b|^2\le(1+\eta)|\mathsf a|^2+(1+\eta^{-1})|\mathsf b|^2`$ with $`\mathsf a=v\xi`$, $`\mathsf b=2L\xi`$ then give, for $`\xi\perp\mathcal W_r`$,
``` math
(1-2\eta)\int\frac{|\xi|^2}{v^2}\ \le\ \int\frac{|v\xi-2L\xi|^2}{v^4}\ \le\ (1+3\eta)\int\frac{|\xi|^2}{v^2}.
```
If two forms satisfy $`q\le\tilde q`$ on a subspace of codimension $`r`$, then $`\operatorname{ind}(\tilde q)\le\operatorname{ind}(q)+r`$: a negative subspace of $`\tilde q`$ of dimension $`d`$ meets that subspace in dimension at least $`d-r`$, and $`q`$ is negative there. Writing
``` math
n(c)=\operatorname{ind}\Big(\xi\mapsto\int_\epsilon^1\Big(p|\xi'|^2+\Big(U_0+\frac{c}{v^2}-\frac{\lambda^2}{4p}\Big)|\xi|^2\Big)dv\Big),
```
we conclude
``` math
\begin{equation}
\tag{42}
n\big(c_0t_j^2(1+3\eta)\big)-r\ \le\ N_j(E)\ \le\ n\big(c_0t_j^2(1-2\eta)\big)+r .
\end{equation}
```

#### B.4. The one-dimensional count.

$`n(c)`$ is the number of negative Dirichlet eigenvalues of $`-(p\,\xi')'+(U_0+c/v^2-\lambda^2/(4p))\xi`$ on $`(\epsilon,1)`$. Let
``` math
F_c(v)=\Big[\Big(\frac{\lambda^2}{4p(v)^2}-\frac{c}{v^2p(v)}\Big)_+\Big]^{1/2},\qquad\Phi(c)=\frac1\pi\int_\epsilon^1F_c(v)\,dv .
```
We claim that for all $`c\ge0`$ and $`\lambda\ge1`$
``` math
\begin{equation}
\tag{43}
|n(c)-\Phi(c)|\le C\lambda^{2/3},\qquad\text{and}\qquad|n(c)-\Phi(c)|\le C\lambda^{1/2}\ \text{ if $p$ is constant and }U_0=0 .
\end{equation}
```
If $`c>c_{\max}:=u_0+\lambda^2/(4p_-)`$ the form is positive and $`F_c\equiv0`$, so both sides vanish; assume $`c\le c_{\max}`$. Divide $`(\epsilon,1)`$ into $`M`$ cells of length $`\ell=(1-\epsilon)/M`$. Imposing Neumann conditions at the cell boundaries can only raise the count and Dirichlet conditions can only lower it. On a cell $`I`$, replace $`p`$ by its minimum $`p_I^-`$ and the potential by a lower bound $`V_I^-`$ for the Neumann problem, and $`p`$ by its maximum $`p_I^+`$ and the potential by an upper bound $`V_I^+`$ for the Dirichlet problem, where
``` math
V_I^\mp=\mp u_0+\frac{c}{v_\pm^2}-\frac{\lambda^2}{4p_I^\mp},\qquad v_+=\max I,\quad v_-=\min I .
```
An operator $`-p_0\,d^2/dv^2+V_0`$ with constant coefficients on a cell has at most $`\frac\ell\pi\big[(-V_0)_+/p_0\big]^{1/2}+1`$ negative Neumann eigenvalues and at least $`\frac\ell\pi\big[(-V_0)_+/p_0\big]^{1/2}-1`$ negative Dirichlet eigenvalues. Hence
``` math
\sum_I\frac\ell\pi\Big[\frac{(-V_I^+)_+}{p_I^+}\Big]^{1/2}-M\ \le\ n(c)\ \le\ \sum_I\frac\ell\pi\Big[\frac{(-V_I^-)_+}{p_I^-}\Big]^{1/2}+M .
```
For $`v\in I`$, the numbers $`-V_I^\mp/p_I^\mp`$ differ from $`\frac{\lambda^2}{4p(v)^2}-\frac{c}{v^2p(v)}`$ by at most $`u_0/p_-+C(\lambda^2+c)\ell\le C(1+\lambda^2\ell)`$, because $`p`$ is Lipschitz and $`c\le c_{\max}`$. Since $`|\sqrt{\mathsf a_+}-\sqrt{\mathsf b_+}|\le\sqrt{|\mathsf a-\mathsf b|}`$, each sum differs from $`\Phi(c)`$ by at most $`C(1+\lambda\sqrt\ell)`$. Therefore $`|n(c)-\Phi(c)|\le M+C(1+\lambda M^{-1/2})`$, and $`M=\lceil\lambda^{2/3}\rceil`$ gives the first bound. If $`p`$ is constant and $`U_0=0`$, the function $`F_c`$ is non-decreasing in $`v`$ with values in $`[0,\lambda/(2p)]`$, the two sums are its lower and upper Riemann sums, and these differ from the integral by at most $`\ell\lambda/(2p)`$; then $`|n(c)-\Phi(c)|\le M+\lambda\ell/(2\pi p)`$, and $`M=\lceil\lambda^{1/2}\rceil`$ gives the second bound.

#### B.5. Summation over $`j`$.

By B.1, (42) and (43), with $`\theta=3\eta`$ for the lower bound and $`\theta=-2\eta`$ for the upper bound, and with $`\rho(\lambda)`$ the right side of (43),
``` math
N(E)=\sum_{j=2}^{J_*}2(2j+1)\,\Phi\big(c_0t_j^2(1+\theta)\big)+O\Big(\lambda^2\big(r+\rho(\lambda)\big)\Big)
```
in the sense of a lower and an upper bound. Since $`(j-1)^2\le2t_j^2=(j-1)(j+2)\le(j+1)^2`$ and $`\Phi`$ is non-increasing, $`\Psi(j+1)\le\Phi(c_0t_j^2(1+\theta))\le\Psi(j-1)`$ with $`\Psi(\tau)=\Phi\big(\tfrac12c_0(1+\theta)\tau^2\big)`$. The function $`\Psi`$ is non-increasing, bounded by $`C\lambda`$, and vanishes for $`\tau\ge C\lambda`$; replacing the sum over $`j`$ by an integral, and shifting the argument by one, each changes the result by $`O(\lambda^2)`$. Finally, by $`\int_0^\infty\tau(\mathsf A^2-\mathsf B\tau^2)_+^{1/2}d\tau=\mathsf A^3/(3\mathsf B)`$ with $`\mathsf A=\lambda/(2p)`$ and $`\mathsf B=c_0(1+\theta)/(2v^2p)`$,
``` math
\int_0^\infty4\tau\,\Psi(\tau)\,d\tau=\frac4\pi\int_\epsilon^1\frac{\lambda^3v^2}{12\,c_0(1+\theta)\,p(v)^2}\,dv=\frac{\lambda^3}{3\pi c_0(1+\theta)}\int_\epsilon^1\frac{v^2}{p(v)^2}\,dv .
```
Hence $`N(E)=\frac{\lambda^3}{3\pi c_0}\int_\epsilon^1v^2p^{-2}dv\,\big(1+O(\eta)\big)+O\big(\lambda^2/\eta+\lambda^2\rho(\lambda)\big)`$. Choosing $`\eta=\lambda^{-1/2}`$ and inserting $`\lambda=E/(32\pi^2)`$ gives the theorem, with remainder $`O(E^{8/3})`$ in general and $`O(E^{5/2})`$ when $`p`$ is constant and $`U_0=0`$. 0◻

# Appendix C. Proof of Proposition 6.2

Fix $`K`$; all operators act on the Fock space of the first $`K`$ modes, and $`H=H_K`$. By (17), $`H=\sum_i\omega_ib_i^\dagger b_i+E_0`$ with $`a=Ub+\overline Vb^\dagger`$, and the matrix $`\big(\begin{smallmatrix}U&\overline V\\V&\overline U\end{smallmatrix}\big)`$ is symplectic, so that besides $`U^\dagger U-V^\dagger V=1`$ one has $`UU^\dagger-\overline VV^{T}=1`$. Let $`\Omega_b`$ be the vacuum of the $`b_i`$, $`\mathcal D_b`$ the span of the eigenvectors $`\prod_i(b_i^\dagger)^{m_i}\Omega_b`$ of $`H`$, $`N_b=\sum_ib_i^\dagger b_i`$, and $`\mathcal D_\infty=\bigcap_k\mathrm{Dom}(N_b^k)`$. Three standard facts are used.

1.  $`\mathcal D_\infty`$ is invariant under the $`a_n,a_n^\dagger,b_i,b_i^\dagger`$, on it creation and annihilation operators are adjoint to each other, and a polynomial $`\Pi`$ of degree $`d`$ in these operators satisfies $`\|\Pi\varphi\|\le C_\Pi\|(N_b+1)^{d/2}\varphi\|`$. Consequently, for $`\varphi\in\mathcal D_\infty`$ the spectral truncations $`\varphi_k=\mathbf 1[N_b\le k]\varphi\in\mathcal D_b`$ satisfy $`\varphi_k\to\varphi`$ and $`\Pi\varphi_k\to\Pi\varphi`$.

2.  With finitely many modes, every linear canonical transformation is implemented by a unitary that maps $`\mathcal D_\infty`$ onto itself: in the Schrödinger representation $`\mathcal D_\infty`$ is the Schwartz space and the unitary is a metaplectic operator (Folland, 1989, Chapter 4). In particular $`\mathcal D_K\subset\mathcal D_\infty`$.

3.  $`e^{\pm H/2}`$ map $`\mathcal D_b`$ onto itself, and on $`\mathcal D_b`$: $`e^{-H/2}b_i\,e^{H/2}=e^{\omega_i/2}b_i`$ and $`e^{-H/2}b_i^\dagger e^{H/2}=e^{-\omega_i/2}b_i^\dagger`$.

#### C.1. A conjugated creation operator.

For $`c\in\mathbb C^K`$ let $`a^\dagger(c)=\sum_nc_na_n^\dagger`$. Since $`a^\dagger=Vb+\overline Ub^\dagger`$,
``` math
a^\dagger(c)=\sum_i\big(p_ib_i+r_ib_i^\dagger\big),\qquad p=V^{T}c,\quad r=U^\dagger c ,
```
and by (F3), on $`\mathcal D_b`$,
``` math
\begin{equation}
\tag{44}
\begin{aligned}
C_c&:=e^{-H/2}a^\dagger(c)\,e^{H/2}=\sum_i\big(e^{\omega_i/2}p_i\,b_i+e^{-\omega_i/2}r_i\,b_i^\dagger\big),\\
[C_c,C_c^{*}]&=\mathsf D(c):=\sum_i\big(e^{\omega_i}|p_i|^2-e^{-\omega_i}|r_i|^2\big),
\end{aligned}
\end{equation}
```
where $`C_c^{*}`$ is the formal adjoint. Conjugation with $`e^{H/2}`$ multiplies the annihilation part of $`a^\dagger(c)`$ by $`e^{\omega_i/2}`$ and divides its creation part by the same factor. If $`\mathsf D(c)>0`$ the annihilation part dominates and $`C_c`$ is a multiple of an annihilation operator, although $`a^\dagger(c)`$ is a creation operator.

#### C.2. For large $`K`$ there is $`c`$ with $`\mathsf D(c)>0`$.

Since $`\sum_i|r_i|^2=\langle c,UU^\dagger c\rangle=\|c\|^2+\sum_i|p_i|^2`$ and $`e^{-\omega_i}\le1`$,
``` math
\mathsf D(c)\ \ge\ \sum_i\big(e^{\omega_i}-1\big)|p_i|^2-\|c\|^2=\big\langle c,\overline V(e^{\omega}-1)V^{T}c\big\rangle-\|c\|^2 .
```
The largest eigenvalue of the positive $`K\times K`$ matrix $`\overline V(e^\omega-1)V^{T}`$ is at least its trace divided by $`K`$, so a unit vector $`c`$ with $`\mathsf D(c)>0`$ exists as soon as
``` math
\begin{equation}
\tag{45}
\sum_i\big(e^{\omega_i}-1\big)\|v_i\|^2>K .
\end{equation}
```
Let $`W=\sum_i\|v_i\|^2=\|V\|_{\mathrm{HS}}^2`$. By Jensen’s inequality with weights $`\|v_i\|^2/W`$ and (17),
``` math
\sum_i\big(e^{\omega_i}-1\big)\|v_i\|^2\ \ge\ W\big(e^{|E_0|/W}-1\big).
```
The function $`W\mapsto W(e^{\mathsf E/W}-1)`$ is decreasing for fixed $`\mathsf E>0`$ and increasing in $`\mathsf E`$. By Lemma 3.5(d), $`W\le W_K:=C_V^2(1+\ln K)^2`$, and by Theorem C(ii) there are $`c_E>0`$ and $`K_1`$ with $`|E_0(K)|\ge c_EK`$ for $`K\ge K_1`$. So the left side of (45) is at least $`W_K\big(\exp[c_EK/W_K]-1\big)`$, which exceeds $`K`$ for all large $`K`$ because $`K/W_K\to\infty`$. This defines $`K_0`$.

#### C.3. Conclusion.

Let $`K\ge K_0`$, fix $`c`$ with $`\mathsf D(c)>0`$ and put $`\tilde b=\mathsf D(c)^{-1/2}C_c`$, so that $`[\tilde b,\tilde b^{*}]=1`$. The assignment $`b_1\mapsto\tilde b`$ extends to a linear canonical transformation, so by (F2) there is a unitary $`\mathcal U`$, mapping $`\mathcal D_\infty`$ onto itself, with $`\mathcal Ub_1\mathcal U^{-1}=\tilde b`$ on $`\mathcal D_\infty`$.

Let $`\psi\in\mathcal D_K\cap\mathrm{Dom}(e^{H/2})`$ contain at most $`N`$ quanta of the modes $`a_n`$, and let $`\Psi=e^{H/2}\psi`$. For $`\varphi\in\mathcal D_b`$, using the self-adjointness of $`e^{H/2}`$, the definition (44) and (F1),
``` math
\big\langle\Psi,C_c^{\,N+1}\varphi\big\rangle=\big\langle\psi,e^{H/2}C_c^{\,N+1}\varphi\big\rangle=\big\langle\psi,a^\dagger(c)^{N+1}e^{H/2}\varphi\big\rangle=\big\langle a(c)^{N+1}\psi,e^{H/2}\varphi\big\rangle=0 ,
```
because $`a(c)=\sum_n\overline{c_n}a_n`$ lowers the number of $`a`$-quanta and $`\psi`$ has at most $`N`$. By (F1) the equality $`\langle\Psi,\tilde b^{\,N+1}\varphi\rangle=0`$ extends to all $`\varphi\in\mathcal D_\infty`$. Take $`\varphi=\mathcal U\chi`$ with $`\chi\in\mathcal D_b`$: then $`\tilde b^{\,N+1}\mathcal U\chi=\mathcal Ub_1^{N+1}\chi`$, and $`b_1^{N+1}\mathcal D_b=\mathcal D_b`$. So $`\Psi`$ is orthogonal to $`\mathcal U\mathcal D_b`$, which is dense. Hence $`\Psi=0`$ and $`\psi=e^{-H/2}\Psi=0`$. The statements about $`\langle\Omega,e^{H_K+r}\Omega\rangle`$ and about the Weyl-ordered operator follow because $`\Omega\in\mathcal D_K`$ and constants do not change the domain. 0◻

*An exact criterion.* Substituting $`c=(U^\dagger)^{-1}e^{\omega/2}g`$ shows that a vector $`c`$ with $`\mathsf D(c)>0`$ exists if and only if
``` math
\begin{equation}
\tag{46}
\big\|e^{\omega/2}\,U^{-1}\overline V\,e^{\omega/2}\big\|>1 ,
\end{equation}
```
and C.3 applies at every $`K`$ at which (46) holds. The matrix $`\tau=U^{-1}\overline V`$ is the squeezing matrix of the vacuum, $`\Omega\propto\exp(-\tfrac12\sum\tau_{ij}b_i^\dagger b_j^\dagger)\Omega_b`$, and $`\Omega\in\mathrm{Dom}(e^{H/2})`$ if and only if the norm in (46) is less than one. So below the threshold the vacuum is in the form domain, and above it no finite-particle vector is. The values of $`K_0`$ quoted in Sections 6 and 10.2 are the smallest $`K`$ at which (46) holds, computed by `check_expdomain.py`: $`K_0=1,2,3,5,8`$ for $`s_p=10,20,50,100,200`$ at $`\epsilon=0.1`$.

# Appendix D. Numerical methods and reproducibility

*Kernels.* The integrals (14) and (35) are evaluated with a composite 16-point Gauss–Legendre rule with at least $`24K`$ nodes for $`K`$ modes, that is at least twelve nodes per oscillation of the fastest integrand.

*Frequencies, ground values and Bogoliubov matrices.* One-particle frequencies are the positive eigenvalues of the Hermitian matrix $`\mathcal M^{1/2}\eta\mathcal M^{1/2}`$; no non-Hermitian eigenproblem is solved and no imaginary parts are discarded. Two diagnostics are recorded with every spectrum: the smallest eigenvalue of $`\mathcal M`$, which must be positive, and the largest difference between a positive eigenvalue and the modulus of its negative partner, which must vanish; it is below $`10^{-9}`$ in every run. The Weyl-ordered ground value is $`\tfrac14\|\mathcal M^{1/2}\eta\mathcal M^{1/2}\|_1`$ and the normal-ordered one is obtained by subtracting $`\tfrac12\operatorname{Tr}A`$. The matrices $`U,V`$ are obtained from the eigenvectors $`W`$ of $`\mathcal M^{1/2}\eta\mathcal M^{1/2}`$ with positive eigenvalue as $`\mathcal M^{-1/2}W\omega^{1/2}`$, and the identity $`E_0=-\sum\omega_i\|v_i\|^2`$ is checked against the trace formula. On proper subintervals $`[\epsilon,v]`$, $`v<1`$, the matrix $`\mathcal M`$ in the basis of the full interval is too ill-conditioned for this at large $`K`$, which is why Proposition 6.2 carries no numerical statement for $`v<1`$.

*Fock space.* The illustrations of Section 10 use the space of at most $`n_{\max}`$ quanta in $`K`$ modes, with the Wick-ordered exponential formed from (18) by matrix exponentials. The numbers in §7.5 are computed from the closed formulas of Section 7 for vectors with at most three quanta and involve no truncation of occupation numbers.

*Fits.* The counting constants are obtained by least squares of $`N(E)`$ against $`CE^3+C'E^2+C''E`$ on the range where neither the radial cutoff nor the angular cutoff affects the count; the test suite regenerates the fit instead of reading a stored value.

*Convergence diagnostics* (`check_revision.py`). Quadrature: doubling the number of nodes from $`24K`$ to $`48K`$ at the largest resolution of the clock computations, $`K=512`$ on $`[\epsilon,1]`$, changes the entries of $`A`$ and $`B`$ by at most $`5\times10^{-10}`$ and leaves $`E^W_0`$ and $`E_0=-618.475`$ unchanged to the printed precision; for the cap cost at $`K=128`$, $`j=200`$, it leaves $`\|V_{j,K}\|_{\mathrm{HS}}^2=0.80783`$ and the lowest frequency unchanged to eight digits. Cutoffs of the counting fit: with $`(K,J)=(48,120)`$, $`(64,140)`$ and $`(96,180)`$ the valid windows end at $`E=9265`$, $`11869`$ and $`15092`$, and the fitted constant is $`0.979`$, $`0.992`$ and $`0.990`$ times $`(1-\epsilon^3)/(1152\pi^7)`$. The spread of about $`1\%`$ is the finite-range effect of the lower-order terms and shows that the fit is stable under changes of cutoff; it is not a convergence proof, and the fit model’s $`E^2`$ term is a modelling choice, since the proved remainder is $`O(E^{5/2})`$.

<div class="center">

| Script | Results |
|:---|:---|
| `check_kernels.py` | Lemmas 2.1, 3.1–3.4 |
| `check_gaussian.py` | Lemmas 4.1, 4.2; Theorem A |
| `check_weyl.py` | Theorems B, C; §6.4 |
| `check_expdomain.py` | Lemma 3.5; Propositions 5.3, 6.1, 6.2 |
| `check_closability.py` | Theorem D(i); Corollary 7.3; §7.5 |
| `check_singular.py` | Theorem D(ii); §7.5 |
| `check_counting.py` | Theorems E, F |
| `check_angular.py` | Proposition 9.4; Theorem G |
| `check_combined.py` | Table 3; Lemma 9.6; Proposition 9.7 |
| `check_fock.py` | Section 10; subspace cosines |
| `check_sensitivity.py` | dependence on $`\epsilon`$ (§10.2) |
| `check_revision.py` | Theorem C(iii); Propositions 6.5, 10.1; convergence diagnostics |
| `test_all.py` | automated checks of the statements above, all recomputed |
| `make_figure.py` | Figure 2 |

</div>

All logs were produced with Python 3.13.5, NumPy 2.5.3, SciPy 1.18.1 and Matplotlib 3.11.2 (`requirements.txt`); `run_all.sh` regenerates them and stops at the first failure. Unless stated, $`\epsilon=0.1`$, $`s_p=1`$ and $`s=1`$; the quadratic kernels and ground values of the focusing integral scale as $`1/s_p`$ and all cost quantities as $`1/s`$, as shown in the theorems, while the exponential clock does not scale.

*Priority.* The source was posted on 25 November 2026. Searches of arXiv and Semantic Scholar on 26 November 2026 found no response to it. The mechanisms are classical and are credited in Section 1.3; in particular the phenomena behind Theorems C and G are those of Helfer (1996, 1999) and of Torre and Varadarajan (1999).

# Acknowledgements, AI use and licence

Several steps originate in anonymous expert comments on drafts: the trace-norm route to the sharp constant in Theorem B; the null sequence of two-particle vectors for Theorem D and the high-frequency pair correction for its second part; the closed form (39); the single-mode variational argument behind Theorem G; the observation that the source’s harmonics carry the tensor norm; the separation of the local, end-point, pinning and angular mechanisms; the expansion behind Proposition 6.5; the closed form of $`u_\lambda`$ in Proposition 10.1; and the route to the lower bound in Theorem C(iii). All are derived here in full, and any errors are the author’s.

This paper was prepared with substantial assistance from AI systems, which were used for derivations, computations, literature searches and drafting. The proofs, computations and citations were checked by AI-assisted review, including an AI-assisted cross-model review, and by the accompanying scripts; the paper has not been peer reviewed. The author is listed as Anonymous.

The text of this paper is dedicated to the public domain under CC0 1.0; the accompanying code is released under the MIT licence.

# References

**The source, null-surface quantisation and black-hole entropy**

Chandrasekaran, V. (2026). *An algebraic quantization of gravity from the null cone* (Version 1) \[Preprint\]. arXiv. <https://arxiv.org/abs/2611.34924v1>

Bak, S.-E., Parikh, M., Sarkar, S., & Setti, F. (2024). Quantum-gravitational null Raychaudhuri equation. *Journal of High Energy Physics, 2024*(7), 214. <https://doi.org/10.1007/JHEP07(2024)214>

Ciambelli, L., Freidel, L., & Leigh, R. G. (2024). Quantum null geometry and gravity. *Journal of High Energy Physics, 2024*(12), 028. <https://doi.org/10.1007/JHEP12(2024)028>

Ciambelli, L., & Klinger, M. S. (2026). *Quantization of gravity on null hypersurfaces* (Version 1) \[Preprint\]. arXiv. <https://arxiv.org/abs/2607.07785v1>

Freidel, L., & Kirklin, J. (2026). Gravitational null rays: Covariant quantization and the dressing time. *Journal of High Energy Physics, 2026*(8), 130. <https://doi.org/10.1007/JHEP08(2026)130>

Sen, A. (2013). Logarithmic corrections to Schwarzschild and other non-extremal black hole entropy in different dimensions. *Journal of High Energy Physics, 2013*(4), 156. <https://doi.org/10.1007/JHEP04(2013)156>

Wieland, W. (2025). Quantum geometry of the light cone: Fock representation and spectrum of radiated power. *Classical and Quantum Gravity, 42*(19), 195006. <https://doi.org/10.1088/1361-6382/ae0235>

**Quantum inequalities, Hamiltonians of linear fields and local Wick powers**

Fewster, C. J., & Hollands, S. (2005). Quantum energy inequalities in two-dimensional conformal field theory. *Reviews in Mathematical Physics, 17*(5), 577–612. <https://doi.org/10.1142/S0129055X05002406>

Fewster, C. J., & Roman, T. A. (2003). Null energy conditions in quantum field theory. *Physical Review D, 67*(4), 044003. <https://doi.org/10.1103/PhysRevD.67.044003>

Helfer, A. D. (1996). The stress–energy operator. *Classical and Quantum Gravity, 13*(11), L129–L134. <https://doi.org/10.1088/0264-9381/13/11/002>

Helfer, A. D. (1999). *The Hamiltonians of linear quantum fields: II. Classically positive Hamiltonians* \[Preprint\]. arXiv. <https://arxiv.org/abs/hep-th/9908012v3>

Hollands, S., & Wald, R. M. (2001). Local Wick polynomials and time ordered products of quantum fields in curved spacetime. *Communications in Mathematical Physics, 223*(2), 289–326. <https://doi.org/10.1007/s002200100540>

Hollands, S., & Wald, R. M. (2002). Existence of local covariant time ordered products of quantum fields in curved spacetime. *Communications in Mathematical Physics, 231*(2), 309–345. <https://doi.org/10.1007/s00220-002-0719-y>

Torre, C. G., & Varadarajan, M. (1999). Functional evolution of free quantum fields. *Classical and Quantum Gravity, 16*(8), 2651–2668. <https://doi.org/10.1088/0264-9381/16/8/306>

**Quadratic Hamiltonians and Bogoliubov transformations**

Bruneau, L., & Dereziński, J. (2007). Bogoliubov Hamiltonians and one-parameter groups of Bogoliubov transformations. *Journal of Mathematical Physics, 48*(2), 022101. <https://doi.org/10.1063/1.2435597>

Dereziński, J. (2017). Bosonic quadratic Hamiltonians. *Journal of Mathematical Physics, 58*(12), 121101. <https://doi.org/10.1063/1.5017931>

Folland, G. B. (1989). *Harmonic analysis in phase space* (Annals of Mathematics Studies, 122). Princeton University Press. <https://doi.org/10.1515/9781400882427>

Lill, S. (2025). Implementing Bogoliubov transformations beyond the Shale–Stinespring condition. *Journal of Statistical Physics, 192*(4), 44. <https://doi.org/10.1007/s10955-025-03415-y>

Nam, P. T., Napiórkowski, M., & Solovej, J. P. (2016). Diagonalization of bosonic quadratic Hamiltonians by Bogoliubov transformations. *Journal of Functional Analysis, 270*(11), 4340–4368. <https://doi.org/10.1016/j.jfa.2015.12.007>

Nielsen, E. B., & Rask, O. (2000). On the existence of exponentials of quadratic polynomials of field operators on Fock space. In R. Rebolledo (Ed.), *Stochastic analysis and mathematical physics* (pp. 101–107). Birkhäuser Boston. <https://doi.org/10.1007/978-1-4612-1372-7_8>

Ruijsenaars, S. N. M. (1978). On Bogoliubov transformations. II. The general case. *Annals of Physics, 116*(1), 105–134. <https://doi.org/10.1016/0003-4916(78)90006-4>

Shale, D. (1962). Linear symmetries of free boson fields. *Transactions of the American Mathematical Society, 103*(1), 149–167. <https://doi.org/10.1090/S0002-9947-1962-0137504-6>

Williamson, J. (1936). On the algebraic problem concerning the normal forms of linear dynamical systems. *American Journal of Mathematics, 58*(1), 141. <https://doi.org/10.2307/2371062>

**Operators, forms and measures**

Bogachev, V. I. (1998). *Gaussian measures*. American Mathematical Society. <https://doi.org/10.1090/surv/062>

Kato, T. (1995). *Perturbation theory for linear operators* (Reprint of the 2nd ed.). Springer. <https://doi.org/10.1007/978-3-642-66282-9>

Kay, B. S., & Wald, R. M. (1991). Theorems on the uniqueness and thermal properties of stationary, nonsingular, quasifree states on spacetimes with a bifurcate Killing horizon. *Physics Reports, 207*(2), 49–136. <https://doi.org/10.1016/0370-1573(91)90015-E>

Khavkine, I., & Moretti, V. (2015). Algebraic QFT in curved spacetime and quasifree Hadamard states: An introduction. In R. Brunetti, C. Dappiaggi, K. Fredenhagen & J. Yngvason (Eds.), *Advances in algebraic quantum field theory* (Mathematical Physics Studies, pp. 191–251). Springer. <https://doi.org/10.1007/978-3-319-21353-8_5>

Powers, R. T., & Størmer, E. (1970). Free states of the canonical anticommutation relations. *Communications in Mathematical Physics, 16*(1), 1–33. <https://doi.org/10.1007/BF01645492>

Reed, M., & Simon, B. (1975). *Methods of modern mathematical physics II: Fourier analysis, self-adjointness*. Academic Press.

Reed, M., & Simon, B. (1980). *Methods of modern mathematical physics I: Functional analysis* (Rev. and enl. ed.). Academic Press.

Robertson, H. P. (1929). The uncertainty principle. *Physical Review, 34*(1), 163–164. <https://doi.org/10.1103/PhysRev.34.163>

Simon, B. (1978). A canonical decomposition for quadratic forms with applications to monotone convergence theorems. *Journal of Functional Analysis, 28*(3), 377–385. <https://doi.org/10.1016/0022-1236(78)90094-0>
