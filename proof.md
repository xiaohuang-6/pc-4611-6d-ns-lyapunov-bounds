# PC-004611 — Analytical Bounds, Kolmogorov-Flow Stability Dichotomy, EDQNM Triad Geometry, and 16-Shard Resolution Audit for Six-Dimensional Periodic Navier–Stokes Flow (Partial Result)

## Scope and Non-Overclaim Statement

This document presents a **partial result** toward **PC-004611** (*Persistence of non-chaotic turbulence versus high-Reynolds-number onset of positive Lyapunov exponents in six-dimensional Navier-Stokes flow*), posed from Clark, Armua, Ho & Berera (2022 [online 2021], `doi:10.1017/jfm.2021.878`, `arXiv:2105.15163`) and restated as open by Ho, Clark, Armua, Yang, Brener & Berera (2026, `doi:10.1103/5PX6-BH56`, `arXiv:2512.00449`).

It establishes **five rigorous, self-contained analytical and forensic-audit theorems**:

1. **Theorem 1** — Exact $d$-dimensional energy balance, Poincaré absorbing ball and Reynolds ceilings under constant-power forcing, exact 1D-projection integral-scale coefficient $c_d = \Gamma(d/2)\sqrt{\pi}/\Gamma((d+1)/2)$ exposing a factor-of-$15\pi/32 \in [1.47262155, 1.47262156]$ convention mismatch between the `PC-4611` diagnostic output and the 6D literature, and the exact $d$-dimensional Betchov identity with sharp trace-free symmetric enstrophy-production constant $4(d-2)/(3\sqrt{d(d-1)})$.
2. **Theorem 2** — Exact twin-trajectory perturbation energy balance (for identical forcing $\delta\mathbf{f} = 0$), sharp trace-free compression bound $\sqrt{(d-1)/d} = \sqrt{5/6}$, sharp Galerkin operator-norm non-chaos thresholds $\nu_c(\mathcal{K}, \varepsilon_{\mathrm{in}})$, a Schur-complement decay bound for pure $|\mathbf{k}| = 1$ flows, exact Liouville phase-space contraction sums and truncated-Euler Gibbs equipartition, and a sharp **$k_f = 1$ vs. $k_f = 2$ Kolmogorov-flow linear-stability dichotomy on $\mathbb{T}^6$** (anisotropic laminar base flows).
3. **Theorem 3** — Exact EDQNM error-cascade conservation laws, exact dimension-independent sharp lower bound $\inf_{\Omega(k)} g_d = -4/(3\sqrt{3})$ and linear upper bound $\sup_{\Omega(k)} g_d = d-1$ ($d \ge 2$) for the triad geometry kernel of Clark et al. (2022), exact rational negative witness $(k,p,q) = (100,7,96)$, exact triad-angle concentration moments, exact hypercube mode counts for $N = 12, 16$, Kolmogorov resolution grid sizing, and primary-source audit of `arXiv:2105.15163` and `arXiv:2512.00449`.
4. **Theorem 4** — Line-by-line numerical-method audit of the `PC-4611` pseudo-spectral solver (`solve.cpp`): 2/3-rule dealiasing, Hermitian weights, conservative divergence-form nonlinearity, identical-forcing twin advancement, exact Williamson 2N RK3 stability polynomial and real-axis limit $z_{\min} \in [-2.512745327, -2.512745326]$, worst-case viscous stiffness across all 16 runs, proof that no integer $|\mathbf{k}|^2$ has a half-integer square root (so `lround` is unambiguous), and exact shell-merging distortion in bins `b = 1, 2`.
5. **Theorem 5** — Complete SHA-256 integrity, internal consistency, autocorrelation/drift, thermalization, and resolution-convergence audit of all 16 archived `PC-4611` HPC shards (`data/results_0..15.json.gz`, $N \in \{12, 16\}$, $\nu \in [0.015, 0.090]$).

**PC-004611 remains OPEN.** This work does **not** prove global regularity or settle whether $\lambda(\mathrm{Re}_6) \le 0$ holds as $\mathrm{Re}_6 \to \infty$ for statistically stationary, homogeneous, isotropic 6D Navier–Stokes turbulence, nor does it establish a finite critical Reynolds number $\mathrm{Re}_c(6) > 40.4$. Rather, it supplies exact mathematical constraints, exposes a $47.3\%$ Reynolds-number convention discrepancy, and demonstrates rigorously that the apparent $\lambda > 0$ crossing on the $N = 12$ grid at $\nu = 0.020$ ($\mathrm{Re}_6 = 35.42$) is a **severe under-resolution artifact** reversed to $\lambda = -0.02072$ at $N = 16$ ($z_{10} = +14.76$, $z_{\mathrm{AC}} = +14.24$), while the lone positive $N = 16$ run ($\nu = 0.015$, $\mathrm{Re}_6 = 46.20$, $\lambda = +0.01212$) suffers an $85.41\%$ collapse from $N = 12$ and remains drastically under-resolved ($k_c\eta = 0.3810$, compared with $k_c\eta \ge 1.5$ requiring $N \ge 61$ and $k_c\eta \ge 2.0$ requiring $N \ge 82$).

All real enclosures reported below are computed independently by `verify.py` using FLINT `arb` at 120 decimal digits with strictly outward, non-degenerate decimal rounding derived from exact `arf.man_exp()` dyadic endpoints via integer floor/ceiling division.

---

## Theorem 1 — Exact $d$-Dimensional Energy Balance, Integral Scale Conversion, and Betchov Identity

Let $\mathbb{T}^d = [0, 2\pi]^d$ carry the normalized Lebesgue measure $\mu_d(dx) = (2\pi)^{-d} dx$, so Parseval's identity has unit constant: $\|\mathbf{u}\|_2^2 = \int_{\mathbb{T}^d} |\mathbf{u}|^2\,d\mu_d = \sum_{\mathbf{k} \in \mathbb{Z}^d} |\hat{\mathbf{u}}_{\mathbf{k}}|^2$. Consider zero-mean divergence-free velocity fields $\mathbf{u}$ ($\hat{\mathbf{u}}_0 = 0$, $\mathbf{k}\cdot\hat{\mathbf{u}}_{\mathbf{k}} = 0$) satisfying the incompressible Navier–Stokes equation
$$\partial_t \mathbf{u} + \mathbb{P}[(\mathbf{u}\cdot\nabla)\mathbf{u}] = \nu \Delta \mathbf{u} + \mathbf{f}, \qquad \nu > 0,$$
or its Galerkin projection onto any symmetric finite set $\mathcal{K} = -\mathcal{K} \subset \mathbb{Z}^d \setminus \{0\}$ with projection $\mathbb{P}_{\mathcal{K}}$:
$$\partial_t \mathbf{u} + \mathbb{P}_{\mathcal{K}}[(\mathbf{u}\cdot\nabla)\mathbf{u}] = \nu \Delta \mathbf{u} + \mathbb{P}_{\mathcal{K}}\mathbf{f}.$$

Define energy $E = \frac{1}{2}\|\mathbf{u}\|_2^2$, enstrophy $Z = \frac{1}{2}\|\nabla\mathbf{u}\|_2^2 = \frac{1}{2}\sum_{\mathbf{k}} |\mathbf{k}|^2 |\hat{\mathbf{u}}_{\mathbf{k}}|^2$, dissipation rate $\varepsilon_d = 2\nu Z$, and per-component rms speed $U = \sqrt{2E/d}$.

### 1.1 Constant-Power Negative-Damping Forcing and Poincaré Absorbing Ball

Let $\mathbf{f}(\mathbf{u}) = \frac{\varepsilon_{\mathrm{in}}}{2 E_f(\mathbf{u})}\mathbb{P}_{k_f}\mathbf{u}$ where $\varepsilon_{\mathrm{in}} > 0$ and $E_f(\mathbf{u}) = \frac{1}{2}\sum_{0 < |\mathbf{k}| \le k_f} |\hat{\mathbf{u}}_{\mathbf{k}}|^2 > 0$.

**Proof.** Taking the $L^2$ inner product with $\mathbf{u}$ and using the skew-symmetry $\langle \mathbb{P}_{\mathcal{K}}[(\mathbf{u}\cdot\nabla)\mathbf{u}], \mathbf{u}\rangle = \int u_i u_j \partial_j u_i\,d\mu_d = \frac{1}{2}\int \partial_j(u_j |\mathbf{u}|^2)\,d\mu_d = 0$ (since $\mathbf{u} \in \mathbb{P}_{\mathcal{K}}$ and $\nabla\cdot\mathbf{u} = 0$) plus $\langle \mathbf{f}(\mathbf{u}), \mathbf{u}\rangle = \frac{\varepsilon_{\mathrm{in}}}{2 E_f} (2 E_f) = \varepsilon_{\mathrm{in}}$, we obtain exactly:
$$\frac{dE}{dt} = \varepsilon_{\mathrm{in}} - 2\nu Z = \varepsilon_{\mathrm{in}} - \varepsilon_d.$$
On $\mathbb{T}^d$ with zero mean, $|\mathbf{k}| \ge 1$ gives $Z \ge E$. On any finite Galerkin set $\mathcal{K}$ with $k_{\max} = \max_{\mathbf{k}\in\mathcal{K}}|\mathbf{k}|$, we also have $Z \le k_{\max}^2 E$. Hence:
$$\varepsilon_{\mathrm{in}} - 2\nu k_{\max}^2 E \le \frac{dE}{dt} \le \varepsilon_{\mathrm{in}} - 2\nu E.$$
Applying Grönwall's inequality gives, for all $t \ge 0$ (whenever $E_f(\mathbf{u}) > 0$):
$$\frac{\varepsilon_{\mathrm{in}}}{2\nu k_{\max}^2} + \left(E(0) - \frac{\varepsilon_{\mathrm{in}}}{2\nu k_{\max}^2}\right)e^{-2\nu k_{\max}^2 t} \le E(t) \le \frac{\varepsilon_{\mathrm{in}}}{2\nu} + \left(E(0) - \frac{\varepsilon_{\mathrm{in}}}{2\nu}\right)e^{-2\nu t}.$$
Therefore $\frac{\varepsilon_{\mathrm{in}}}{2\nu k_{\max}^2} \le \liminf_{t\to\infty} E(t) \le \limsup_{t\to\infty} E(t) \le \frac{\varepsilon_{\mathrm{in}}}{2\nu}$, and integrating $dE/dt = \varepsilon_{\mathrm{in}} - \varepsilon_d$ over $[0, T]$ gives
$$\lim_{T\to\infty}\frac{1}{T}\int_0^T \varepsilon_d(t)\,dt = \varepsilon_{\mathrm{in}}, \qquad \lim_{T\to\infty}\frac{1}{T}\int_0^T Z(t)\,dt = \frac{\varepsilon_{\mathrm{in}}}{2\nu}$$
unconditionally for every Galerkin truncation $\mathcal{K}$ (and for any globally bounded continuum solution). *(Note: on $\mathbb{T}^6$, the upper bound $\limsup E \le \varepsilon_{\mathrm{in}}/(2\nu)$ holds equally for smooth continuum solutions; only the lower bound uses finite $k_{\max}$.)*

### 1.2 Exact $d$-Dimensional Integral Length Scale and Reynolds Ceilings

For a statistically isotropic incompressible velocity field in $\mathbb{R}^d$ with energy spectrum $E(k)$ satisfying $\int_0^\infty E(k)\,dk = E = \frac{d}{2} U^2$, the isotropic spectral tensor is $\Phi_{ij}(\mathbf{k}) = \frac{2 E(k)}{(d-1) S_d k^{d-1}}(\delta_{ij} - k_i k_j / k^2)$, where $S_d = 2\pi^{d/2}/\Gamma(d/2)$ is the area of $S^{d-1}$. The longitudinal integral length scale $L_d = \int_0^\infty f(r)\,dr = \frac{\pi}{U^2}\int_{\mathbb{R}^{d-1}} \Phi_{11}(0, \mathbf{k}_\perp)\,d^{d-1}k_\perp$ evaluates to:
$$L_d = \frac{c_d}{U^2}\int_0^\infty \frac{E(k)}{k}\,dk, \qquad c_d = \frac{2\pi S_{d-1}}{(d-1) S_d} = \frac{\Gamma(d/2)\sqrt{\pi}}{\Gamma((d+1)/2)}.$$
This agrees identically with Eq. (4.1b) (`\label{eq:L}`) of Clark et al. (2022) and the unnumbered integral-scale equation in Sec. *Simulations* of Ho et al. (2026).

Evaluating at $d = 3$ and $d = 6$:
$$c_3 = \frac{\Gamma(3/2)\sqrt{\pi}}{\Gamma(2)} = \frac{\pi}{2}, \qquad c_6 = \frac{\Gamma(3)\sqrt{\pi}}{\Gamma(7/2)} = \frac{2\sqrt{\pi}}{\frac{15}{8}\sqrt{\pi}} = \frac{16}{15}.$$
Hence the exact conversion between `PC-4611`'s 3D-convention integral scale $L_3$ (used in `solve.cpp`) and the 6D-convention $L_6$ used in Clark et al. (2022) and Ho et al. (2026) is:
$$\frac{L_6}{L_3} = \frac{\mathrm{Re}_6}{\mathrm{Re}_3} = \frac{32}{15\pi} \in [0.679061090, 0.679061091], \qquad \frac{\mathrm{Re}_3}{\mathrm{Re}_6} = \frac{15\pi}{32} \in [1.47262155, 1.47262156].$$
Thus reported `Re` values in `PC-4611` are **$47.26\%$ larger** than the corresponding $\mathrm{Re}_6$ values (ignoring the minor `lround` binning shift documented in Theorem 4).

Furthermore, on $\mathbb{T}^d$ with $k \ge 1$, $\int k^{-1} E(k)\,dk \le E = \frac{d}{2} U^2$, giving exact asymptotic ceilings:
$$L_d \le \frac{d}{2} c_d, \qquad \limsup_{t\to\infty}\mathrm{Re}_d(t) \le \frac{\sqrt{d}\,c_d}{2}\,\varepsilon_{\mathrm{in}}^{1/2}\nu^{-3/2}.$$
At `PC-4611`'s $\varepsilon_{\mathrm{in}} = 1/10$ and $\nu = 9/100$ ($d = 6$):
- $E_{\max} = \frac{5}{9} \in [0.555555555, 0.555555556]$ (shard 8 ends at $E(144) = 0.554551$, i.e., $99.82\%$ of the ceiling).
- $L_{6,\max} = \frac{16}{5} = 3.2$, $L_{3,\max} = \frac{3\pi}{2} \in [4.71238898, 4.71238899]$ (shard 8 mean $L_3 = 4.6115$, $97.86\%$ of the ceiling).
- $\mathrm{Re}_{6,\max} \in [15.3006749, 15.3006750]$, $\mathrm{Re}_{3,\max} \in [22.5321037, 22.5321038]$ (shard 8 mean $\mathrm{Re}_3 = 20.21$, $\mathrm{Re}_6 = 13.72$).

### 1.3 Exact $d$-Dimensional Betchov Identity and Sharp Enstrophy-Production Bound

Let $A_{ij} = \partial_j u_i = S_{ij} + W_{ij}$ with symmetric strain $S = \frac{1}{2}(A + A^T)$ ($\operatorname{tr} S = 0$), skew-symmetric part $W = \frac{1}{2}(A - A^T)$, and vorticity 2-form $\Omega = -2W$ ($\Omega_{ij} = \partial_i u_j - \partial_j u_i$).

**Proof.** For any smooth periodic divergence-free field $\mathbf{u}$ on $\mathbb{T}^d$ (including every $\mathbf{u} \in \mathbb{P}_{\mathcal{K}}$):
$$\operatorname{tr}(A^3) = \partial_j u_i\,\partial_k u_j\,\partial_i u_k = \partial_j(u_i\,\partial_k u_j\,\partial_i u_k) - u_i(\partial_k\partial_j u_j)\partial_i u_k - \frac{1}{2}\partial_i(u_i\,\partial_k u_j\,\partial_j u_k) + \frac{1}{2}(\partial_i u_i)(\partial_k u_j\,\partial_j u_k).$$
Integrating over $\mathbb{T}^d$, the divergence terms vanish by periodicity and the remaining two vanish by $\nabla\cdot\mathbf{u} = 0$, proving the $d$-dimensional Betchov (1956) identity $\langle \operatorname{tr}(A^3)\rangle = 0$ for all $d \ge 2$. Expanding with $A = S + W$ and cyclicity of trace ($\operatorname{tr}(S^2 W) = \operatorname{tr}(W^3) = 0$):
$$\operatorname{tr}(A^3) = \operatorname{tr}(S^3) + 3\operatorname{tr}(S W^2), \qquad \operatorname{tr}(A^2 A^T) = \operatorname{tr}(S^3) - \operatorname{tr}(S W^2).$$
Hence $\langle \operatorname{tr}(S^3)\rangle = -3\langle \operatorname{tr}(S W^2)\rangle = -\frac{3}{4}\langle \operatorname{tr}(S\Omega^2)\rangle$ independently of $d \ge 3$. Taking the $L^2$ inner product of the Navier–Stokes equation with $-\Delta\mathbf{u}$ (for Galerkin truncations, $-\Delta\mathbf{u} \in \mathbb{P}_{\mathcal{K}}$ cancels $\mathbb{P}_{\mathcal{K}}$ by self-adjointness) yields:
$$\frac{1}{2}\frac{d}{dt}\|\nabla\mathbf{u}\|_2^2 + \nu\|\Delta\mathbf{u}\|_2^2 = \langle\mathbf{f}, -\Delta\mathbf{u}\rangle + P_Z, \qquad P_Z = -\langle \operatorname{tr}(A^2 A^T)\rangle = -\frac{4}{3}\langle\operatorname{tr}(S^3)\rangle = \langle\operatorname{tr}(S\Omega^2)\rangle.$$
(In $d=3$, $\operatorname{tr}(S\Omega^2) = \omega_i S_{ij}\omega_j$ recovers classical vortex stretching.)

For any real symmetric trace-free $d\times d$ matrix $S$ with eigenvalues $\mu_1 \le \dots \le \mu_d$, $\sum_i \mu_i = 0$, $\sum_i \mu_i^2 = \|S\|_F^2 = 1$, Lagrange multipliers give $\mu_i^2 - \frac{1}{d} - \alpha \mu_i = 0$, so the extrema of $\sum_i \mu_i^3$ occur when the eigenvalues take at most two values: $k$ copies of $a$ and $d-k$ copies of $-ka/(d-k)$. Setting $a = -\sqrt{(d-k)/(dk)}$ gives $\sum_i \mu_i^3 = \frac{2k - d}{\sqrt{dk(d-k)}}$, whose maximum magnitude occurs at $k = 1$ (or $k = d-1$), yielding the **sharp** bound:
$$|\operatorname{tr}(S^3)| \le \frac{d-2}{\sqrt{d(d-1)}}\|S\|_F^3 \implies |P_Z| \le \frac{4(d-2)}{3\sqrt{d(d-1)}}\langle\|S\|_F^3\rangle.$$
Evaluating: $d = 2$ gives $0$ (enstrophy conservation); $d = 3$ gives $\frac{2\sqrt{6}}{9} \in [0.544331053, 0.544331054]$; $d = 6$ gives $\frac{8\sqrt{30}}{45} \in [0.973728991, 0.973728992]$ (larger by $4/\sqrt{5} \in [1.78885438, 1.78885439]$). Equality is witnessed rationally at $d=6$ by $S = \operatorname{diag}(-5,1,1,1,1,1)$ ($\operatorname{tr} S^3 = -120$, $\|S\|_F^2 = 30$, $120^2/30^3 = 16/30$). Both matrix trace identities are verified exactly in $\mathbb{Q}$ in `verify.py`. $\square$

---

## Theorem 2 — Twin-Trajectory Lyapunov Bounds, Liouville Trace, and Kolmogorov-Flow Dichotomy on $\mathbb{T}^6$

### 2.1 Exact Perturbation Energy Identity and Compression Bound

When two trajectories $\mathbf{u}, \mathbf{v}$ share the **identical forcing field** $\mathbf{f}(\mathbf{u})$ at all times ($\delta\mathbf{f} = 0$, matching both the PC-4611 definition and `solve.cpp`'s `driver = &u`), their difference $\mathbf{w} = \mathbf{v} - \mathbf{u}$ obeys
$$\partial_t \mathbf{w} + \mathbb{P}_{\mathcal{K}}[(\mathbf{u}\cdot\nabla)\mathbf{w} + (\mathbf{w}\cdot\nabla)\mathbf{u} + (\mathbf{w}\cdot\nabla)\mathbf{w}] = \nu\Delta\mathbf{w}$$
(with $(\mathbf{w}\cdot\nabla)\mathbf{w}$ dropped for infinitesimal tangent vectors; $\mathbb{P}_{\mathcal{K}} = \mathbb{P}$ in the continuum).

**Proof.** Taking the $L^2$ inner product with $\mathbf{w}$ cancels both $\langle (\mathbf{u}\cdot\nabla)\mathbf{w}, \mathbf{w}\rangle = 0$ and $\langle (\mathbf{w}\cdot\nabla)\mathbf{w}, \mathbf{w}\rangle = 0$ identically (skew-symmetry), while $\int w_i (\partial_j u_i) w_j\,d\mu_d = \int w_i S_{ij}(\mathbf{u}) w_j\,d\mu_d$ since $W$ is antisymmetric. Therefore, for both infinitesimal perturbations and finite twin differences:
$$\frac{1}{2}\frac{d}{dt}\|\mathbf{w}\|_2^2 = -\nu\|\nabla\mathbf{w}\|_2^2 - \int_{\mathbb{T}^d} \mathbf{w}^T S(\mathbf{u})\mathbf{w}\,d\mu_d.$$
Using Poincaré $\|\nabla\mathbf{w}\|_2^2 \ge \|\mathbf{w}\|_2^2$ and $-\mathbf{e}^T S\mathbf{e} \le -\mu_{\min}(S) \le \sqrt{\frac{d-1}{d}}\|S\|_F$ (sharp for trace-free symmetric $S$, attained at $\mu = (-\sqrt{(d-1)/d}, (d(d-1))^{-1/2}, \dots)$), Grönwall gives the maximal Lyapunov exponent bound:
$$\lambda \le -\nu + \limsup_{T\to\infty}\frac{1}{T}\int_0^T \sup_{x\in\mathbb{T}^d}\bigl(-\mu_{\min}(S(\mathbf{u}(x,t)))\bigr)\,dt \le -\nu + \sqrt{\frac{d-1}{d}}\limsup_{T\to\infty}\frac{1}{T}\int_0^T \|S(\mathbf{u}(t))\|_{F,\infty}\,dt.$$
At $d = 6$, $\sqrt{5/6} \in [0.912870929, 0.912870930]$ (vs. $\sqrt{2/3} \in [0.816496580, 0.816496581]$ at $d = 3$). This rigorously proves that only **local compression** ($\mu_{\min}(S) < 0$) generates perturbation energy, formalizing the qualitative mechanism noted by Ho et al. (2026).

### 2.2 Sharp Galerkin Global Non-Chaos Threshold and Pure $|\mathbf{k}| = 1$ Schur Bound

Partition any symmetric Galerkin set $\mathcal{K} = \mathcal{K}^+ \sqcup (-\mathcal{K}^+)$. For each conjugate pair $\{\mathbf{k}, -\mathbf{k}\}$ with $\hat{\mathbf{u}}_{\mathbf{k}} = \mathbf{a} - i\mathbf{b}$ ($\mathbf{k}\cdot\mathbf{a} = \mathbf{k}\cdot\mathbf{b} = 0$), its contribution to $S(x)$ is $-(\mathbf{k}\mathbf{v}^T + \mathbf{v}\mathbf{k}^T)$ where $\mathbf{v} = \mathbf{a}\sin(\mathbf{k}\cdot\mathbf{x}) + \mathbf{b}\cos(\mathbf{k}\cdot\mathbf{x}) \perp \mathbf{k}$ satisfies $|\mathbf{v}| \le |\hat{\mathbf{u}}_{\mathbf{k}}|$. Because a symmetric rank-2 matrix $-(\mathbf{k}\mathbf{v}^T + \mathbf{v}\mathbf{k}^T)$ with $\mathbf{k}\perp\mathbf{v}$ has eigenvalues $\pm|\mathbf{k}||\mathbf{v}|$, its operator norm is at most $|\mathbf{k}||\hat{\mathbf{u}}_{\mathbf{k}}|$. By triangle and Cauchy–Schwarz inequalities, using $\|\nabla\mathbf{u}\|_2^2 = 2\sum_{\mathbf{k}\in\mathcal{K}^+} |\mathbf{k}|^2 |\hat{\mathbf{u}}_{\mathbf{k}}|^2$ and $|\mathcal{K}^+| = |\mathcal{K}|/2$:
$$\|S(\mathbf{u})\|_{\mathrm{op},\infty} \le \sum_{\mathbf{k}\in\mathcal{K}^+} |\mathbf{k}||\hat{\mathbf{u}}_{\mathbf{k}}| \le \frac{\sqrt{|\mathcal{K}|}}{2}\|\nabla\mathbf{u}\|_2.$$
This bound is **sharp**: for a single pair $\mathbf{k} = \pm\mathbf{e}_1$, $\mathbf{u} = 2\cos(x_1)\mathbf{e}_2$, we have $|\mathcal{K}| = 2$, $\|\nabla\mathbf{u}\|_2^2 = 2$, and $\|S\|_{\mathrm{op},\infty} = 1 = \frac{\sqrt{2}}{2}\sqrt{2}$.

Combining with Jensen's inequality and Theorem 1's exact average $\overline{\|\nabla\mathbf{u}\|_2^2} = \varepsilon_{\mathrm{in}}/\nu$ yields unconditional global contraction ($\lambda < 0$ for every initial condition and forcing path with $\overline{\|\nabla\mathbf{u}\|_2^2} = \varepsilon_{\mathrm{in}}/\nu$) whenever
$$\nu > \nu_c^{\mathrm{op}}(\mathcal{K}, \varepsilon_{\mathrm{in}}) := \left(\frac{|\mathcal{K}|\,\varepsilon_{\mathrm{in}}}{4}\right)^{1/3}.$$
On `PC-4611`'s grids ($\varepsilon_{\mathrm{in}} = 0.1$):
- $N = 12$ ($k_c = 3$, $|\mathcal{K}_{12}| = 117{,}648$): $\nu_c^{\mathrm{op}} \in [14.3276463, 14.3276464]$.
- $N = 16$ ($k_c = 5$, $|\mathcal{K}_{16}| = 1{,}771{,}560$): $\nu_c^{\mathrm{op}} \in [35.3806079, 35.3806080]$.

These universal Cauchy–Schwarz thresholds are extremely conservative relative to `PC-4611`'s $\nu \in [0.015, 0.090]$.

For a **pure $|\mathbf{k}| = 1$ flow** $\mathbf{u}_1$ on $\mathbb{T}^6$ ($|\mathcal{K}_1| = 12$, so $\nu_c^{\mathrm{op}}(\mathcal{K}_1, \varepsilon_{\mathrm{in}}) = (3\varepsilon_{\mathrm{in}})^{1/3} \in [0.669432950, 0.669432951]$), decompose $\mathbf{w} = \mathbf{w}_1 + \mathbf{w}_\ge$ into $|\mathbf{k}| = 1$ and $|\mathbf{k}| \ge \sqrt{2}$ modes. Because $|\mathbf{k}_1 + \mathbf{k}_2|^2 = 2 + 2\mathbf{k}_1\cdot\mathbf{k}_2 \in \{0, 2, 4\}$ never equals $1$ for unit lattice vectors, the self-coupling $\langle\mathbf{w}_1, S(\mathbf{u}_1)\mathbf{w}_1\rangle$ vanishes identically. With $s = \|S(\mathbf{u}_1)\|_{\mathrm{op},\infty} < \nu$ and $\|\nabla\mathbf{w}_\ge\|_2^2 \ge 2\|\mathbf{w}_\ge\|_2^2$, Young's inequality with $\delta \in (0, 1)$ gives:
$$\frac{1}{2}\frac{d}{dt}\|\mathbf{w}\|_2^2 \le -\nu(1-\delta)\|\mathbf{w}_1\|_2^2 - \left(2\nu - s - \frac{s^2}{\delta\nu}\right)\|\mathbf{w}_\ge\|_2^2.$$
Balancing the two rates sets $\delta = \frac{s - \nu + \sqrt{(\nu-s)^2 + 4s^2}}{2\nu} \in (0, 1)$ and yields the strictly sharper decay rate
$$\lambda(\mathbf{u}_1) \le -\gamma(s, \nu), \qquad \gamma(s, \nu) = \frac{1}{2}\Bigl(3\nu - s - \sqrt{(\nu-s)^2 + 4s^2}\Bigr) > \nu - s \quad (0 < s < \nu).$$
At $s/\nu = 1/2$, $\gamma/\nu = (5 - \sqrt{5})/4 \in [0.690983005, 0.690983006] > 1/2$. Notice also why shard 8 (`N=16, nu=0.090`, $99.98\%$ energy in bin `b=1`) exhibits $\lambda = -0.10691 \in (-2\nu, -\nu) = (-0.18, -0.09)$: coupling into $|\mathbf{k}| \ge \sqrt{2}$ adds dissipation faster than the pure $|\mathbf{k}|=1$ Stokes rate $-\nu$.

### 2.3 Exact Liouville Phase-Space Contraction Rate and Truncated-Euler Equipartition

For any symmetric Galerkin set $\mathcal{K} \subset \mathbb{Z}^d \setminus \{0\}$ with fixed forcing ($\delta\mathbf{f} = 0$), the real phase space has dimension $D_{\mathcal{K}} = (d-1)|\mathcal{K}|$. In the nonlinear term $\mathbb{P}_{\mathbf{k},\alpha\beta}(-i k_\gamma \sum_{\mathbf{p}+\mathbf{q}=\mathbf{k}} \hat{u}_{\mathbf{p},\gamma}\hat{u}_{\mathbf{q},\beta})$, differentiating with respect to $\hat{u}_{\mathbf{k},\alpha}$ only selects $\mathbf{p} = 0$ or $\mathbf{q} = 0$, both absent since $0 \notin \mathcal{K}$. Thus the nonlinear vector field is strictly divergence-free in phase space, and the sum of all $D_{\mathcal{K}}$ Lyapunov exponents is an exact trajectory-independent constant:
$$\sum_{j=1}^{D_{\mathcal{K}}} \lambda_j = \operatorname{tr}(DF(\mathbf{u})) = -(d-1)\nu \sum_{\mathbf{k}\in\mathcal{K}} |\mathbf{k}|^2.$$
For the hypercube $\mathcal{K}_N = \{[-k_c, k_c]^d \setminus \{0\}\}$, $\sum_{\mathbf{k}\in\mathcal{K}_N} |\mathbf{k}|^2 = \frac{d}{3} k_c(k_c+1)(2k_c+1)^d$:
- $N = 12$ ($k_c = 3$, $d = 6$): $D_{12} = 588{,}240$, $\sum |\mathbf{k}|^2 = 2{,}823{,}576$, mean $\overline{|\mathbf{k}|^2} \in [24.0002039, 24.0002040]$, so $\bar{\lambda} \approx -24.0002\nu$.
- $N = 16$ ($k_c = 5$, $d = 6$): $D_{16} = 8{,}857{,}800$, $\sum |\mathbf{k}|^2 = 106{,}293{,}660$, mean $\overline{|\mathbf{k}|^2} \in [60.0000338, 60.0000339]$, so $\bar{\lambda} \approx -60.0000\nu$.

As an immediate corollary, in the inviscid unforced limit ($\nu = 0, \mathbf{f} = 0$), $\operatorname{tr}(DF) = 0$ preserves the canonical Gibbs measure $P(\hat{\mathbf{u}}) \propto e^{-\beta E(\hat{\mathbf{u}})}$, yielding equipartition per real solenoidal degree of freedom: $e_{\mathrm{dof}}(b) := E(b)/((d-1)n_{\mathcal{K}}(b)) = \text{const}$ (so $E_{\mathrm{eq}}(k) \propto k^5$ in the interior of $\mathbb{T}^6$, versus $k^2$ in 3D).

### 2.4 Sharp $k_f = 1$ vs. $k_f = 2$ Kolmogorov-Flow Linear-Stability Dichotomy on $\mathbb{T}^6$

> **Scope note:** The base flows below are **anisotropic laminar shear flows**, not isotropic turbulence. They demonstrate that any proof of $\lambda(\mathrm{Re}) \le 0$ for all $\mathrm{Re}$ in 6D periodic Navier–Stokes flow **cannot** rely solely on the 6D linearized operator or forcing amplitude; it must depend on the forcing wavenumber band and statistical/isotropic structure of the attractor.

**Part (a) ($k_f = 1$, linear stability for all $\mathrm{Re} > 0$).** Consider the exact stationary solution $\mathbf{u}_*(x) = U_0 \sin(x_2)\mathbf{e}_1$ on $\mathbb{T}^d$ ($d \ge 2$) under fixed forcing $\mathbf{f} = \nu U_0 \sin(x_2)\mathbf{e}_1$ ($\delta\mathbf{f} = 0$). Writing a normal mode $\mathbf{w}(x,t) = \hat{\mathbf{w}}(x_2,t) e^{i(k_1 x_1 + \mathbf{k}_\perp\cdot\mathbf{x}_\perp)}$ with $k_1 \in \mathbb{Z}$, $\mathbf{k}_\perp \in \mathbb{Z}^{d-2}$, and $\alpha = \sqrt{k_1^2 + |\mathbf{k}_\perp|^2}$:
- If $\alpha = 0$ ($x_2$-only mode): $w_2 = 0$ by incompressibility and $\partial_t w_j = \nu\partial_2^2 w_j$, giving decay rate $\le -\nu$.
- If $k_1 = 0$, $\alpha \ge 1$: $(\partial_t - \nu(\partial_2^2 - \alpha^2)) w_2 = 0$, so $w_2$ decays at rate $\le -\nu\alpha^2$; the remaining components are driven linearly by $-U_0\cos(x_2) w_2$ (at most algebraic $t\,e^{-\nu\alpha^2 t}$ growth), giving exponential rate $\le -\nu\alpha^2 \le -\nu$.
- If $k_1 \neq 0$, then $\alpha \ge 1$. Under Squire's transformation, $w_2(x_2,t) = \sum_{n\in\mathbb{Z}} c_n(t) e^{in x_2}$ obeys the decoupled 2D Orr–Sommerfeld system (with $K_n^2 = n^2 + \alpha^2$):
  $$K_n^2(\dot{c}_n + \nu K_n^2 c_n) = \frac{k_1 U_0}{2}\Bigl[(K_{n+1}^2 - 1)c_{n+1} - (K_{n-1}^2 - 1)c_{n-1}\Bigr].$$
  Equivalently, with $\zeta = -\Delta_2\phi$ and $w_2 = -i\alpha\phi$, $\partial_t\zeta + i k_1 U_0 \sin(x_2)(\zeta - \phi) = \nu\Delta_2\zeta$. Because $\alpha \ge 1$, the quadratic Lyapunov functional
  $$L[\phi] := \sum_{n\in\mathbb{Z}} K_n^2(K_n^2 - 1)|c_n|^2 \ge 0$$
  is positive semidefinite (vanishing only on $c_0$ when $\alpha = 1$). Taking the real part of the inner product with $\zeta - \phi$ annihilates the skew-Hermitian advection term identically, leaving:
  $$\frac{1}{2}\frac{d}{dt}L[\phi] = -\nu\sum_{n\in\mathbb{Z}} K_n^4(K_n^2 - 1)|c_n|^2 \le -\nu\alpha^2 L[\phi].$$
  Hence every $c_n(t)$ with $K_n^2 > 1$ decays as $O(e^{-\nu\alpha^2 t})$. In the sole kernel case ($\alpha = 1, n = 0$), $\dot{c}_0 + \nu c_0 = \frac{k_1 U_0}{2}(c_1 - c_{-1}) = O(e^{-\nu t})$, giving $|c_0(t)| = O((1+t)e^{-\nu t})$. The transverse normal-vorticity modes obey $(\partial_t + ik_1 U_0\sin(x_2) - \nu\Delta_2)\eta = \text{linear}(w_2)$, whose homogeneous semigroup contracts in $L^2$ at rate $\le -\nu\alpha^2$. Thus every Fourier sector has exponential rate $\le -\nu$.
- Finally, $\mathbf{w}(x,t) = e^{-\nu t}\cos(x_1)\mathbf{e}_2$ with $p = -U_0 e^{-\nu t}\cos(x_2)\sin(x_1)$ is an **exact** solution of both the linearized and full nonlinear 6D Navier–Stokes equations around $\mathbf{u}_*$ (verified identically in `verify.py` and symbolically), attaining $-\nu$.

Therefore, extending the 2D stability mechanism of Meshalkin & Sinai (1961) and Marchioro (1986) linearly to all $d \ge 2$, the 6D $k_f = 1$ Kolmogorov flow satisfies $\lambda(\mathbf{u}_*) = -\nu < 0$ for **all** $0 < \mathrm{Re} = U_0/\nu < \infty$.

**Part (b) ($k_f = 2$, finite critical Reynolds number on $\mathbb{T}^6$).** Now consider $\mathbf{u}_*(x) = U_0\sin(2 x_2)\mathbf{e}_1$ on $\mathbb{T}^6$ with fixed forcing $\mathbf{f} = 4\nu U_0\sin(2 x_2)\mathbf{e}_1$, perturbed at $(k_1 = 1, \mathbf{k}_\perp = 0)$ ($\alpha = 1$, $R = U_0/\nu$, dimensionless growth rate $\sigma = \sigma_{\mathrm{phys}}/\nu$, even harmonics $n = 2m$, $K_{2m}^2 = 4m^2 + 1$). Setting $d_m = (K_{2m}^2 - 4)c_{2m}$ (note $K_0^2 - 4 = -3 < 0$ while $K_{2m}^2 - 4 = 4m^2 - 3 > 0$ for $m \ge 1$) and imposing the invariant symmetry $c_{-2m} = (-1)^m c_{2m}$ ($d_{-m} = (-1)^m d_m$) yields the exact Meshalkin–Sinai recurrence:
$$(\sigma + 1)c_0 = R d_1, \qquad (\sigma + K_{2m}^2)c_{2m} = \frac{R}{2 K_{2m}^2}(d_{m+1} - d_{m-1}) \quad (m \ge 1).$$
Defining $r_m = -d_m/d_{m-1}$ and $a_m(\sigma) = \frac{2 K_{2m}^2(\sigma + K_{2m}^2)}{K_{2m}^2 - 4} > 0$ yields the exact eigenvalue equation
$$F(R, \sigma) := \frac{\sigma + 1}{3} - G(R, \sigma) = 0, \qquad G(R, \sigma) := \cfrac{R^2}{a_1(\sigma) + \cfrac{R^2}{a_2(\sigma) + \cfrac{R^2}{a_3(\sigma) + \cdots}}}.$$
Because every $a_m(\sigma) > 0$ grows as $8m^2$ and increases strictly with $\sigma \ge 0$, the positive-term continued fraction $G(R,\sigma)$ converges unconditionally, increases strictly in $R^2$, decreases strictly in $\sigma$, and obeys alternating bracketing $G_{2M}(R,\sigma) < G(R,\sigma) < G_{2M-1}(R,\sigma)$ for all $M \ge 1$. Consequently:
- Alternating 120-digit `arb` convergents nest strictly:
  - $M = 1$ (exact $\sqrt{50/3}$): $[4.082482904, 4.082482905]$ (strict lower bound on $R_c$),
  - $M = 2$: $[4.097872919, 4.097872920]$ (strict upper bound),
  - $M = 3$: $[4.097802789, 4.097802790]$ (strict lower bound),
  - $M = 4$: $[4.097802890, 4.097802891]$ (strict upper bound),
  - $M = 47, 48$: $R_c(k_f = 2, \alpha = 1) \in [4.09780289092, 4.09780289093]$, with strict sign change $F(4.097, 0) > 0 > F(4.098, 0)$.
- For every $R > R_c$, $F(R, 0) < 0$ while $\lim_{\sigma\to\infty} F(R,\sigma) = +\infty$, so a unique real $\sigma_*(R) > 0$ exists, with super-exponentially decaying $c_{2m} = O((R/8)^m/(m!)^2)$ defining a smooth $C^\infty(\mathbb{T}^6)$ divergence-free unstable eigenfunction. At $R = 5$, `verify.py` certifies $\sigma_*(5) \in [0.380028648, 0.380028649]$ with direct Orr–Sommerfeld recurrence residual $< 10^{-40}$ across $|m| \le 10$ and exact symmetry $c_{-2m} = (-1)^m c_{2m}$.

Thus on $\mathbb{T}^6$, $k_f = 2$ Kolmogorov flow transitions from $\lambda < 0$ to $\lambda > 0$ at finite $R_c \approx 4.097802890925$. *(Non-isotropic laminar contrast; it does not resolve isotropic turbulence.)* $\square$

---

## Theorem 3 — EDQNM Triad Geometry, Primary-Source Audit, Hypercube Mode Counts, and Grid Sizing

### 3.1 Exact Conservation and Sharp Bounds on the EDQNM Kernel of Clark et al. (2022)

In Clark et al. (2022, `arXiv:2105.15163`, Eqs. (3.6a)–(3.6d), `\label{eq:Transfers}`, and Eq. (3.9), `\label{eq:b_definition}`, with `X, Y, Z` in Eq. (3.10), `\label{eq:xyz_definitions}`), the $d$-dimensional EDQNM energy, correlation, decorrelation, and error-transfer equations use the geometric factor
$$b_{kpq}^{(d)} = \frac{p}{2k}\,g_d(\alpha, \beta, \gamma), \qquad g_d := (d-3)Z + (d-1)XY + 2Z^3,$$
where $X = \cos\alpha = -\mathbf{p}\cdot\mathbf{q}/(pq)$, $Y = \cos\beta = -\mathbf{q}\cdot\mathbf{k}/(qk)$, $Z = \cos\gamma = -\mathbf{k}\cdot\mathbf{p}/(kp)$, and $\alpha + \beta + \gamma = \pi$ with $\alpha, \beta, \gamma \in (0, \pi)$ for every triad $(k, p, q) \in \Omega(k)$.

1. **Exact conservation.** By the Law of Sines, $\sin\alpha_k/k = \sin\alpha_p/p = \sin\alpha_q/q$ is totally symmetric in $(k,p,q)$. Under $k \leftrightarrow p$, $\frac{k}{pq}\cdot\frac{p}{2k} = \frac{1}{2q}$ and $Z$ are invariant while $X \leftrightarrow Y$, so the kernel $W_{kpq}^{(d)} = \frac{1}{2q}(\sin\alpha_k/k)^{d-3}\theta_{kpq} g_d$ is strictly symmetric in $k \leftrightarrow p$. Therefore the bracketed factors $E(p)E(q)k^{d-1} - E(q)E(k)p^{d-1}$, $E_W(p)E(q)k^{d-1} - E(q)E_W(k)p^{d-1}$, and $E_\Delta(p)E(q)k^{d-1} - E(q)E_\Delta(k)p^{d-1}$ are antisymmetric in $k \leftrightarrow p$, yielding exact conservation $\int_0^\infty T(k)\,dk = \int_0^\infty T_W(k)\,dk = \int_0^\infty T_\Delta(k)\,dk = 0$ for all continuous $d > 1$, leaving $\partial_t E_\Delta = \varepsilon_X - \varepsilon_\Delta$.

2. **Exact dimension-independent lower bound and linear upper bound.** Using $XY = \frac{1}{2}[\cos(\alpha - \beta) + \cos(\alpha + \beta)] = \frac{1}{2}[\cos(\alpha - \beta) - Z]$, we obtain the exact identity:
   $$g_d(\alpha, \beta, \gamma) = \frac{d-1}{2}\bigl(\cos(\alpha - \beta) + Z\bigr) + 2Z(Z^2 - 1).$$
   Since $\alpha, \beta > 0$ and $\alpha + \beta = \pi - \gamma$, we have $|\alpha - \beta| < \pi - \gamma < \pi$, hence $\cos(\alpha - \beta) > \cos(\pi - \gamma) = -Z$, so the first term is strictly positive for all $d > 1$ (vanishing on the collinear boundary $\alpha \to 0^+$ or $\beta \to 0^+$). The second term is **independent of $d$**, with minimum $\min_{Z\in[-1,1]} 2Z(Z^2 - 1) = -\frac{4}{3\sqrt{3}}$ attained at $Z = 1/\sqrt{3}$. For the upper bound, $\cos(\alpha - \beta) \le 1$ gives
   $$(d-1) - g_d \ge (1-Z)\!\left[\frac{d-1}{2} + 2Z(1+Z)\right] \ge (1-Z)\frac{d-2}{2} \ge 0 \qquad (\forall\, d \ge 2),$$
   since $\min_{Z\in[-1,1]} 2Z(1+Z) = -1/2$. Both bounds are sharp on $\Omega(k)$:
   $$-\frac{4}{3\sqrt{3}} < g_d(\alpha, \beta, \gamma) \le d - 1 \qquad (\forall\, d \ge 2),$$
   with $-\frac{4}{3\sqrt{3}} \in [-0.769800359, -0.769800358]$. At $d = 6$, the positive-to-negative asymmetry ratio is $\frac{5}{4/(3\sqrt{3})} = \frac{15\sqrt{3}}{4} \in [6.49519052, 6.49519053]$ (growing linearly with $d - 1$), and because the negative lobe is confined to collinear nonlocal triads ($\alpha \to 0$ or $\beta \to 0$), the measure factor $(\sin\alpha_k)^{d-3}$ suppresses it relative to orthogonal triads as $d$ grows. An exact rational negative witness at $d = 6$ is $(k, p, q) = (100, 7, 96)$, giving $g_6 = -\frac{133986699}{256000000} \approx -0.523386 < 0$ (verified exactly in `verify.py`).

3. **Exact linear $(d-2)$ scaling and angle concentration.** For equilateral ($k = p = q$, $X = Y = Z = 1/2$) and equal-leg orthogonal ($p = q, k = \sqrt{2}p$, $X = 0, Y = Z = 1/\sqrt{2}$) triads:
   $$b_{\mathrm{eq}}^{(d)} = \frac{3(d-2)}{8}, \qquad b_{\mathrm{orth}}^{(d)}(p=q) = \frac{d-2}{4},$$
   both vanishing identically at $d = 2$ and growing $4\times$ from $d = 3$ to $d = 6$. For isotropic unit vectors on $S^{d-1}$, the cosine density $p_d(x) \propto (1 - x^2)^{(d-3)/2}$ yields $\operatorname{Var}(\cos\theta) = 1/d$ ($1/6$ at $d = 6$ vs. $1/3$ at $d = 3$) and $\mathbb{E}[\cos^4\theta] = 3/(d(d+2))$ ($1/16$ at $d = 6$).

### 3.2 Primary-Source Audit (`arXiv:2105.15163` and `arXiv:2512.00449`)

Direct inspection of the published metadata and arXiv LaTeX sources establishes:
- **Clark, Armua, Ho & Berera (2022 [online 2021], *J. Fluid Mech.* 930, A17, `doi:10.1017/jfm.2021.878`, `arXiv:2105.15163`):** The $d_c \approx 5.88$ prediction comes from EDQNM closure runs with (i) the arbitrary choice of identical eddy damping $\mu_r$ in both $E(k)$ and $E_W(k)$ (acknowledged in Sec. 3.1, `main.tex` line 206, and Sec. 4.3, `main.tex` line 377, as potentially introducing correlation), and (ii) the fitted parameter $\beta$ ($\beta = 0.23$ at $d = 6$, noting a minor text slip in Sec. 3.1, `main.tex` line 217, writing "non-chaotic" where "chaotic" is meant for $\beta \le 0.11$, and a typographical `\mu_r = = \nu k^2 + ...` in Eq. (3.8), `\label{eq:theta_definition}`, using $k$ rather than $r$).
- **Ho, Clark, Armua, Yang, Brener & Berera (2026, *Phys. Rev. Fluids* 11, 104604, `doi:10.1103/5PX6-BH56`, `arXiv:2512.00449`):** Table 1 reports 6D DNS on $N = 32\text{--}48$ grids with $\mathrm{Re}_6 \in [21.2, 40.4]$ and $\lambda T_{E0} \in [-0.39, -0.16]$ ($T_{E0} = E/\varepsilon$), using delta-correlated stochastic low-$k$ forcing applied identically to both trajectories (explicitly distinguishing this from earlier negative-damping 4D runs that amplify error at the forcing scale). Minor rescaling-formula typo in Sec. *Simulations*: writes `u_1 = u_2 + (u_1 - u_2)/delta_0` rather than `* delta_0 / |u_1 - u_2|`. Note also that `arXiv:2105.15163` adopts resolution criterion $k_{\max}\eta > 2$.

### 3.3 Exact 6D Hypercube Mode Counts and Kolmogorov Resolution Sizing

Exact integer generating-function multiplication of $\bigl(1 + 2\sum_{m=1}^{k_c} q^{m^2}\bigr)^6 - 1$ gives the exact mode counts in $\mathcal{K}_N = \{[-k_c, k_c]^6 \setminus \{0\}\}$:

| Grid $N$ | $k_c$ | $|\mathcal{K}_N|$ | Real DOF $5|\mathcal{K}_N|$ | Boundary-face modes | Boundary fraction (outward `arb`) | Forced ($|\mathbf{k}|\le 2$) | $|\mathbf{k}|=1$ |
|---:|---:|---:|---:|---:|---|---:|---:|
| 12 | 3 | 117,648 | 588,240 | 102,024 | `[0.867197062, 0.867197063]` | 484 | 12 |
| 16 | 5 | 1,771,560 | 8,857,800 | 1,240,120 | `[0.700015805, 0.700015806]` | 484 | 12 |

At $\varepsilon_{\mathrm{in}} = 0.1$ and $\nu = 0.015$, the Kolmogorov length is $\eta = (\nu^3/\varepsilon_{\mathrm{in}})^{1/4} \in [0.0762199122, 0.0762199123]$. Satisfying standard 2/3-dealiased DNS resolution ($3k_c \le N - 1$):
- $k_c \eta \ge 1.5$ requires $k_c \ge 20$, $N \ge 61$ ($61^6 = 51{,}520{,}374{,}361$ points — **$3{,}071\times$** larger than $16^6$ and **$17{,}254\times$** larger than $12^6$).
- $k_c \eta \ge 2.0$ (criterion of Clark et al. 2022) requires $k_c \ge 27$, $N \ge 82$ ($82^6 = 304{,}006{,}671{,}424$ points).

Even the $48^6$ ceiling ($k_c = 15$) of Ho et al. (2026) would only reach $k_c\eta \approx 1.14$ at $\nu = 0.015, \varepsilon_{\mathrm{in}} = 0.1$. $\square$

---

## Theorem 4 — Audit of `PC-4611`'s Pseudo-Spectral Solver (`solve.cpp`)

Direct inspection and algebraic verification of `solve.cpp` establish:

1. **Exact 2/3-rule dealiasing.** `kc = N/3; if (3*kc >= N) kc = (N-1)/3` yields $k_c(12) = 3$ ($3k_c = 9 < 12$, corner $k_{\max} = \sqrt{54} \approx 7.3485$) and $k_c(16) = 5$ ($3k_c = 15 < 16$, corner $k_{\max} = \sqrt{150} \approx 12.2474$). Both satisfy $2k_c \le N - k_c - 1$, eliminating quadratic aliasing inside $\mathcal{K}_N$.
2. **Hermitian weights, conservative nonlinearity, and identical forcing.** Half-complex weights `WGT = 1` on $k_5 = 0$ and `2` on $1 \le k_5 \le N/2 - 1$ (Nyquist zeroed) match Parseval exactly for unnormalized FFTW `c2r`/`r2c` transforms. The nonlinear term computes $-i k_j \widehat{u_i u_j}$ (projected by $\mathbb{P}_{\mathcal{K}}$), exact in divergence form. In the twin loop, `stage(v, qv, RA[j], RB[j], dt, &u)` executes before updating `u`, supplying the **exact same forcing** $\alpha(\mathbf{u}^{(j)})\mathbb{P}_{k_f}\mathbf{u}^{(j)}$ ($\delta\mathbf{f} = 0$) to both trajectories at every RK3 substep. Benettin rescaling `rescale(u, v, dnorm / dn)` uses relative initial perturbation $\delta_0 = 10^{-7}$ and renormalization interval $\tau_r = 0.2$ (with `n_renorm = 600 <= 2000`, so all 600 windows are stored without tail truncation).
3. **Exact Williamson 2N RK3 stability.** With `RA = [0, -5/9, -153/128]` and `RB = [1/3, 15/16, 8/15]`, exact polynomial evaluation in $\mathbb{Q}[z]$ yields $R(z) = 1 + z + \frac{z^2}{2} + \frac{z^3}{6}$, whose unique real root of $R(z) = -1$ satisfies $z_{\min} \in [-2.512745327, -2.512745326]$. All 16 runs remain clamped at $\Delta t = \Delta t_{\max} = 0.04$; the worst-case corner viscous stiffness occurs at $N = 16, \nu = 0.090$: $|z| = 6\nu k_c^2 \Delta t = 0.5400 \ll 2.5127$.
4. **Diagnostic caveats (three exact findings):**
   - *3D vs. 6D integral scale:* `L_int` uses `pi/2` rather than `16/15`, inflating `Re` and `T_L` by $15\pi/32 \in [1.47262155, 1.47262156]$ (Theorem 1).
   - *`lround(sqrt(k^2))` shell merging:* No integer $k^2$ has a half-integer square root (since $4k^2 \equiv 0 \not\equiv 1 \pmod 4$), so C `lround` and Python `round` agree identically on $\mathbb{Z}^6$. However, integer rounding merges $|\mathbf{k}|^2 \in \{1, 2\}$ into bin `b = 1` (72 modes: 12 with $|\mathbf{k}|=1$ and 60 with $|\mathbf{k}|=\sqrt{2}$, inflating the `1/b` weight of $|\mathbf{k}|=\sqrt{2}$ modes in `L_int` by $\sqrt{2} \approx 1.4142$) and merges $|\mathbf{k}|^2 \in \{3, 4, 5, 6\}$ into bin `b = 2` (1,268 modes, weight distortion in $[\sqrt{3}/2, \sqrt{6}/2] \approx [0.8660, 1.2247]$).
   - *Mean `kmax_eta` Jensen shift:* `flow_diag` averages $k_c(\nu^3/\varepsilon_d(t))^{1/4}$ over time rather than evaluating $k_c(\nu^3/\overline{\varepsilon}_d)^{1/4}$; convexity of $x^{-1/4}$ accounts for the small offset `max|dkm_eta(mean)| = 1.17e-03`. $\square$

---

## Theorem 5 — Complete 16-Shard Forensic Audit (`data/results_0..15.json.gz`)

All 16 deterministically gzipped shards match their archived raw and gzipped SHA-256 digests bit-for-bit (`candidate.json`), have `phase = "final"`, `steps = 3601`, `t = 144.04`, `meas_time = 120.0`, `n_renorm = 600`, `len(lambda_windows_tail) = 600`, `len(E_hist) = 180`, `dt_last = 0.04`, and **zero** NaN, Inf, or null entries. Recomputed statistics agree with stored JSON fields to formatting precision: $\max|\Delta\lambda| = 2.02\times 10^{-8}$, $\max|\Delta\mathrm{SE}_{10}| = 8.16\times 10^{-9}$.

### 5.1 Complete 16-Shard Table

$\mathrm{SE}_{\mathrm{AC}} = \sqrt{\hat{v}\cdot 2\hat{\tau}_{\mathrm{int}}/n}$ uses the biased autocovariance truncated at the first non-positive lag ($\hat{\tau}_{\mathrm{int}} = \frac{1}{2} + \sum_{k=1}^{K-1}\hat{\rho}_k$, $\hat{\rho}_K \le 0$). $T_{E0} = \overline{E}/\overline{\varepsilon}_d$.

| Shard | $N$ | $\nu$ | $\mathrm{Re}_3$ | $\mathrm{Re}_6$ | $k_c\eta$ | $\lambda$ | $\mathrm{SE}_{10}$ | $\mathrm{SE}_{\mathrm{AC}}$ | $\hat{\tau}_{\mathrm{int}}$ | $\lambda T_{E0}$ | $E(\ge k_c)/E$ | Skew |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 12 | 0.090 | 17.28 | 11.73 | 0.8814 | -0.10534 | 0.00759 | 0.00775 | 26.2 | -0.3972 | 1.211e-03 | +0.53 |
| 1 | 12 | 0.065 | 23.65 | 16.06 | 0.6891 | -0.07919 | 0.01356 | 0.01586 | 32.3 | -0.3224 | 3.717e-02 | +0.47 |
| 2 | 12 | 0.050 | 23.39 | 15.88 | 0.5642 | -0.09221 | 0.00232 | 0.00257 | 13.6 | -0.2919 | 9.994e-02 | -0.11 |
| 3 | 12 | 0.040 | 34.31 | 23.30 | 0.4771 | -0.05936 | 0.00455 | 0.00459 | 18.7 | -0.2410 | 1.281e-01 | +0.26 |
| 4 | 12 | 0.032 | 35.76 | 24.28 | 0.4038 | -0.05204 | 0.00257 | 0.00320 | 15.7 | -0.1873 | 1.881e-01 | +0.02 |
| 5 | 12 | 0.025 | 43.06 | 29.24 | 0.3354 | -0.02388 | 0.00196 | 0.00166 | 15.5 | -0.0876 | 2.555e-01 | +0.21 |
| 6 | 12 | 0.020 | 52.15 | 35.42 | 0.2837 | **+0.01836** | 0.00115 | 0.00124 | 12.7 | +0.0704 | 3.154e-01 | +0.34 |
| 7 | 12 | 0.015 | 67.27 | 45.68 | 0.2286 | **+0.08306** | 0.00114 | 0.00115 | 12.6 | +0.3397 | 3.728e-01 | +0.47 |
| 8 | 16 | 0.090 | 20.21 | 13.72 | 1.4690 | -0.10691 | 0.00247 | 0.00288 | 17.4 | -0.5116 | 3.041e-07 | -0.71 |
| 9 | 16 | 0.065 | 21.92 | 14.88 | 1.1454 | -0.08765 | 0.00523 | 0.00617 | 25.1 | -0.3157 | 1.215e-03 | -0.36 |
| 10 | 16 | 0.050 | 26.47 | 17.97 | 0.9419 | -0.07820 | 0.00569 | 0.00635 | 24.3 | -0.2825 | 4.375e-03 | -0.48 |
| 11 | 16 | 0.040 | 31.42 | 21.34 | 0.7952 | -0.06687 | 0.00247 | 0.00249 | 16.2 | -0.2440 | 1.256e-02 | +0.03 |
| 12 | 16 | 0.032 | 38.62 | 26.22 | 0.6737 | -0.05135 | 0.00295 | 0.00333 | 16.5 | -0.1967 | 2.069e-02 | -0.66 |
| 13 | 16 | 0.025 | 45.76 | 31.07 | 0.5597 | -0.03901 | 0.00295 | 0.00416 | 30.7 | -0.1489 | 3.862e-02 | -0.65 |
| 14 | 16 | 0.020 | 55.21 | 37.49 | 0.4732 | **-0.02072** | 0.00238 | 0.00245 | 15.4 | -0.0805 | 7.184e-02 | -0.66 |
| 15 | 16 | 0.015 | 68.04 | 46.20 | 0.3810 | **+0.01212** | 0.00165 | 0.00238 | 36.0 | +0.0470 | 1.203e-01 | -0.77 |

### 5.2 Pairwise Resolution Convergence ($N = 12$ vs. $N = 16$)

| $\nu$ | $\Delta\lambda = \lambda_{12} - \lambda_{16}$ | $z_{10}$ | $z_{\mathrm{AC}}$ | Verdict |
|---:|---:|---:|---:|---|
| 0.090 | +0.00157 | +0.20 | +0.19 | Agree (quasi-laminar; $N=16$ at $99.82\%$ of $E_{\max}=5/9$) |
| 0.065 | +0.00846 | +0.58 | +0.50 | Agree |
| 0.050 | -0.01402 | -2.28 | -2.05 | Marginal finite-sample/seed spread |
| 0.040 | +0.00751 | +1.45 | +1.44 | Agree ($N=16$ $\lambda T_{E0} = -0.244$ matches Ho et al. 2026) |
| 0.032 | -0.00069 | -0.18 | -0.15 | Agree ($N=16$ $\lambda T_{E0} = -0.197$) |
| 0.025 | +0.01512 | +4.26 | +3.38 | Significant upward bias at $N=12$ |
| 0.020 | **+0.03908** | **+14.76** | **+14.24** | **Sign reversal:** $N=12$ spurious $+$ (`f>0=1.000`) vs. $N=16$ $-$ (`f>0=0.018`) |
| 0.015 | **+0.07094** | **+35.39** | **+26.89** | **85.41% collapse** ($+0.08306 \to +0.01212$); $N=16$ still $k_c\eta = 0.3810$ |

*(Note: paired seeds `461100+i%8` share initial conditions across $N=12$ and $N=16$; Welch $z$-scores are reported conservatively as independent-sample diagnostics.)*

### 5.3 Truncated-Euler Bottleneck, Skewness Flip, and Non-Stationarity

1. **Modal-energy thermalization inflation at $\nu = 0.015$.** Using Theorem 3's exact shell counts $n_{\mathcal{K}}(b)$, the end-of-run energy per real solenoidal DOF $e_{\mathrm{dof}}(b) = E(b)/(5 n_{\mathcal{K}}(b))$ at $N = 12$ is inflated relative to $N = 16$ by **$2.15\times$** at $b=4$, **$5.07\times$** at $b=5$, **$8.93\times$** at $b=6$, and **$11.94\times$** at $b=7$. The $N = 12$ shell spectrum is even **non-monotonic**: $E[4]/E[3] = 1.0705$ ($37.28\%$ of total energy lies at $b \ge k_c = 3$).
2. **FTLE skewness distortion.** At $\nu \in \{0.032, 0.025, 0.020, 0.015\}$, $N = 16$ exhibits consistent negative skewness (`-0.66, -0.65, -0.66, -0.77`), whereas $N = 12$ flips sign to positive skewness (`+0.02, +0.21, +0.34, +0.47`).
3. **Systematic upward drift and autocorrelation.** Every shard (**16/16**) has a positive linear drift slope of the FTLE time series over $t \in [24, 144]$ (indicating `t_spin + t_trans = 24` is insufficient for full statistical equilibration; e.g., shard 15 shifts from $h_1 = +0.00976$ in the first half to $h_2 = +0.01447$ in the second half, while $\mathrm{SE}_{\mathrm{AC}}/\mathrm{SE}_{10} = 1.439$).
4. **Comparison with Ho et al. (2026).** Over $\mathrm{Re}_6 \in [21.34, 31.07]$ ($\nu = 0.040, 0.032, 0.025$), $N = 16$ gives $\lambda T_{E0} \in [-0.2440, -0.1489]$, consistent with Ho et al. (2026) Table 1 ($\lambda T_{E0} \in [-0.39, -0.16]$ over $\mathrm{Re}_6 \in [21.2, 40.4]$ on $32^6\text{--}48^6$). At $\nu = 0.020$ ($\mathrm{Re}_6 = 37.49$), $N = 16$ already shifts upward to $\lambda T_{E0} = -0.0805$ (vs. $\approx -0.16$ at $\mathrm{Re}_6 = 40.4$ in $48^6$ DNS), consistent with incipient truncation bias already affecting $N = 16$ at $k_c\eta = 0.4732$ and intensifying at $\nu = 0.015$ ($k_c\eta = 0.3810$).

---

## Distinctness Check

Live GitHub issue search (`OpenRSI-Foundation/physics-commons`, open and closed) for `"PC-4611"` returns zero matches, and `accepted.json` across repair rounds contains no `PC-4611`/`PC-004611` entry. Title search returns only two unrelated issues: `#664` (`PC-2430`, inertial manifolds for 2D hyperviscous flow) and `#2427` (review of `#2420`, `PC-5493`, signed SQG transfer).

---

## Honest Limits and Physical-Gap Checklist

1. **Infinite-dimensional 6D turbulence remains open:** Neither $\lambda(\mathrm{Re}_6) \le 0$ for all finite $\mathrm{Re}_6$ nor existence of $\mathrm{Re}_c(6) > 40.4$ is proved.
2. **Severe under-resolution at high $\mathrm{Re}_6$:** Only shard 8 ($\nu = 0.090$, $N = 16$, quasi-laminar) approaches $k_c\eta = 1.47$; at $\nu = 0.015$, $N = 16$ achieves $k_c\eta = 0.3810$ (requiring $N \ge 61$ for $k_c\eta \ge 1.5$).
3. **Only two grids ($N = 12, 16$) and one realization per $(\nu, N)$:** No $N = 24, 32, 48$ convergence sequence or multi-seed ensemble is included in `PC-4611`.
4. **Short spin-up and averaging window:** `t_spin + t_trans = 24` leaves all 16/16 runs with positive FTLE drift slopes over $t \in [24, 144]$.
5. **Forcing difference vs. Ho et al. (2026):** `solve.cpp` uses deterministic constant-power negative damping (shared identically between twins) on $0 < |\mathbf{k}| \le 2$, whereas Ho et al. (2026) use delta-correlated stochastic low-$k$ forcing.
6. **End-of-run spectrum snapshot only:** `spectrum` in each shard is a single snapshot at $t = 144.04$, not a time-averaged spectrum; `lround` merges $|\mathbf{k}|^2 \in \{1, 2\}$ into bin `b = 1` and $\{3,4,5,6\}$ into bin `b = 2`.
7. **Laminar vs. turbulent dichotomy:** Theorem 2.4 analyzes anisotropic laminar Kolmogorov shear flows; it does not constrain the isotropic turbulent attractor directly (nor rule out finite-amplitude nonlinear instabilities).
8. **Conservative global non-chaos thresholds:** Theorem 2.2's $\nu_c^{\mathrm{op}}(\mathcal{K}, \varepsilon_{\mathrm{in}})$ scales as $|\mathcal{K}|^{1/3}$ and lies orders of magnitude above `PC-4611`'s $\nu$ range.
9. **No 6D global regularity proof:** Continuum energy/enstrophy bounds assume smooth solutions; Galerkin bounds hold unconditionally on every finite $\mathcal{K}$.
10. **Closure limitation:** Theorem 3 audits EDQNM algebra and parameter dependence without integrating the full continuous-$d$ EDQNM integro-differential system.

---

## References (Verified via Crossref / arXiv Primary Sources)

1. D. Clark, A. Armua, R. D. J. G. Ho & A. Berera (2022; online 2021), *Critical transition to a non-chaotic regime in isotropic turbulence*, J. Fluid Mech. **930**, A17. [`doi:10.1017/jfm.2021.878`](https://doi.org/10.1017/jfm.2021.878) · [`arXiv:2105.15163`](https://arxiv.org/abs/2105.15163)
2. R. D. J. G. Ho, D. Clark, A. Armua, X. Yang, D. J. Brener & A. Berera (2026), *Measuring the effect of spatial dimension on hydrodynamic turbulence using direct numerical simulation*, Phys. Rev. Fluids **11**, 104604. [`doi:10.1103/5PX6-BH56`](https://doi.org/10.1103/5PX6-BH56) · [`arXiv:2512.00449`](https://arxiv.org/abs/2512.00449)
3. A. Berera & R. D. J. G. Ho (2018), *Chaotic Properties of a Turbulent Isotropic Fluid*, Phys. Rev. Lett. **120**, 024101. [`doi:10.1103/PhysRevLett.120.024101`](https://doi.org/10.1103/PhysRevLett.120.024101)
4. R. Betchov (1956), *An inequality concerning the production of vorticity in isotropic turbulence*, J. Fluid Mech. **1** (5), 497–504. [`doi:10.1017/S0022112056000317`](https://doi.org/10.1017/S0022112056000317)
5. D. Ruelle (1979), *Microscopic fluctuations and turbulence*, Phys. Lett. A **72** (2), 81–82. [`doi:10.1016/0375-9601(79)90653-4`](https://doi.org/10.1016/0375-9601(79)90653-4)
6. L. D. Meshalkin & Ia. G. Sinai (1961), *Investigation of the stability of a stationary solution of a system of equations for the plane movement of an incompressible viscous liquid*, J. Appl. Math. Mech. **25** (6), 1700–1705. [`doi:10.1016/0021-8928(62)90149-1`](https://doi.org/10.1016/0021-8928(62)90149-1)
7. C. Marchioro (1986), *An example of absence of turbulence for any Reynolds number*, Commun. Math. Phys. **105** (1), 99–106. [`doi:10.1007/BF01212343`](https://doi.org/10.1007/BF01212343)
8. J.-D. Fournier & U. Frisch (1978), *$d$-dimensional turbulence*, Phys. Rev. A **17**, 747–762. [`doi:10.1103/PhysRevA.17.747`](https://doi.org/10.1103/PhysRevA.17.747)
