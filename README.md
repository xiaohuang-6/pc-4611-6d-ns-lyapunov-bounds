# PC-004611 — Exact 6D Navier–Stokes Bounds, Kolmogorov-Flow Stability Dichotomy, EDQNM Triad Audit, and 16-Shard Verification (Partial Result)

This package presents a **partial result** for **PC-004611** (*Persistence of non-chaotic turbulence versus high-Reynolds-number onset of positive Lyapunov exponents in six-dimensional Navier-Stokes flow*). It combines five rigorous analytical, primary-source, and numerical-audit theorems with the bundled auxiliary solver (`solve.cpp`) and complete SHA-256 and statistical verification of all 16 archived auxiliary simulation shards (`N = 12, 16`, eight viscosities `nu in [0.015, 0.090]`).

> **Provenance clarification (auxiliary simulation dataset):** `solve.cpp`, the 16 archived shards `data/results_0..15.json.gz`, and the 3D-convention integral-scale prefactor `pi/2` (giving the inflated `Re` field in those JSON files) belong strictly to an **auxiliary exploratory simulation dataset** generated for this partial result—**not** to the `PC-4611` problem entry (which lists no solver, run archive, or integral-scale prefactor) and **not** to the cited papers (both Clark et al. 2022, Eq. (4.1b), and Ho et al. 2026, Sec. *Simulations*, already use $c_6 = 16/15$).

## Key Results

1. **Theorem 1 (Energy balance, integral-scale mismatch & Betchov constant):** Proves the exact constant-power Poincaré absorbing ball ($\limsup E \le \varepsilon_{\mathrm{in}}/(2\nu) = 5/9$ at $\nu = 0.090, \varepsilon_{\mathrm{in}} = 0.1$; shard 8 ends at $99.82\%$ of $5/9$), the exact 1D-projection integral-scale coefficient $c_d = \Gamma(d/2)\sqrt{\pi}/\Gamma((d+1)/2)$ revealing a **$15\pi/32 \in [1.47262155, 1.47262156]$ ($47.26\%$)** Reynolds-number inflation in the **auxiliary dataset**'s 3D-convention `Re` (`solve.cpp` line 307, $c_3 = \pi/2$) relative to $\mathrm{Re}_6$ ($c_6 = 16/15$, already used in Clark et al. 2022 and Ho et al. 2026), and the exact $d$-dimensional Betchov identity with sharp enstrophy-production constant $8\sqrt{30}/45 \in [0.973728991, 0.973728992]$ at $d = 6$.
2. **Theorem 2 (Twin-Lyapunov bounds, Liouville trace & Kolmogorov dichotomy):** Establishes the exact identical-forcing perturbation energy identity ($\delta\mathbf{f} = 0$), sharp trace-free compression factor $\sqrt{5/6} \in [0.912870929, 0.912870930]$, sharp Galerkin operator-norm non-chaos thresholds ($\nu_c^{\mathrm{op}} \in [14.3276463, 14.3276464]$ at $N=12$; $[35.3806079, 35.3806080]$ at $N=16$; $[0.669432950, 0.669432951]$ for pure $|\mathbf{k}|=1$), Schur-complement decay rate for $|\mathbf{k}|=1$ flows, exact Liouville phase-space contraction sums ($D_{12}=588{,}240$, $D_{16}=8{,}857{,}800$), and a sharp laminar **Kolmogorov-flow linear-stability dichotomy** on $\mathbb{T}^6$: $k_f = 1$ satisfies $\lambda = -\nu < 0$ for all $\mathrm{Re} > 0$, whereas $k_f = 2$ destabilizes at $R_c \in [4.09780289092, 4.09780289093]$ (certified via alternating Meshalkin–Sinai continued fractions; $\sigma_*(5)/\nu \in [0.380028648, 0.380028649]$).
3. **Theorem 3 (EDQNM triad kernel, primary-source audit & grid sizing):** Proves exact $k \leftrightarrow p$ conservation and the sharp bounds $-\frac{4}{3\sqrt{3}} < g_d(\alpha,\beta,\gamma) \le d - 1$ ($d \ge 2$) for the EDQNM kernel of Clark et al. (2022, `arXiv:2105.15163`), with rational negative witness $g_6(100,7,96) = -133986699/256000000$, linear $(d-2)$ scaling of equilateral/orthogonal triads, and exact hypercube boundary fractions ($86.72\%$ at $N=12$, $70.00\%$ at $N=16$). At $\nu=0.015, \varepsilon_{\mathrm{in}}=0.1$, $\eta \in [0.0762199122, 0.0762199123]$, requiring $N \ge 61$ ($3{,}071\times$ larger than $16^6$) for $k_c\eta \ge 1.5$ and $N \ge 82$ for $k_c\eta \ge 2.0$.
4. **Theorem 4 (Auxiliary `solve.cpp` numerical audit & provenance):** Audits the bundled `solve.cpp` (467 lines, 19,420 bytes, SHA-256 `9c005d3ed4c0a90bedf925e0ba0145c9b92571bf4c4a4db986ea1864873e54a8`, byte-identical to the run source with zero tokens scrubbed; 26 source-line assertions checked by `verify.py`): exact 2/3-rule dealiasing ($k_c(12)=3$, $k_c(16)=5$), Hermitian weights, identical-forcing twin advancement, exact Williamson 2N RK3 stability limit $z_{\min} \in [-2.512745327, -2.512745326]$ (worst-case stiffness $0.5400$), unambiguous `lround`, and shell-merging distortion in bins `b = 1, 2`.
5. **Theorem 5 (16-shard forensic audit of auxiliary dataset):** All 16 archived shards pass SHA-256, completion, zero-NaN/Inf/null, and internal-consistency checks ($\max|\Delta\lambda| = 2.02\times 10^{-8}$). At $\nu = 0.020$ ($\mathrm{Re}_6 = 35.42\text{--}37.49$, below Ho et al. 2026's $\mathrm{Re}_6 = 40.4$), refining $N: 12 \to 16$ **reverses the sign of $\lambda$** from $+0.01836$ (`f>0 = 1.000`) to $-0.02072$ (`f>0 = 0.018`, $z_{10} = +14.76$, $z_{\mathrm{AC}} = +14.24$). At $\nu = 0.015$ ($\mathrm{Re}_6 = 45.68\text{--}46.20$), $\lambda$ **collapses by $85.41\%$** ($+0.08306 \to +0.01212$, $z_{10} = +35.39$, $z_{\mathrm{AC}} = +26.89$), while $N=12$ exhibits non-monotonic pile-up ($E[4]/E[3] = 1.0705$, $11.94\times$ modal-energy inflation at $b=7$) and $N=16$ remains severely under-resolved ($k_c\eta = 0.3810$, $12.03\%$ energy at $b \ge k_c$, upward drift $+0.00976 \to +0.01447$).

## Verification

Requires Python 3 and `python-flint` (`flint.arb`). No C++ compiler or extra numerical stack is needed to run the verifier.

```sh
sh verify.sh
```

`sh verify.sh` runs in **~0.32 seconds**, checks `solve.cpp` SHA-256 + 26 Theorem 4 source-line assertions, all 16 compressed shards, and all five theorems (30 strictly non-degenerate outward-rounded `arb` intervals at 120 digits), and outputs `SUMMARY_JSON` with `"status": "PASS"`, matching `check_output.txt` byte-for-byte. Run `sh verify.sh --tamper-test` to verify all 7 adversarial tamper checks are rejected.

## Reproducing the Auxiliary Simulation Shards

To compile and run `solve.cpp` (requires a C++17 compiler with OpenMP and FFTW3 double-precision + OpenMP libraries; add `-I"$FFTW_INC" -L"$FFTW_DIR"` if FFTW3 is in a non-standard prefix):

```sh
g++ -std=gnu++17 -O3 -fopenmp solve.cpp -lfftw3_omp -lfftw3 -lm -o solve
OMP_NUM_THREADS=4 ./solve mode=test N=12 nu=0.05   # self-test
```

```bash
export OMP_NUM_THREADS=128 OMP_PLACES=cores OMP_PROC_BIND=spread
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
vis=(0.09 0.065 0.05 0.04 0.032 0.025 0.02 0.015)
grids=(12 16)
for i in $(seq 0 15); do
  ./solve N=${grids[i/8]} nu=${vis[i%8]} seed=$((461100+i%8)) \
    t_spin=18 t_trans=6 t_meas=120 dtmax=0.04 tau_r=0.2 wall_hours=17.5 \
    out="results_${i}.json"
done
```

Defaults not overridden on the command line: `eps=0.1`, `kf=2.0`, `E0=0.5`, `cfl=0.3`, `delta0=1e-7`, `ckpt_min=15.0`, `tag=""`, `mode=run`. Archived `.json.gz` files are compressed deterministically with Python `gzip.GzipFile(filename="", mode="wb", fileobj=buf, compresslevel=9, mtime=0)` (matches 16/16 archived shards bit-for-bit). Recorded shard wall times on 128 CPU threads: `2,797–4,226 s` (`N=12`) and `17,874–23,182 s` (`N=16`). Because of multi-threaded FFTW/OpenMP floating-point reduction order and recorded `wall_s`, reruns produce statistically equivalent trajectories rather than byte-identical JSON files.

## Files

- `README.md` — overview, build/run commands, and verification instructions
- `proof.md` — full proofs, provenance note, literature/typo audit, distinctness note, 16-shard table, honest limits, and verified references
- `solve.cpp` — auxiliary 6D pseudo-spectral DNS + twin-Benettin solver (467 lines, 19,420 bytes, SHA-256 `9c005d3ed4c0a90bedf925e0ba0145c9b92571bf4c4a4db986ea1864873e54a8`; raw == bundled, zero tokens scrubbed)
- `verify.py` — standalone pure-Python + 120-digit FLINT `arb` verifier (`solve.cpp` SHA-256/lines, 16-shard audit, `--tamper-test` 7/7 included; never touches `.git/` or `trace/`)
- `verify.sh` — single-command verifier wrapper
- `check_output.txt` — exact stdout of `sh verify.sh`
- `log.md` — concise chronological research, revision, and verification log
- `candidate.json` — machine-readable summary, `solve.cpp` digest, build/run commands, and 16-shard SHA-256 manifest
- `data/results_0.json.gz` .. `data/results_15.json.gz` — deterministically gzipped auxiliary simulation archive (64,131 bytes total gzipped / 165,857 bytes raw)

## Honest Limits

**PC-004611 remains OPEN.** This partial result does not determine the asymptotic sign of $\lambda(\mathrm{Re}_6)$ as $\mathrm{Re}_6 \to \infty$ for isotropic 6D Navier–Stokes turbulence, does not perform $N \ge 32$ convergence runs, and does not prove 6D global regularity. All apparent positive $\lambda$ values in the $N = 12, 16$ dataset are confounded by severe under-resolution, high-$k$ spectral pile-up, and positive FTLE drift across all 16/16 shards.

## License

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
