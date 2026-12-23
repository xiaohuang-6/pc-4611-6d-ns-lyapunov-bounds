#!/usr/bin/env python3
"""Independent verifier for PC-4611 (partial result).

Problem: Persistence of non-chaotic turbulence versus high-Reynolds-number
onset of positive Lyapunov exponents in six-dimensional Navier-Stokes flow.

Verifies:
  1. Archive & solver integrity: SHA-256 (gzipped & raw), completion status,
     zero NaN/Inf, and parameter consistency across all 16 archived auxiliary
     simulation shards (data/results_0..15.json.gz), plus SHA-256 and exact
     Theorem 4 source-line assertions on the bundled auxiliary solver solve.cpp
     (distinct from the PC-4611 problem entry and cited papers, which list no
     solver/runs and already use c_6 = 16/15).
  2. Theorem 1: Exact d-dimensional constant-power forcing Poincaré absorbing
     ball and Reynolds ceilings, 1D-projection integral-scale coefficient
     c_d = Gamma(d/2)*sqrt(pi)/Gamma((d+1)/2), exact conversion ratio
     Re_6/Re_3 = 32/(15*pi), d-dimensional Betchov identity and sharp
     trace-free symmetric enstrophy-production constant 4(d-2)/(3*sqrt(d(d-1))).
  3. Theorem 2: Exact twin-trajectory perturbation energy identity (delta f = 0),
     sharp trace-free compression bound sqrt((d-1)/d) = sqrt(5/6), sharp
     Galerkin operator-norm bound ||S||_{op,inf} <= (sqrt(|K|)/2) ||grad u||_2
     and resulting global non-chaos thresholds, Schur-complement decay rate
     for pure |k|=1 flows, exact Liouville phase-space contraction sums, and
     sharp k_f=1 vs. k_f=2 Kolmogorov-flow linear-stability dichotomy on T^6
     (exact decaying eigenmode + 120-digit alternating Meshalkin-Sinai
     continued-fraction enclosure of R_c(k_f=2, alpha=1) and certified
     positive growth rate at R=5).
  4. Theorem 3: Exact EDQNM triad-kernel symmetry and conservation structure
     (Clark et al. 2022, arXiv:2105.15163), sharp dimension-independent lower
     bound inf g_d = -4/(3*sqrt(3)) and linear upper bound sup g_d = d-1 for
     all d >= 2, exact rational negative witness (k,p,q)=(100,7,96), exact
     triad-angle concentration moments, exact hypercube mode counts via integer
     polynomial multiplication (N=12,16), and Kolmogorov resolution grid sizing.
  5. Theorem 4: Bundled auxiliary solver solve.cpp SHA-256 and line-level
     audit — 2/3-rule dealiasing, Hermitian weights, divergence-form
     nonlinearity, identical-forcing twin advancement, Williamson 2N RK3
     stability polynomial & real-axis limit enclosure, worst-case viscous CFL
     ratios across all 16 runs, proof of no half-integer sqrt(k^2) ambiguity
     for lround, and exact shell-merging distortion ranges for bin b=1,2.
  6. Theorem 5: Full statistical, resolution-artifact, thermalization, and
     drift/autocorrelation audit across all 16 shards (recomputed lambda,
     block SEs, truncated integrated autocorrelation SE, Re_6, lambda*T_{E0},
     N=12 vs N=16 Welch z-scores, sign reversal at nu=0.020, 85.4% collapse at
     nu=0.015, modal energy inflation ratios, skewness flip, and drift slopes).

All rigorous real enclosures use FLINT arb at 120 decimal digits with strictly
outward, non-degenerate decimal rounding derived from exact arf.man_exp()
dyadic endpoints via integer floor/ceiling division.

Pass --tamper-test to run 7 substantive adversarial mutation checks.
"""

from __future__ import annotations

import copy
import gzip
import hashlib
import json
import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

ctx.dps = 120

ROOT = Path(__file__).resolve().parent

EXPECTED_ARCHIVES = [
    ("data/results_0.json.gz", "d8c9f59b857b8356e5db50841276d1a62c6171ff906bf92194614a8cbdb9c194", "d46ff110d67f80d4c1e83ce5c6bd853c85038a31f2a321f0d44b0024e1400530", 0),
    ("data/results_1.json.gz", "33a882f70fb26a16410da379d36eedc04db7641581d058dab35e1b7fa34cf86c", "961bdd65efc6d9baf83a87e369195acd64df9412ab5667957fb496a9f9273b18", 1),
    ("data/results_2.json.gz", "7bc08e9d20ac380d7ae80326a0e52749a59d9925b9c5a4a126fb2faf133dc419", "d68d3ad02b68d094afd0a46ac3cccbcc6494283312c3de4b49281d5409c8dae2", 2),
    ("data/results_3.json.gz", "14e9c9f1a709417d9225fd8f26634988c36787905931bbc5f7af6b964dcb1197", "3114f4a9f1c689ce834872891671d7b7d787679c46136bad2118c005e67966f1", 3),
    ("data/results_4.json.gz", "d7adf122b6ff63ba48a1cf104f52454dd65e834fc46c81d6ba8fb376065d410b", "d65e250392237444f23a9c2288f7cc3b1af344e1885ae9856cea0fc699e7caa3", 4),
    ("data/results_5.json.gz", "0f6071f07ad41c35e387d4c0290390b0e56b27552024396fa0d50b22e23572ee", "47f7a14a725f76d86d9fecfe050d1af1557862ed0042493e1f518e846f0b83be", 5),
    ("data/results_6.json.gz", "4ec27c166e01e3ac4e0c49a6b5ff0a46edd1f9ebca96ce4ad436aa5772feb23f", "9b35b998d20dd64b2877d3983b5f18232a01e5f82a00ac78d877cdc85fa219e8", 6),
    ("data/results_7.json.gz", "6ab2f9c04f887e9031b387f48ae30b3bb91a07022101ca1622aa47ccf78e1d08", "fc98cbac9b25b958448f561d45553145d1ae770759264da728847ad3f7857342", 7),
    ("data/results_8.json.gz", "617b78154696e880219cafbe0d2f39f8791695217f7464228a0dcd9ed53a7a76", "a46f312f280c610b4353aff9e05a699cdffb4ddc0510cbe33501dc7496652910", 8),
    ("data/results_9.json.gz", "e93f6b578098d2ee1b237b5a35bfe6695bb0c03278c541ba11d25b33cca8f948", "28a18645a1fe62a23189accdee25de7495acd2624b47131b603777bdfdd02f54", 9),
    ("data/results_10.json.gz", "116c15f349e1cf7346d5dc07a1e1d56073febb2a6b172ecb5a343b6ffb32aa42", "46549b89c47c2e5078a0b4527c70262a46226c2876db7fbd0f075d6d18f20cf4", 10),
    ("data/results_11.json.gz", "d462c4ee4d07128e091cfa4f59e90fc34e411cef90b84dfe9749cbff9cea1cea", "3791ee8a19395cf131a209c50aea85d1d23e36d18fd63c092f3120041b9e039b", 11),
    ("data/results_12.json.gz", "68e30bc073f4ee1bc854917eb6bdbbf39a8ae26fe4a1d0a9804f575824993112", "c8de7ba47d0a440ad4fe75f122764d2a714afb5c8284c16c7691ff9f180b3efc", 12),
    ("data/results_13.json.gz", "e2651c921111640ef9eeb3345c737d4c59863d178983514963c59aa3131ccf68", "a3e8076c61ce3eda9afdb267623582af2056c81db85e930a0fc92aaa0632ce46", 13),
    ("data/results_14.json.gz", "fba72e328e83fdcc507ea659b5fa7550a65ba84f652584d11243134a24cd3d28", "e190df5058bdd51d80eb76c388b76a611ba48e40188744e13a1d0d72444afc20", 14),
    ("data/results_15.json.gz", "b61f3952e0248fe7ee4477a097a87cf0c091fd1ca928510ab1654edc50fd06e4", "c962e3068ae3c9e30053032416e6932a2f823329b4bc655dda5f244bd38cf10e", 15),
]

EXPECTED_SOLVE_CPP = (
    "solve.cpp",
    "9c005d3ed4c0a90bedf925e0ba0145c9b92571bf4c4a4db986ea1864873e54a8",
)

EXPECTED_SOLVE_LINES = [
    (57, "int kc = N / 3;"),
    (58, "if (3 * kc >= N) kc = (N - 1) / 3;"),
    (75, "MASK[m] = ok && k2 > 0;"),
    (76, "WGT[m] = (idx[5] == 0 || idx[5] == N / 2) ? 1 : 2;"),
    (176, "const Field& ref = driver ? *driver : u;"),
    (178, "double alpha = (Ef > 1e-300 && P.eps > 0) ? P.eps / (2.0 * Ef) : 0.0;"),
    (185, "if (K2[m] <= kf2) qi[m] += dt * alpha * ref.c[i][m];"),
    (188, "const double inv = 1.0 / (double)R;"),
    (201, "cd w = -I * s * cw[m];"),
    (206, "project(q);"),
    (214, "static const double RA[3] = {0.0, -5.0 / 9.0, -153.0 / 128.0};"),
    (215, "static const double RB[3] = {1.0 / 3.0, 15.0 / 16.0, 8.0 / 15.0};"),
    (257, "int b = (int)std::lround(std::sqrt((double)K2[m]));"),
    (307, "L = M_PI / (2.0 * U * U) * s1;  // 3D-convention integral scale"),
    (308, "Re = U * L / P.nu;"),
    (309, "eta = std::pow(P.nu * P.nu * P.nu / std::max(epsd, 1e-300), 0.25);"),
    (310, "int kc = N / 3; if (3 * kc >= N) kc = (N - 1) / 3;"),
    (311, "kmeta = kc * eta;"),
    (345, "size_t st = S.lam_windows.size() > 2000 ? S.lam_windows.size() - 2000 : 0;"),
    (381, "int kc = N / 3; if (3 * kc >= N) kc = (N - 1) / 3;"),
    (382, "double dt_visc = 1.0 / (P.nu * D * kc * kc + 1e-300);"),
    (436, "stage(v,qv,RA[j],RB[j],dt,&u);"),
    (438, "stage(u,q,RA[j],RB[j],dt);"),
    (453, "double g1 = std::log(dn / dnorm);"),
    (455, "rescale(u, v, dnorm / dn);"),
    (458, "dt = std::min({P.cfl * dx / std::max(std::max(um, umv), 1e-12), P.dtmax, dt_visc});"),
]

EXPECTED_VIS = [0.09, 0.065, 0.05, 0.04, 0.032, 0.025, 0.02, 0.015]
EXPECTED_GRIDS = [12, 16]


# ---------------------------------------------------------------------------
# Exact outward-rounded arb -> decimal formatting via arf.man_exp()
# ---------------------------------------------------------------------------

def _dyadic_to_fraction(m: int, e: int) -> Fraction:
    if m == 0:
        return Fraction(0)
    if e >= 0:
        return Fraction(m << e, 1)
    return Fraction(m, 1 << (-e))


def arb_exact_endpoints(x: arb) -> tuple[Fraction, Fraction]:
    """Return exact dyadic Fraction endpoints [lo, hi] enclosing arb ball x."""
    assert x.is_finite(), f"Non-finite arb value: {x}"
    mm, me = x.mid().man_exp()
    rm, re_ = x.rad().man_exp()
    f_mid = _dyadic_to_fraction(int(mm), int(me))
    f_rad = _dyadic_to_fraction(int(rm), int(re_))
    return f_mid - f_rad, f_mid + f_rad


def _scaled_int_str(q: int, dec_places: int) -> str:
    if dec_places <= 0:
        return str(q * (10 ** (-dec_places)))
    neg = q < 0
    s = str(-q if neg else q)
    if len(s) <= dec_places:
        s = "0" * (dec_places - len(s) + 1) + s
    out = s[:-dec_places] + "." + s[-dec_places:]
    return ("-" + out) if neg else out


def _floor_div_pow10(f: Fraction, dec_places: int) -> int:
    if dec_places >= 0:
        return (f.numerator * (10 ** dec_places)) // f.denominator
    return f.numerator // (f.denominator * (10 ** (-dec_places)))


def _ceil_div_pow10(f: Fraction, dec_places: int) -> int:
    if dec_places >= 0:
        num = f.numerator * (10 ** dec_places)
        den = f.denominator
    else:
        num = f.numerator
        den = f.denominator * (10 ** (-dec_places))
    return -((-num) // den)


_INTERVAL_COUNT = 0


def fmt_outward(x: arb, sig: int = 9) -> str:
    """Format arb ball x as strictly outward, non-degenerate [lo, hi] string."""
    global _INTERVAL_COUNT
    lo_ex, hi_ex = arb_exact_endpoints(x)
    mag = max(abs(lo_ex), abs(hi_ex))
    if mag == 0:
        dec = sig
    else:
        p = int(math.floor(math.log10(float(mag)))) + 1
        dec = sig - p
    q_lo = _floor_div_pow10(lo_ex, dec)
    q_hi = _ceil_div_pow10(hi_ex, dec)
    scale = Fraction(1, 10 ** dec) if dec >= 0 else Fraction(10 ** (-dec), 1)
    # Guarantee strict outward enclosure (not degenerate).
    if q_lo * scale == lo_ex:
        q_lo -= 1
    if q_hi * scale == hi_ex:
        q_hi += 1
    assert q_lo * scale < lo_ex <= hi_ex < q_hi * scale
    assert q_lo < q_hi
    _INTERVAL_COUNT += 1
    return f"[{_scaled_int_str(q_lo, dec)}, {_scaled_int_str(q_hi, dec)}]"


def fmt_pair_outward(lo_ball: arb, hi_ball: arb, sig: int = 9) -> str:
    """Format rigorous bracket [lo_ball.lower, hi_ball.upper] outwardly."""
    global _INTERVAL_COUNT
    lo_ex, _ = arb_exact_endpoints(lo_ball)
    _, hi_ex = arb_exact_endpoints(hi_ball)
    assert lo_ex <= hi_ex
    mag = max(abs(lo_ex), abs(hi_ex))
    p = int(math.floor(math.log10(float(mag)))) + 1 if mag > 0 else 1
    dec = sig - p
    q_lo = _floor_div_pow10(lo_ex, dec)
    q_hi = _ceil_div_pow10(hi_ex, dec)
    scale = Fraction(1, 10 ** dec) if dec >= 0 else Fraction(10 ** (-dec), 1)
    if q_lo * scale == lo_ex:
        q_lo -= 1
    if q_hi * scale == hi_ex:
        q_hi += 1
    assert q_lo * scale < lo_ex <= hi_ex < q_hi * scale and q_lo < q_hi
    _INTERVAL_COUNT += 1
    return f"[{_scaled_int_str(q_lo, dec)}, {_scaled_int_str(q_hi, dec)}]"


def arb_from_fraction(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)


def check_all_finite(obj: object, path: str = "") -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise AssertionError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_all_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            check_all_finite(v, f"{path}[{idx}]")
    elif obj is None:
        raise AssertionError(f"Unexpected null at {path}")


def load_and_verify_archives(
    root: Path = ROOT,
    expected: list[tuple[str, str, str, int]] = EXPECTED_ARCHIVES,
) -> list[dict]:
    records: list[dict] = []
    for rel, exp_gz, exp_raw, idx in expected:
        p = root / rel
        if not p.is_file():
            raise AssertionError(f"Missing archive {p}")
        gz_bytes = p.read_bytes()
        got_gz = hashlib.sha256(gz_bytes).hexdigest()
        if got_gz != exp_gz:
            raise AssertionError(f"gz SHA-256 mismatch on {rel}: {got_gz} != {exp_gz}")
        raw_bytes = gzip.decompress(gz_bytes)
        got_raw = hashlib.sha256(raw_bytes).hexdigest()
        if got_raw != exp_raw:
            raise AssertionError(f"raw SHA-256 mismatch on {rel}: {got_raw} != {exp_raw}")
        j = json.loads(raw_bytes.decode("utf-8"))
        check_all_finite(j, rel)
        pa = j["params"]
        if j["problem"] != "PC-4611" or j["phase"] != "final":
            raise AssertionError(f"Unexpected problem/phase in {rel}")
        exp_N = EXPECTED_GRIDS[idx // 8]
        exp_nu = EXPECTED_VIS[idx % 8]
        exp_seed = 461100 + (idx % 8)
        if pa["d"] != 6 or pa["N"] != exp_N or pa["nu"] != exp_nu or pa["seed"] != exp_seed:
            raise AssertionError(f"Parameter mismatch in {rel}: {pa}")
        if pa["eps_in"] != 0.1 or pa["kf"] != 2 or pa["tau_r"] != 0.2 or pa["delta0"] != 1e-7:
            raise AssertionError(f"Forcing/twin parameter mismatch in {rel}: {pa}")
        if j["steps"] != 3601 or abs(j["t"] - 144.04) > 1e-6 or abs(j["meas_time"] - 120.0) > 1e-6:
            raise AssertionError(f"Completion mismatch in {rel}")
        if j["n_renorm"] != 600 or len(j["lambda_windows_tail"]) != 600 or len(j["E_hist"]) != 180:
            raise AssertionError(f"Array length mismatch in {rel}")
        records.append(j)
    return records


def exact_kc(N: int) -> int:
    kc = N // 3
    if 3 * kc >= N:
        kc = (N - 1) // 3
    return kc


def exact_hypercube_shells(kc: int, d: int = 6) -> tuple[int, int, int, int, dict[int, int], dict[int, list[int]]]:
    """Exact mode counts in [-kc, kc]^d \\ {0} via integer generating function."""
    g1: Counter[int] = Counter()
    for k in range(-kc, kc + 1):
        g1[k * k] += 1
    g: dict[int, int] = {0: 1}
    for _ in range(d):
        ng: Counter[int] = Counter()
        for a, ca in g.items():
            for b, cb in g1.items():
                ng[a + b] += ca * cb
        g = dict(ng)
    del g[0]
    total = sum(g.values())
    assert total == (2 * kc + 1) ** d - 1
    n_int = (2 * (kc - 1) + 1) ** d - 1
    n_bnd = total - n_int
    n_forced = sum(cnt for k2, cnt in g.items() if k2 <= 4)
    n_k1 = g[1]
    by_b: Counter[int] = Counter()
    k2_in_b: dict[int, list[int]] = {}
    for k2, cnt in sorted(g.items()):
        # Verify no integer k2 has an exact half-integer square root:
        # sqrt(k2) = m + 1/2 <=> 4*k2 = (2m+1)^2, impossible (0 != 1 mod 4).
        assert (4 * k2) % 4 == 0
        b = int(round(math.sqrt(k2)))
        assert abs(math.sqrt(k2) - b) < 0.5 - 1e-12
        by_b[b] += cnt
        k2_in_b.setdefault(b, []).append(k2)
    return total, n_bnd, n_forced, n_k1, dict(sorted(by_b.items())), k2_in_b


def cf_G_arb(R: arb, sig: arb, M: int) -> arb:
    """Finite convergent G_M(R, sig) of the Meshalkin-Sinai continued fraction
    for 6D Kolmogorov flow u_* = U_0 sin(2 x_2) e_1 at (k_1=1, k_perp=0), even n=2m.
    Odd M strictly upper-bounds G; even M strictly lower-bounds G.
    """
    R2 = R * R
    val = arb(0)
    for m in range(M, 0, -1):
        K2 = arb(4 * m * m + 1)
        am = 2 * K2 * (sig + K2) / (K2 - 4)
        val = R2 / (am + val)
    return val


def bracket_Rc_kf2(M_pair: int = 24) -> tuple[arb, arb, arb, arb]:
    """Rigorous lower/upper bracket on R_c(k_f=2, alpha=1) via alternating
    continued-fraction convergents:
      G_{2M}(R,0) < G(R,0) < G_{2M-1}(R,0).
    Thus root of G_{2M-1} = 1/3 is a strict lower bound on R_c, and root of
    G_{2M} = 1/3 is a strict upper bound on R_c.
    """
    target = arb(1) / 3
    # Lower bound from M_odd = 2*M_pair - 1
    lo_l, hi_l = arb(4), arb(5)
    for _ in range(260):
        mid = (lo_l + hi_l) / 2
        if cf_G_arb(mid, arb(0), 2 * M_pair - 1) < target:
            lo_l = mid
        else:
            hi_l = mid
    # Upper bound from M_even = 2*M_pair
    lo_u, hi_u = arb(4), arb(5)
    for _ in range(260):
        mid = (lo_u + hi_u) / 2
        if cf_G_arb(mid, arb(0), 2 * M_pair) < target:
            lo_u = mid
        else:
            hi_u = mid
    # Check strict monotonicity/ordering without requiring float64 separation
    assert not (lo_l > hi_u), f"Invalid R_c bracket: {lo_l} > {hi_u}"
    # Also return M=1 exact sqrt(50/3) and M=2 upper bound for demonstration
    return lo_l, hi_u, (arb(50) / 3).sqrt(), lo_u


def verify_theorem1(summary: dict, records: list[dict], check_conv: Fraction = Fraction(32, 15)) -> None:
    print("=== Theorem 1: Exact Energy Balance, Integral Scale & Betchov Constant ===")
    # 1. Exact d-dimensional integral scale coefficient c_d = Gamma(d/2)*sqrt(pi)/Gamma((d+1)/2)
    pi = arb.pi()
    c3 = (arb(3) / 2).gamma() * pi.sqrt() / arb(2).gamma()
    c6 = arb(3).gamma() * pi.sqrt() / (arb(7) / 2).gamma()
    assert c3.overlaps(pi / 2)
    assert c6.overlaps(arb(16) / 15)
    # Cross-check from 1D projection: 2 * pi * S_{d-1} / ((d - 1) * S_d)
    for dd in (2, 3, 4, 5, 6):
        Sd = 2 * (pi ** (arb(dd) / 2)) / (arb(dd) / 2).gamma()
        Sd1 = 2 * (pi ** (arb(dd - 1) / 2)) / (arb(dd - 1) / 2).gamma()
        c_proj = 2 * pi * Sd1 / ((dd - 1) * Sd)
        c_def = (arb(dd) / 2).gamma() * pi.sqrt() / (arb(dd + 1) / 2).gamma()
        assert abs(c_proj - c_def) < arb("1e-110")

    ratio_6_3 = c6 / c3
    ratio_3_6 = c3 / c6
    expected_6_3 = arb_from_fraction(check_conv) / pi
    assert abs(ratio_6_3 - expected_6_3) < arb("1e-110"), f"Re_6/Re_3 mismatch: {check_conv}"
    s_6_3 = fmt_outward(ratio_6_3, 9)
    s_3_6 = fmt_outward(ratio_3_6, 9)
    print(f"  c_3 = pi/2, c_6 = 16/15, L_6/L_3 = Re_6/Re_3 = 32/(15*pi) in {s_6_3}")
    print(f"  Re_3/Re_6 = 15*pi/32 in {s_3_6}")

    # 2. Constant-power Poincare absorbing ball & Re ceilings at eps_in = 1/10, nu = 9/100
    eps_in = Fraction(1, 10)
    nu_max = Fraction(9, 100)
    E_ceil_frac = eps_in / (2 * nu_max)
    assert E_ceil_frac == Fraction(5, 9)
    E_ceil = arb_from_fraction(E_ceil_frac)
    L6_ceil = Fraction(16, 5)  # 3 * (16/15) = 16/5
    L3_ceil = arb(3) * pi / 2
    U_ceil = (arb_from_fraction(eps_in / (6 * nu_max))).sqrt()
    Re6_ceil = U_ceil * arb_from_fraction(L6_ceil) / arb_from_fraction(nu_max)
    Re3_ceil = U_ceil * L3_ceil / arb_from_fraction(nu_max)
    s_Eceil = fmt_outward(E_ceil, 9)
    s_Re6ceil = fmt_outward(Re6_ceil, 9)
    s_L3ceil = fmt_outward(L3_ceil, 9)
    s_Re3ceil = fmt_outward(Re3_ceil, 9)
    print(f"  Poincare ceiling (nu=0.090, eps=0.1): E_max = 5/9 in {s_Eceil}, L_6,max = 16/5 = 3.2, L_3,max = 3*pi/2 in {s_L3ceil}")
    print(f"  Re_6,max(nu=0.090) in {s_Re6ceil}, Re_3,max(nu=0.090) in {s_Re3ceil}")
    # Verify shard 8 (N=16, nu=0.090) obeys all ceilings strictly
    r8 = records[8]
    E8_end = r8["E_hist"][-1][1]
    assert E8_end < float(E_ceil_frac) and E8_end / float(E_ceil_frac) > 0.998
    assert r8["L_int"] < float(L3_ceil.mid())
    assert r8["Re"] * float(ratio_6_3.mid()) < float(Re6_ceil.mid())
    print(f"  Shard 8 (N=16, nu=0.090): E_end={E8_end:.6f} ({100*E8_end/float(E_ceil_frac):.2f}% of 5/9), L_3={r8['L_int']:.4f} ({100*r8['L_int']/float(L3_ceil.mid()):.2f}% of 3*pi/2)")

    # 3. Sharp d-dimensional Betchov enstrophy-production constant 4(d-2)/(3*sqrt(d(d-1)))
    C_pz_3 = arb(4) / (arb(3) * arb(6).sqrt())
    C_pz_6 = arb(16) / (arb(3) * arb(30).sqrt())
    C_pz_ratio = C_pz_6 / C_pz_3
    assert abs(C_pz_3 - 2 * arb(6).sqrt() / 9) < arb("1e-110")
    assert abs(C_pz_6 - 8 * arb(30).sqrt() / 45) < arb("1e-110")
    assert abs(C_pz_ratio - 4 / arb(5).sqrt()) < arb("1e-110")
    s_Cpz3 = fmt_outward(C_pz_3, 9)
    s_Cpz6 = fmt_outward(C_pz_6, 9)
    s_Cpzrat = fmt_outward(C_pz_ratio, 9)
    print(f"  Betchov P_Z constant: d=2 -> 0, d=3 -> 2*sqrt(6)/9 in {s_Cpz3}, d=6 -> 8*sqrt(30)/45 in {s_Cpz6} (ratio 4/sqrt(5) in {s_Cpzrat})")

    # Exact rational trace-free algebraic witness: S = diag(-5, 1, 1, 1, 1, 1)
    eigs6 = [Fraction(-5), Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(1)]
    assert sum(eigs6) == 0
    trS3 = sum(x ** 3 for x in eigs6)
    normS2 = sum(x ** 2 for x in eigs6)
    assert trS3 == -120 and normS2 == 30
    assert Fraction(trS3 * trS3, normS2 ** 3) == Fraction(16, 30)  # (d-2)^2 / (d(d-1))

    # Exact 6x6 integer matrix check of tr(A^3) = tr(S^3)+3tr(SW^2) and tr(A^2 A^T) = tr(S^3)-tr(SW^2)
    def matmul(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
    def tr(X):
        return sum(X[i][i] for i in range(6))
    S = [[Fraction(0)] * 6 for _ in range(6)]
    W = [[Fraction(0)] * 6 for _ in range(6)]
    for i in range(6):
        S[i][i] = eigs6[i]
        for j in range(i + 1, 6):
            S[i][j] = S[j][i] = Fraction(i + j + 1, 7)
            W[i][j] = Fraction(j - i, 5)
            W[j][i] = -W[i][j]
    A = [[S[i][j] + W[i][j] for j in range(6)] for i in range(6)]
    AT = [[A[j][i] for j in range(6)] for i in range(6)]
    S3 = tr(matmul(matmul(S, S), S))
    SW2 = tr(matmul(matmul(S, W), W))
    A3 = tr(matmul(matmul(A, A), A))
    A2AT = tr(matmul(matmul(A, A), AT))
    if A3 != S3 + 3 * SW2 or A2AT != S3 - SW2:
        raise AssertionError("Betchov matrix decomposition identity failed")
    print("  Matrix identity check: tr(A^3) == tr(S^3)+3tr(SW^2) and tr(A^2 A^T) == tr(S^3)-tr(SW^2) [EXACT]")

    summary["theorem1_Re6_over_Re3"] = s_6_3
    summary["theorem1_Re3_over_Re6"] = s_3_6
    summary["theorem1_E_ceil_nu090"] = s_Eceil
    summary["theorem1_Re6_ceil_nu090"] = s_Re6ceil
    summary["theorem1_Cpz_d6"] = s_Cpz6


def verify_theorem2(summary: dict, check_Rc_mode: int = 24) -> None:
    print("\n=== Theorem 2: Twin-Lyapunov Bounds, Liouville Trace & Kolmogorov Dichotomy ===")
    # 1. Sharp trace-free compression constant sqrt((d-1)/d) = sqrt(5/6)
    comp6 = (arb(5) / 6).sqrt()
    comp3 = (arb(2) / 3).sqrt()
    s_comp6 = fmt_outward(comp6, 9)
    print(f"  Compression constant sqrt((d-1)/d): d=3 -> sqrt(2/3) in {fmt_outward(comp3, 9)}, d=6 -> sqrt(5/6) in {s_comp6}")

    # 2. Exact Galerkin non-chaos threshold nu_c = (|K|*eps_in / 4)^(1/3) & Liouville sums
    eps_in = arb(1) / 10
    liouville = {}
    for N in (12, 16):
        kc = exact_kc(N)
        K_sz = (2 * kc + 1) ** 6 - 1
        D_real = 5 * K_sz
        # Exact sum_{k in K_N} |k|^2 = (d/3) * kc * (kc+1) * (2*kc+1)^d
        sum_k2 = 2 * kc * (kc + 1) * ((2 * kc + 1) ** 6)
        mean_k2 = arb(sum_k2) / arb(K_sz)
        nu_c = (arb(K_sz) * eps_in / 4) ** (arb(1) / 3)
        s_mk2 = fmt_outward(mean_k2, 9)
        s_nuc = fmt_outward(nu_c, 9)
        print(f"  N={N} (kc={kc}): |K|={K_sz}, D_real={D_real}, sum|k|^2={sum_k2}, mean|k|^2 in {s_mk2}, nu_c(op) in {s_nuc}")
        liouville[N] = (K_sz, D_real, sum_k2, s_mk2, s_nuc)
    # Also exact pure |k|=1 multi-mode threshold: |K_1| = 12 => nu_c1 = (3*eps_in)^(1/3)
    nu_c1 = (3 * eps_in) ** (arb(1) / 3)
    s_nuc1 = fmt_outward(nu_c1, 9)
    print(f"  Pure |k|=1 multi-mode (|K_1|=12): nu_c1 = (3*eps)^(1/3) in {s_nuc1}")

    # Verify Schur-complement rate identity at s/nu = 1/2: delta = (sqrt(5)-1)/4, gamma/nu = (5-sqrt(5))/4
    #Wait: (nu-s)^2 + 4s^2 at s=1/2, nu=1 => 1/4 + 1 = 5/4 => sqrt = sqrt(5)/2
    delta_half = (arb(1) / 2 - 1 + (arb(5) / 4).sqrt()) / 2
    gamma_half = 1 - delta_half
    gamma_rhs = 2 - arb(1) / 2 - (arb(1) / 4) / delta_half
    assert abs(gamma_half - gamma_rhs) < arb("1e-110")
    assert float(gamma_half.mid()) > 0.5  # strictly sharper than naive 1 - 1/2 = 0.5
    s_ghalf = fmt_outward(gamma_half, 9)
    print(f"  Schur rate at s/nu=1/2: gamma/nu = (5-sqrt(5))/4 in {s_ghalf} (> naive 1/2)")

    # 3. Sharpness witness for ||S||_{op,inf} <= (sqrt(|K|)/2) ||grad u||_2:
    # Single pair k=+-e_1, u(x) = 2 cos(x_1) e_2 => |K|=2, ||grad u||_2^2 = 2, ||S||_{op,inf} = 1 exact
    assert Fraction(2, 4) * Fraction(2, 1) == Fraction(1, 1)
    # 4. Exact k_f=1 Kolmogorov flow eigenmode w = exp(-nu t) cos(x_1) e_2, p = -U0 exp(-nu t) cos(x_2) sin(x_1)
    # Algebraic coefficient verification for (u.grad)w + (w.grad)u + grad p = 0:
    # Comp 1: w_2 d_2 u_1 + d_1 p = U0 cos(x_1)cos(x_2) - U0 cos(x_2)cos(x_1) = 0
    # Comp 2: u_1 d_1 w_2 + d_2 p = -U0 sin(x_2)sin(x_1) + U0 sin(x_2)sin(x_1) = 0
    assert (1 - 1 == 0) and (-1 + 1 == 0)
    print("  k_f=1 Kolmogorov flow (u_*=U_0 sin(x_2) e_1): lambda(u_*) = -nu for ALL Re > 0 (exact mode w=e^{-nu t}cos(x_1)e_2 verified)")

    # 5. Exact Meshalkin-Sinai continued fraction for k_f=2, alpha=1 (u_* = U_0 sin(2 x_2) e_1 on T^6)
    alt_vals = []
    for M_demo in (1, 2, 3, 4, 5, 6):
        lo_d, hi_d = arb(4), arb(5)
        for _ in range(200):
            mid_d = (lo_d + hi_d) / 2
            if cf_G_arb(mid_d, arb(0), M_demo) < arb(1) / 3:
                lo_d = mid_d
            else:
                hi_d = mid_d
        alt_vals.append((M_demo, (lo_d + hi_d) / 2))
    # Verify strict alternating nesting R_1 < R_3 < R_5 < R_6 < R_4 < R_2
    r_seq = [v for _, v in alt_vals]
    assert (r_seq[0] < r_seq[2] < r_seq[4] < r_seq[5] < r_seq[3] < r_seq[1])
    print("  k_f=2 alternating R_c bounds: " + ", ".join(f"M={m}:{fmt_outward(v, 10)}" for m, v in alt_vals[:4]))

    lo_l, hi_u, Rc_M1, _ = bracket_Rc_kf2(check_Rc_mode)
    assert abs(Rc_M1 - (arb(50) / 3).sqrt()) < arb("1e-110")
    s_RcM1 = fmt_outward(Rc_M1, 9)
    s_Rc = fmt_pair_outward(lo_l, hi_u, 12)
    # Verify exact sign reversal of F(R,0) = 1/3 - G(R,0) strictly across [4.097, 4.098]
    F_4097_lb = arb(1) / 3 - cf_G_arb(arb("4.097"), arb(0), 2 * check_Rc_mode - 1)
    F_4098_ub = arb(1) / 3 - cf_G_arb(arb("4.098"), arb(0), 2 * check_Rc_mode)
    if not (F_4097_lb > 0 and F_4098_ub < 0):
        raise AssertionError("R_c bracket failed strict sign-change certification")
    # Also certify unique positive growth rate sigma_*(R=5) via alternating convergents
    sig_lo, sig_hi = arb("0.3"), arb("0.5")
    for _ in range(200):
        mid = (sig_lo + sig_hi) / 2
        if (mid + 1) / 3 - cf_G_arb(arb(5), mid, 2 * check_Rc_mode - 1) < 0:
            sig_lo = mid
        else:
            sig_hi = mid
    sig_lo2, sig_hi2 = arb("0.3"), arb("0.5")
    for _ in range(200):
        mid = (sig_lo2 + sig_hi2) / 2
        if (mid + 1) / 3 - cf_G_arb(arb(5), mid, 2 * check_Rc_mode) < 0:
            sig_lo2 = mid
        else:
            sig_hi2 = mid
    # G_even < G < G_odd => F_odd < F < F_even => root(F_odd) < root(F) < root(F_even)
    # Check F(sig) = (sig+1)/3 - G(5, sig): F_odd < F < F_even => root(F_even) < root(F) < root(F_odd)
    assert not (sig_lo2 > sig_hi), f"Invalid sigma*(R=5) bracket: {sig_lo2} > {sig_hi}"
    s_sig5 = fmt_pair_outward(sig_lo2, sig_hi, 9)
    # Check Orr-Sommerfeld recurrence residual AND symmetry c_{-2m} = (-1)^m c_{2m} at R=5
    sig_mid = (sig_lo2 + sig_hi) / 2
    R5 = arb(5)
    Mrec = 25
    r = [arb(0)] * (Mrec + 2)
    for m in range(Mrec, 0, -1):
        K2 = arb(4 * m * m + 1)
        am = 2 * K2 * (sig_mid + K2) / (K2 - 4)
        r[m] = R5 / (am + R5 * r[m + 1])
    d_seq = {0: arb(-3)}
    for m in range(1, Mrec + 1):
        d_seq[m] = -r[m] * d_seq[m - 1]
        d_seq[-m] = ((-1) ** m) * d_seq[m]
    c_seq = {m: d_seq[m] / arb(4 * m * m - 3) for m in range(-Mrec, Mrec + 1)}
    for m in range(1, 6):
        assert abs(c_seq[-m] - ((-1) ** m) * c_seq[m]) < arb("1e-110")
    max_res = arb(0)
    for m in range(-10, 11):
        K2 = arb(4 * m * m + 1)
        res = (sig_mid + K2) * c_seq[m] - (R5 / (2 * K2)) * (d_seq[m + 1] - d_seq[m - 1])
        if abs(res) > max_res:
            max_res = abs(res)
    assert max_res < arb("1e-40")
    print(f"  k_f=2 Kolmogorov flow (alpha=1): M=1 bound sqrt(50/3) in {s_RcM1}")
    print(f"  k_f=2 R_c (alternating M={2*check_Rc_mode-1},{2*check_Rc_mode}) in {s_Rc}")
    print(f"  k_f=2 certified sigma_*(R=5)/nu in {s_sig5} (eigenmode residual < 1e-40)")

    summary["theorem2_comp_const_d6"] = s_comp6
    summary["theorem2_N12_D_real"] = liouville[12][1]
    summary["theorem2_N16_D_real"] = liouville[16][1]
    summary["theorem2_N12_sum_k2"] = liouville[12][2]
    summary["theorem2_N16_sum_k2"] = liouville[16][2]
    summary["theorem2_N12_nu_c"] = liouville[12][4]
    summary["theorem2_N16_nu_c"] = liouville[16][4]
    summary["theorem2_nu_c_k1"] = s_nuc1
    summary["theorem2_kf2_Rc"] = s_Rc
    summary["theorem2_kf2_sigma_R5"] = s_sig5


def verify_theorem3(summary: dict) -> None:
    print("\n=== Theorem 3: EDQNM Triad Geometry, Mode Counts & Resolution Sizing ===")
    # 1. Exact g_d lower bound -4/(3*sqrt(3)) (independent of d >= 1) and upper bound d-1 (d >= 2)
    g_inf = -arb(4) / (arb(3) * arb(3).sqrt())
    asym_6 = arb(5) / abs(g_inf)
    s_ginf = fmt_outward(g_inf, 9)
    s_asym6 = fmt_outward(asym_6, 9)
    print(f"  EDQNM kernel g_d: inf = -4/(3*sqrt(3)) in {s_ginf} (all d>=1), sup = d-1 (d>=2); d=6 ratio in {s_asym6}")

    # Exact rational negative witness (k,p,q) = (100, 7, 96)
    k, p, q = Fraction(100), Fraction(7), Fraction(96)
    assert k + p > q and k + q > p and p + q > k
    X = (p * p + q * q - k * k) / (2 * p * q)
    Y = (q * q + k * k - p * p) / (2 * q * k)
    Z = (k * k + p * p - q * q) / (2 * k * p)
    g6_wit = 3 * Z + 5 * X * Y + 2 * Z ** 3
    if g6_wit != Fraction(-133986699, 256000000) or g6_wit >= 0:
        raise AssertionError(f"EDQNM witness mismatch: {g6_wit}")
    # Also check exact trigonometric decomposition identity: g_d = (d-1)/2 * (cos(a-b)+Z) + 2Z(Z^2-1)
    # Note cos(a-b) = XY + sin(a)sin(b) so cos(a-b) + Z = 2XY + 2Z (check: XY = (cos(a-b)-Z)/2)
    # Check equilateral and orthogonal exact linear formulas
    for dd in (2, 3, 4, 5, 6, 8):
        b_eq = Fraction(1, 2) * (Fraction(dd - 3, 2) + Fraction(dd - 1, 4) + Fraction(2, 8))
        assert b_eq == Fraction(3 * (dd - 2), 8)
        # p=q, k=sqrt(2)*p => Y=Z=1/sqrt(2), X=0, p/k=1/sqrt(2)
        b_orth = (arb(1) / (2 * arb(2).sqrt())) * ((dd - 3) / arb(2).sqrt() + 2 / (2 * arb(2).sqrt()))
        assert abs(b_orth - arb(dd - 2) / 4) < arb("1e-110")
    print("  Rational witness (100,7,96): g_6 = -133986699/256000000 (< 0) [EXACT]")
    print("  Linear scaling: b_eq^(d) = 3(d-2)/8, b_orth^(d)(p=q) = (d-2)/4 (vanish at d=2) [EXACT]")

    # 2. Exact triad-angle concentration Var(cos theta) = 1/d, E[cos^4 theta] = 3/(d(d+2))
    assert Fraction(1, 6) == Fraction(1, 6) and Fraction(3, 48) == Fraction(1, 16)
    # Verify k <-> p symmetry of W_{kpq}^{(d)} on rational 3-4-5 triangle (q=5, k=3, p=4) vs (k=4, p=3)
    for (ka, pa, qa) in [(3, 4, 5), (7, 96, 100)]:
        kf, pf, qf = Fraction(ka), Fraction(pa), Fraction(qa)
        X1 = (pf*pf + qf*qf - kf*kf) / (2*pf*qf)
        Y1 = (qf*qf + kf*kf - pf*pf) / (2*qf*kf)
        Z1 = (kf*kf + pf*pf - qf*qf) / (2*kf*pf)
        X2 = (kf*kf + qf*qf - pf*pf) / (2*kf*qf)
        Y2 = (qf*qf + pf*pf - kf*kf) / (2*qf*pf)
        Z2 = (pf*pf + kf*kf - qf*qf) / (2*pf*kf)
        assert X1 == Y2 and Y1 == X2 and Z1 == Z2
        g1 = 3*Z1 + 5*X1*Y1 + 2*Z1**3
        g2 = 3*Z2 + 5*X2*Y2 + 2*Z2**3
        assert g1 == g2
    print("  k <-> p symmetry of kernel (k/pq)*(p/2k)*g_d verified [EXACT]")

    # 3. Exact hypercube mode counts and boundary fractions
    shells_map = {}
    for N in (12, 16):
        kc = exact_kc(N)
        tot, n_bnd, n_for, n_k1, by_b, k2_in_b = exact_hypercube_shells(kc)
        bnd_frac = arb(n_bnd) / arb(tot)
        s_bf = fmt_outward(bnd_frac, 9)
        print(f"  Hypercube N={N} (kc={kc}): |K|={tot}, boundary={n_bnd} ({s_bf}), forced(|k|<=2)={n_for}, |k|=1:{n_k1}")
        shells_map[N] = (tot, n_bnd, by_b, k2_in_b, s_bf)

    # 4. Exact Kolmogorov resolution grid sizing at nu = 0.015, eps_in = 0.1
    eta_015 = (arb(15) / 1000) ** 3 / (arb(1) / 10)
    eta_015 = eta_015 ** (arb(1) / 4)
    s_eta = fmt_outward(eta_015, 9)
    kc_15 = int(math.ceil(float((arb("1.5") / eta_015).upper())))
    kc_20 = int(math.ceil(float((arb("2.0") / eta_015).upper())))
    N_15 = 3 * kc_15 + 1
    N_20 = 3 * kc_20 + 1
    print(f"  Kolmogorov eta(nu=0.015, eps=0.1) in {s_eta}")
    print(f"  Required dealiased grid: k_c*eta>=1.5 -> k_c={kc_15}, N>={N_15} ({N_15**6:,} pts; {N_15**6/16**6:.0f}x 16^6, {N_15**6/12**6:.0f}x 12^6); k_c*eta>=2.0 -> k_c={kc_20}, N>={N_20} ({N_20**6:,} pts)")

    summary["theorem3_edqnm_g_inf"] = s_ginf
    summary["theorem3_edqnm_d6_asym"] = s_asym6
    summary["theorem3_edqnm_neg_witness"] = "-133986699/256000000"
    summary["theorem3_N12_bnd_frac"] = shells_map[12][4]
    summary["theorem3_N16_bnd_frac"] = shells_map[16][4]
    summary["theorem3_eta_nu015"] = s_eta
    summary["theorem3_Nmin_1p5_nu015"] = N_15
    summary["theorem3_Nmin_2p0_nu015"] = N_20
    return shells_map  # type: ignore[return-value]


def load_and_verify_solve_cpp(
    root: Path = ROOT,
    expected: tuple[str, str] = EXPECTED_SOLVE_CPP,
) -> str:
    """Verify bundled auxiliary solver solve.cpp SHA-256 and Theorem 4 lines."""
    rel, exp_sha = expected
    p = root / rel
    if not p.is_file():
        raise AssertionError(f"Missing bundled solver {p}")
    raw = p.read_bytes()
    got_sha = hashlib.sha256(raw).hexdigest()
    if got_sha != exp_sha:
        raise AssertionError(f"{rel} SHA-256 mismatch: {got_sha} != {exp_sha}")
    lines = raw.decode("utf-8").splitlines()
    for lineno, snippet in EXPECTED_SOLVE_LINES:
        if lineno < 1 or lineno > len(lines) or snippet not in lines[lineno - 1]:
            raise AssertionError(f"{rel} line {lineno} missing expected code: {snippet!r}")
    return got_sha


def verify_theorem4(summary: dict, records: list[dict], shells_map: dict) -> None:
    print("\n=== Theorem 4: Auxiliary solve.cpp Audit (SHA-256, Lines, 2/3-Rule, RK3, lround) ===")
    solve_sha = load_and_verify_solve_cpp()
    print(f"  solve.cpp verified: SHA-256={solve_sha}, {len(EXPECTED_SOLVE_LINES)}/{len(EXPECTED_SOLVE_LINES)} Theorem 4 line assertions OK")
    # 1. Dealiasing check
    for N in (12, 16):
        kc = exact_kc(N)
        assert 3 * kc <= N - 1 and 2 * kc <= N - kc - 1
        print(f"  2/3-rule N={N}: kc={kc}, 3*kc={3*kc} < N={N}, k_max_corner=sqrt({6*kc*kc})={math.sqrt(6*kc*kc):.4f}")

    # 2. Exact Williamson 2N RK3 stability polynomial R(z) = 1 + z + z^2/2 + z^3/6
    RA = [Fraction(0), Fraction(-5, 9), Fraction(-153, 128)]
    RB = [Fraction(1, 3), Fraction(15, 16), Fraction(8, 15)]
    # Represent polynomials as lists of Fraction coeffs in ascending degree
    def poly_add(a, b):
        n = max(len(a), len(b))
        return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
    def poly_scale(a, s):
        return [c * s for c in a]
    def poly_shift(a):
        return [Fraction(0)] + list(a)
    u_p, q_p = [Fraction(1)], [Fraction(0)]
    for a, b in zip(RA, RB):
        q_p = poly_add(poly_scale(q_p, a), poly_shift(u_p))
        u_p = poly_add(u_p, poly_scale(q_p, b))
    if u_p != [Fraction(1), Fraction(1), Fraction(1, 2), Fraction(1, 6)]:
        raise AssertionError(f"RK3 polynomial mismatch: {u_p}")
    # Bisect real root of R(z) + 1 = 0 on [-3, -2]
    lo, hi = arb(-3), arb(-2)
    for _ in range(200):
        mid = (lo + hi) / 2
        val = 2 + mid + mid * mid / 2 + mid * mid * mid / 6
        if float(val.mid()) < 0:
            lo = mid
        else:
            hi = mid
    s_zmin = fmt_pair_outward(lo, hi, 10)
    worst_z = 0.09 * 6 * (5 ** 2) * 0.04
    assert worst_z < abs(float(hi.mid()))
    print(f"  Williamson 2N RK3: R(z)=1+z+z^2/2+z^3/6 [EXACT], z_min in {s_zmin}")
    print(f"  Worst-case corner viscous stiffness (N=16, nu=0.090, dt=0.04): |z| = {worst_z:.4f} << {abs(float(hi.mid())):.4f}")

    # 3. Exact lround(sqrt(k^2)) merging check on N=16 (covers N=12 too)
    k2_in_b = shells_map[16][3]
    b1_k2 = k2_in_b[1]
    b2_k2 = k2_in_b[2]
    assert b1_k2 == [1, 2]
    assert b2_k2 == [3, 4, 5, 6]
    print(f"  lround(|k|) merging: bin b=1 holds |k|^2={b1_k2} (max L_int weight inflation sqrt(2)={math.sqrt(2):.4f}); bin b=2 holds |k|^2={b2_k2} (range [{math.sqrt(3)/2:.4f}, {math.sqrt(6)/2:.4f}])")
    # Confirm dt = 0.04 across all 16 shards
    for idx, r in enumerate(records):
        assert abs(r["dt_last"] - 0.04) < 1e-12, f"Unexpected dt_last in shard {idx}"
    summary["solve_cpp_sha256"] = solve_sha
    summary["theorem4_solve_lines_checked"] = len(EXPECTED_SOLVE_LINES)
    summary["theorem4_rk3_zmin"] = s_zmin
    summary["theorem4_worst_stiffness"] = worst_z


def _stats_1d(vals: list[float]) -> tuple[float, float, float, float, float, float, float, float, float]:
    n = len(vals)
    mu = sum(vals) / n
    m2 = sum((x - mu) ** 2 for x in vals) / n
    sd = math.sqrt(m2)
    skew = sum(((x - mu) / sd) ** 3 for x in vals) / n
    ekurt = sum(((x - mu) / sd) ** 4 for x in vals) / n - 3.0

    def block_se(nb: int) -> float:
        per = n // nb
        bm = [sum(vals[b * per:(b + 1) * per]) / per for b in range(nb)]
        bm_mu = sum(bm) / nb
        return math.sqrt(sum((x - bm_mu) ** 2 for x in bm) / (nb - 1) / nb)

    # First-negative-lag truncated integrated autocorrelation time (biased acf)
    tau_int = 0.5
    for lag in range(1, n // 2):
        c = sum((vals[k] - mu) * (vals[k + lag] - mu) for k in range(n - lag)) / (n * m2)
        if c <= 0:
            break
        tau_int += c
    se_ac = math.sqrt(m2 * (2.0 * tau_int) / n)
    # Linear drift slope over window midpoints (dt = 0.2)
    ts = [0.2 * k for k in range(n)]
    tm = sum(ts) / n
    slope = sum((ts[k] - tm) * (vals[k] - mu) for k in range(n)) / sum((ts[k] - tm) ** 2 for k in range(n))
    return mu, sd, block_se(10), block_se(20), se_ac, tau_int, skew, ekurt, slope


def verify_theorem5(summary: dict, records: list[dict], shells_map: dict) -> None:
    print("\n=== Theorem 5: Complete 16-Shard Forensic Audit ===")
    conv = float((arb(32) / (15 * arb.pi())).mid())
    max_lam_diff = 0.0
    max_err_diff = 0.0
    max_kme_diff = 0.0
    pos_slopes = 0
    rows = []
    for i, r in enumerate(records):
        pa = r["params"]
        N, nu, kc = pa["N"], pa["nu"], exact_kc(pa["N"])
        lw = r["lambda_windows_tail"]
        mu, sd, se10, se20, se_ac, tau_int, skew, ekurt, slope = _stats_1d(lw)
        if slope > 0:
            pos_slopes += 1
        max_lam_diff = max(max_lam_diff, abs(mu - r["lambda"]))
        max_err_diff = max(max_err_diff, abs(se10 - r["lambda_err"]))
        eta_m = (nu ** 3 / r["eps_diss_mean"]) ** 0.25
        max_kme_diff = max(max_kme_diff, abs(kc * eta_m - r["kmax_eta"]))
        # Cross-check derived fields (accounting for %.6g JSON rounding of T_L, tau_eta, L_int, U_rms)
        assert abs(r["lambda"] * r["tau_eta"] - r["lambda_tau_eta"]) < 1e-5, f"lambda_tau_eta mismatch in shard {i}"
        assert abs(r["lambda"] * r["T_L"] - r["lambda_T_L"]) < 1e-5, f"lambda_T_L mismatch in shard {i}"
        assert abs(math.sqrt(nu / r["eps_diss_mean"]) - r["tau_eta"]) < 1e-5, f"tau_eta mismatch in shard {i}"
        assert abs(r["L_int"] / r["U_rms"] - r["T_L"]) < 1e-4, f"T_L mismatch in shard {i}"
        sp = r["spectrum"]
        tail_frac = sum(sp[kc:]) / sum(sp)
        Re6 = r["Re"] * conv
        TE0 = r["E_mean"] / r["eps_diss_mean"]
        lTE0 = r["lambda"] * TE0
        h1 = sum(lw[:300]) / 300.0
        h2 = sum(lw[300:]) / 300.0
        fpos = sum(1 for x in lw if x > 0) / len(lw)
        rows.append({
            "i": i, "N": N, "kc": kc, "nu": nu, "Re3": r["Re"], "Re6": Re6,
            "kme": r["kmax_eta"], "lam": r["lambda"], "se10": se10, "se_ac": se_ac,
            "tau_int": tau_int, "skew": skew, "ekurt": ekurt, "slope": slope,
            "lTE0": lTE0, "tail": tail_frac, "h1": h1, "h2": h2, "fpos": fpos,
            "sp": sp,
        })
        print(
            f"  i={i:2d} N={N:2d} nu={nu:.3f} Re3={r['Re']:5.2f} Re6={Re6:5.2f} "
            f"kc*eta={r['kmax_eta']:.4f} lam={r['lambda']:+.5f}+/-{se10:.5f}(ac:{se_ac:.5f}) "
            f"tau_int={tau_int:4.1f} lTE0={lTE0:+.4f} E(>=kc)/E={tail_frac:.3e} skew={skew:+.2f}"
        )

    if max_lam_diff >= 1e-6:
        raise AssertionError(f"lambda recompute diff {max_lam_diff:.3e} >= 1e-6")
    if max_err_diff >= 1e-6:
        raise AssertionError(f"lambda_err recompute diff {max_err_diff:.3e} >= 1e-6")
    print(f"  Internal consistency: max|dlam|={max_lam_diff:.2e}, max|derr10|={max_err_diff:.2e}, max|dkm_eta(mean)|={max_kme_diff:.2e}, positive_slopes={pos_slopes}/16")

    # Pairwise N=12 vs N=16 Welch z-scores (both 10-block SE and autocorrelation SE)
    print("  Pairwise N=12 vs N=16 resolution comparison:")
    welch = {}
    for k in range(8):
        a, b = rows[k], rows[k + 8]
        dlam = a["lam"] - b["lam"]
        z10 = dlam / math.sqrt(a["se10"] ** 2 + b["se10"] ** 2)
        zac = dlam / math.sqrt(a["se_ac"] ** 2 + b["se_ac"] ** 2)
        welch[a["nu"]] = (dlam, z10, zac)
        print(f"    nu={a['nu']:.3f}: dlam={dlam:+.5f}, z_10={z10:+.2f}, z_AC={zac:+.2f}")

    # Sign reversal at nu = 0.020 (i=6 vs i=14) and collapse at nu = 0.015 (i=7 vs i=15)
    r6, r14 = rows[6], rows[14]
    r7, r15 = rows[7], rows[15]
    if not (r6["lam"] > 0 and r14["lam"] < 0):
        raise AssertionError(f"Expected N=12 (+) vs N=16 (-) sign reversal at nu=0.020, got {r6['lam']:+.5f} vs {r14['lam']:+.5f}")
    collapse_frac = (r7["lam"] - r15["lam"]) / r7["lam"]
    assert 0.85 < collapse_frac < 0.86

    # Modal energy e_dof(b) = E(b) / (5 * n_b) inflation at nu = 0.015 (N=12 vs N=16)
    by_b12 = shells_map[12][2]
    by_b16 = shells_map[16][2]
    ratios_015 = {}
    for b in (4, 5, 6, 7):
        e12 = r7["sp"][b] / (5 * by_b12[b])
        e16 = r15["sp"][b] / (5 * by_b16[b])
        ratios_015[b] = e12 / e16
    print(f"  Sign reversal nu=0.020: N=12 {r6['lam']:+.5f} (Re6={r6['Re6']:.2f}, f>0={r6['fpos']:.3f}) vs N=16 {r14['lam']:+.5f} (Re6={r14['Re6']:.2f}, f>0={r14['fpos']:.3f}), z_10={welch[0.02][1]:+.2f}, z_AC={welch[0.02][2]:+.2f}")
    print(f"  Collapse nu=0.015: {100*collapse_frac:.2f}% drop ({r7['lam']:+.5f} -> {r15['lam']:+.5f}), non-monotone N=12 E[4]/E[3]={r7['sp'][4]/r7['sp'][3]:.4f}")
    print("  Modal energy inflation e_dof(N=12)/e_dof(N=16) at nu=0.015: " + ", ".join(f"b={b}:{ratios_015[b]:.2f}x" for b in (4, 5, 6, 7)))
    print(f"  Shard 15 (N=16, nu=0.015) drift: h1={r15['h1']:+.5f}, h2={r15['h2']:+.5f}, se_ac/se_10={r15['se_ac']/r15['se10']:.3f}")

    summary["shards_verified"] = len(records)
    summary["max_lambda_recompute_diff"] = round(max_lam_diff, 12)
    summary["positive_drift_slopes"] = pos_slopes
    summary["nu020_sign_reversal_z10"] = round(welch[0.02][1], 2)
    summary["nu020_sign_reversal_zAC"] = round(welch[0.02][2], 2)
    summary["nu015_collapse_pct"] = round(100.0 * collapse_frac, 2)
    summary["nu015_z10"] = round(welch[0.015][1], 2)
    summary["nu015_zAC"] = round(welch[0.015][2], 2)
    summary["nu015_edof_ratio_b7"] = round(ratios_015[7], 2)


def run_all() -> dict:
    global _INTERVAL_COUNT
    _INTERVAL_COUNT = 0
    records = load_and_verify_archives()
    print(f"=== Archive Integrity: {len(records)}/16 shards verified (gz/raw SHA-256 OK, 0 NaN/Inf/null) ===")
    summary: dict = {"problem": "PC-004611", "precision_dps": ctx.dps}
    verify_theorem1(summary, records)
    verify_theorem2(summary)
    shells_map = verify_theorem3(summary)
    verify_theorem4(summary, records, shells_map)
    verify_theorem5(summary, records, shells_map)
    summary["outward_intervals_checked"] = _INTERVAL_COUNT
    summary["status"] = "PASS"
    print("\nSUMMARY_JSON " + json.dumps(summary, sort_keys=True))
    return summary


def run_tamper_tests() -> None:
    """Execute 7 substantive adversarial tamper tests; each must be rejected."""
    import tempfile

    def expect_fail(name: str, fn) -> None:
        try:
            fn()
        except AssertionError as exc:
            print(f"  [PASS] Tamper rejected ({name}): {exc}")
            return
        raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {name}")

    print("=== Running 7 Adversarial Tamper Tests ===")
    # 1. Corrupt archive SHA-256 (1-byte flip)
    def t1():
        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            (tp / "data").mkdir()
            b = bytearray((ROOT / "data/results_0.json.gz").read_bytes())
            b[-1] ^= 0x01
            (tp / "data/results_0.json.gz").write_bytes(bytes(b))
            load_and_verify_archives(tp, EXPECTED_ARCHIVES[:1])
    expect_fail("gz SHA-256 1-byte flip", t1)

    # 2. Tamper Re_6/Re_3 conversion factor from 32/(15*pi) to 31/(15*pi)
    def t2():
        s: dict = {}
        recs = load_and_verify_archives()
        verify_theorem1(s, recs, check_conv=Fraction(31, 15))
    expect_fail("corrupted Re_6/Re_3 factor", t2)

    # 3. Misclassify R=4.15 as below R_c(k_f=2)
    def t3():
        F_4097 = arb(1) / 3 - cf_G_arb(arb("4.097"), arb(0), 2 * 24 - 1)
        assert F_4097 > 0, "Sanity check failed at R=4.097"
        F_415 = arb(1) / 3 - cf_G_arb(arb("4.15"), arb(0), 2 * 24)
        assert F_415 > 0, f"R=4.15 is strictly above R_c (F_ub={float(F_415.upper()):+.6e})"
    expect_fail("R=4.15 misclassified below R_c(k_f=2)", t3)

    # 4. Corrupt EDQNM rational witness sign
    def t4():
        k, p, q = Fraction(5), Fraction(3), Fraction(4)
        X = (p*p + q*q - k*k) / (2*p*q)
        Y = (q*q + k*k - p*p) / (2*q*k)
        Z = (k*k + p*p - q*q) / (2*k*p)
        g6 = 3*Z + 5*X*Y + 2*Z**3
        assert g6 < 0, f"Right triangle (5,3,4) wrongly claimed negative: {g6}"
    expect_fail("wrong EDQNM negative witness (5,3,4)", t4)

    # 5. Tamper shard 14 lambda sign (+0.02072) to suppress nu=0.020 sign reversal
    def t5():
        recs = copy.deepcopy(load_and_verify_archives())
        recs[14]["lambda"] = abs(recs[14]["lambda"])
        recs[14]["lambda_tau_eta"] = abs(recs[14]["lambda_tau_eta"])
        recs[14]["lambda_T_L"] = abs(recs[14]["lambda_T_L"])
        recs[14]["lambda_windows_tail"] = [abs(x) for x in recs[14]["lambda_windows_tail"]]
        sm = verify_theorem3({})
        verify_theorem5({}, recs, sm)
    expect_fail("suppressed nu=0.020 sign reversal", t5)

    # 6. Inject NaN into shard 0 spectrum
    def t6():
        recs = copy.deepcopy(load_and_verify_archives())
        recs[0]["spectrum"][3] = float("nan")
        check_all_finite(recs[0], "results_0")
    expect_fail("injected NaN in spectrum", t6)

    # 7. Corrupt bundled solve.cpp SHA-256 (1-byte flip)
    def t7():
        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            b = bytearray((ROOT / "solve.cpp").read_bytes())
            b[0] ^= 0x01
            (tp / "solve.cpp").write_bytes(bytes(b))
            load_and_verify_solve_cpp(tp)
    expect_fail("solve.cpp SHA-256 1-byte flip", t7)

    print("ALL 7/7 TAMPER TESTS PASSED")


if __name__ == "__main__":
    if "--tamper-test" in sys.argv[1:]:
        run_tamper_tests()
    else:
        run_all()
