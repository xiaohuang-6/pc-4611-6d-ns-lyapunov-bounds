// PC-4611: maximal Lyapunov exponent of forced, homogeneous isotropic
// incompressible Navier-Stokes turbulence on the 6-torus T^6=[0,2pi]^6.
// Pseudo-spectral Galerkin DNS (2/3-rule dealiasing), low-storage RK3
// (Williamson 2N), constant-power negative-damping large-scale forcing,
// twin-trajectory (Benettin) renormalisation for lambda.
//
// Usage: ./solve key=value ...   (see parse() for keys)
#include <fftw3.h>
#include <omp.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <random>
#include <chrono>
#include <map>
#include <complex>
#include <algorithm>

typedef std::complex<double> cd;
static const int D = 6;

struct Params {
  int N = 16;
  double nu = 0.02;      // kinematic viscosity
  double eps = 0.1;      // injected power (energy per unit time)
  double kf = 2.0;       // forcing acts on 0<|k|<=kf
  double E0 = 0.5;       // initial energy
  double cfl = 0.3;
  double dtmax = 0.02;
  double t_spin = 30.0;  // spin-up time (reference only)
  double t_trans = 10.0; // twin transient discarded
  double t_meas = 1e9;   // measurement time (or until walltime)
  double tau_r = 0.2;    // renormalisation interval (time units)
  double delta0 = 1e-7;  // perturbation amplitude (relative to sqrt(2E))
  double wall_hours = 1e9;
  double ckpt_min = 15.0;
  int seed = 1;
  std::string out = "results.json";
  std::string tag = "";
} P;

static int N, NH;            // NH = N/2+1
static size_t R, M;          // real and complex sizes
static std::vector<signed char> KV;   // 6*M wavevector components
static std::vector<float> K2;         // |k|^2
static std::vector<unsigned char> MASK, WGT;
static fftw_plan pr2c, pc2r;

static double* ralloc() { double* p = fftw_alloc_real(R); return p; }
static cd* calloc_c() { return reinterpret_cast<cd*>(fftw_alloc_complex(M)); }

static void setup_k() {
  KV.resize((size_t)D * M); K2.resize(M); MASK.resize(M); WGT.resize(M);
  int kc = N / 3;  // keep |k_d| <= kc  (2/3 rule: |k_d| < N/3 for N%3==0 too)
  if (3 * kc >= N) kc = (N - 1) / 3;
#pragma omp parallel for schedule(static)
  for (size_t m = 0; m < M; m++) {
    size_t r = m;
    int idx[D];
    idx[5] = r % NH; r /= NH;
    for (int d = 4; d >= 0; d--) { idx[d] = r % N; r /= N; }
    int k2 = 0; bool ok = true;
    for (int d = 0; d < D; d++) {
      int k = (d == 5) ? idx[d] : (idx[d] <= N / 2 ? idx[d] : idx[d] - N);
      if (d < 5 && idx[d] == N / 2) ok = false;
      if (d == 5 && idx[d] == N / 2) ok = false;
      if (std::abs(k) > kc) ok = false;
      KV[(size_t)D * m + d] = (signed char)k;
      k2 += k * k;
    }
    K2[m] = (float)k2;
    MASK[m] = ok && k2 > 0;
    WGT[m] = (idx[5] == 0 || idx[5] == N / 2) ? 1 : 2;
  }
}

struct Field { cd* c[D]; void alloc() { for (int i = 0; i < D; i++) c[i] = calloc_c(); } };

// shared work
static double* ur[D];
static double* rw;
static cd* cw;

static double energy(const Field& u) {
  double s = 0;
  for (int i = 0; i < D; i++) {
    const cd* a = u.c[i];
#pragma omp parallel for reduction(+:s)
    for (size_t m = 0; m < M; m++) s += WGT[m] * std::norm(a[m]);
  }
  return 0.5 * s;
}
static double enstrophy_k2(const Field& u) {  // sum k^2 |u|^2 (full)
  double s = 0;
  for (int i = 0; i < D; i++) {
    const cd* a = u.c[i];
#pragma omp parallel for reduction(+:s)
    for (size_t m = 0; m < M; m++) s += WGT[m] * K2[m] * std::norm(a[m]);
  }
  return s;
}
static double forced_energy(const Field& u) {
  double s = 0, kf2 = P.kf * P.kf + 1e-9;
  for (int i = 0; i < D; i++) {
    const cd* a = u.c[i];
#pragma omp parallel for reduction(+:s)
    for (size_t m = 0; m < M; m++) if (MASK[m] && K2[m] <= kf2) s += WGT[m] * std::norm(a[m]);
  }
  return 0.5 * s;
}
static double max_div(const Field& u) {
  double mx = 0;
#pragma omp parallel for reduction(max:mx)
  for (size_t m = 0; m < M; m++) {
    cd s = 0;
    for (int i = 0; i < D; i++) s += (double)KV[D * m + i] * u.c[i][m];
    double a = std::abs(s);
    if (a > mx) mx = a;
  }
  return mx;
}
static void project(Field& q) {
#pragma omp parallel for schedule(static)
  for (size_t m = 0; m < M; m++) {
    if (!MASK[m]) { for (int i = 0; i < D; i++) q.c[i][m] = 0; continue; }
    cd s = 0;
    for (int i = 0; i < D; i++) s += (double)KV[D * m + i] * q.c[i][m];
    s /= (double)K2[m];
    for (int i = 0; i < D; i++) q.c[i][m] -= (double)KV[D * m + i] * s;
  }
}

static void random_field(Field& u, std::mt19937_64& g, double kmin, double kmax, double target_E, bool spec) {
  std::normal_distribution<double> nd(0, 1);
  for (int i = 0; i < D; i++) {
    for (size_t r = 0; r < R; r++) rw[r] = nd(g);
    fftw_execute_dft_r2c(pr2c, rw, reinterpret_cast<fftw_complex*>(u.c[i]));
  }
  for (int i = 0; i < D; i++) {
    cd* a = u.c[i];
#pragma omp parallel for
    for (size_t m = 0; m < M; m++) {
      double k = std::sqrt((double)K2[m]);
      double amp = (k >= kmin && k <= kmax) ? 1.0 : 0.0;
      if (spec && k > 0) amp *= std::pow(k, -(D + 1) / 2.0 + 2.0) * std::exp(-k * k / 4.0); // smooth peaked shape
      a[m] *= amp;
    }
  }
  project(u);
  double E = energy(u);
  double s = std::sqrt(target_E / E);
  for (int i = 0; i < D; i++) { cd* a = u.c[i];
#pragma omp parallel for
    for (size_t m = 0; m < M; m++) a[m] *= s; }
}

// to real space: ur[i] = u_i(x)
static double to_real(const Field& u) {
  double umax = 0;
  for (int i = 0; i < D; i++) {
    std::memcpy(cw, u.c[i], M * sizeof(cd));
    fftw_execute_dft_c2r(pc2r, reinterpret_cast<fftw_complex*>(cw), ur[i]);
    double mx = 0; double* p = ur[i];
#pragma omp parallel for reduction(max:mx)
    for (size_t r = 0; r < R; r++) mx = std::max(mx, std::fabs(p[r]));
    umax = std::max(umax, mx);
  }
  return umax;
}

// one RK3 stage: q = A q + dt F(u); u += B q.  ur must hold u in real space.
static void stage(Field& u, Field& q, double A, double B, double dt, const Field* driver=nullptr) {
  const Field& ref = driver ? *driver : u;
  double Ef = forced_energy(ref);
  double alpha = (Ef > 1e-300 && P.eps > 0) ? P.eps / (2.0 * Ef) : 0.0;
  double kf2 = P.kf * P.kf + 1e-9;
  for (int i = 0; i < D; i++) {
    cd* qi = q.c[i]; cd* ui = u.c[i];
#pragma omp parallel for schedule(static)
    for (size_t m = 0; m < M; m++) {
      qi[m] = A * qi[m] - dt * P.nu * K2[m] * ui[m];
      if (K2[m] <= kf2) qi[m] += dt * alpha * ref.c[i][m];
    }
  }
  const double inv = 1.0 / (double)R;
  const cd I(0, 1);
  for (int i = 0; i < D; i++)
    for (int j = i; j < D; j++) {
      double* a = ur[i]; double* b = ur[j];
#pragma omp parallel for schedule(static)
      for (size_t r = 0; r < R; r++) rw[r] = a[r] * b[r];
      fftw_execute_dft_r2c(pr2c, rw, reinterpret_cast<fftw_complex*>(cw));
      cd* qi = q.c[i]; cd* qj = q.c[j];
      double s = dt * inv;
#pragma omp parallel for schedule(static)
      for (size_t m = 0; m < M; m++) {
        if (!MASK[m]) continue;
        cd w = -I * s * cw[m];
        qi[m] += (double)KV[D * m + j] * w;
        if (i != j) qj[m] += (double)KV[D * m + i] * w;
      }
    }
  project(q);
  for (int i = 0; i < D; i++) {
    cd* qi = q.c[i]; cd* ui = u.c[i];
#pragma omp parallel for schedule(static)
    for (size_t m = 0; m < M; m++) ui[m] += B * qi[m];
  }
}

static const double RA[3] = {0.0, -5.0 / 9.0, -153.0 / 128.0};
static const double RB[3] = {1.0 / 3.0, 15.0 / 16.0, 8.0 / 15.0};

static double step(Field& u, Field& q, double dt, bool first_real_done, double* umax_out) {
  double um = 0;
  for (int s = 0; s < 3; s++) {
    double m = to_real(u);
    if (s == 0) um = m;
    stage(u, q, RA[s], RB[s], dt);
  }
  if (umax_out) *umax_out = um;
  return um;
}

static double diffnorm(const Field& a, const Field& b) {
  double s = 0;
  for (int i = 0; i < D; i++) {
    const cd* x = a.c[i]; const cd* y = b.c[i];
#pragma omp parallel for reduction(+:s)
    for (size_t m = 0; m < M; m++) s += WGT[m] * std::norm(x[m] - y[m]);
  }
  return std::sqrt(s);
}
// b = a + f*(b-a)
static void rescale(const Field& a, Field& b, double f) {
  for (int i = 0; i < D; i++) {
    const cd* x = a.c[i]; cd* y = b.c[i];
#pragma omp parallel for
    for (size_t m = 0; m < M; m++) y[m] = x[m] + f * (y[m] - x[m]);
  }
}
static std::vector<double> spectrum(const Field& u) {
  int nk = (int)(std::sqrt((double)D) * N / 2) + 2;
  std::vector<double> E(nk, 0.0);
  int nt = omp_get_max_threads();
  std::vector<std::vector<double>> loc(nt, std::vector<double>(nk, 0.0));
#pragma omp parallel
  {
    auto& L = loc[omp_get_thread_num()];
#pragma omp for
    for (size_t m = 0; m < M; m++) {
      double s = 0;
      for (int i = 0; i < D; i++) s += std::norm(u.c[i][m]);
      int b = (int)std::lround(std::sqrt((double)K2[m]));
      L[b] += 0.5 * WGT[m] * s;
    }
  }
  for (auto& L : loc) for (int b = 0; b < nk; b++) E[b] += L[b];
  return E;
}

static void parse(int argc, char** argv) {
  for (int a = 1; a < argc; a++) {
    std::string s(argv[a]); auto p = s.find('=');
    if (p == std::string::npos) continue;
    std::string k = s.substr(0, p), v = s.substr(p + 1);
    if (k == "N") P.N = atoi(v.c_str());
    else if (k == "nu") P.nu = atof(v.c_str());
    else if (k == "eps") P.eps = atof(v.c_str());
    else if (k == "kf") P.kf = atof(v.c_str());
    else if (k == "E0") P.E0 = atof(v.c_str());
    else if (k == "cfl") P.cfl = atof(v.c_str());
    else if (k == "dtmax") P.dtmax = atof(v.c_str());
    else if (k == "t_spin") P.t_spin = atof(v.c_str());
    else if (k == "t_trans") P.t_trans = atof(v.c_str());
    else if (k == "t_meas") P.t_meas = atof(v.c_str());
    else if (k == "tau_r") P.tau_r = atof(v.c_str());
    else if (k == "delta0") P.delta0 = atof(v.c_str());
    else if (k == "wall_hours") P.wall_hours = atof(v.c_str());
    else if (k == "ckpt_min") P.ckpt_min = atof(v.c_str());
    else if (k == "seed") P.seed = atoi(v.c_str());
    else if (k == "out") P.out = v;
    else if (k == "tag") P.tag = v;
    else if (k == "mode") ;  // handled in main
    else { fprintf(stderr, "unknown key %s\n", k.c_str()); exit(1); }
  }
}

struct Stats {  // running averages over the measurement window
  double T = 0, E = 0, eps_d = 0, Re = 0, L = 0, kmeta = 0, U = 0;
  double lnsum = 0, Tlam = 0; int nren = 0;
  std::vector<double> lam_windows;  // per-renorm lambda
  std::vector<double> Ehist, thist;
};

static void flow_diag(const Field& u, double& E, double& epsd, double& U, double& L, double& Re,
                      double& eta, double& kmeta) {
  E = energy(u);
  epsd = P.nu * enstrophy_k2(u);  // eps = 2 nu * (1/2) sum k^2|u|^2
  U = std::sqrt(2.0 * E / D);     // rms per component
  auto Ek = spectrum(u);
  double s1 = 0;
  for (size_t b = 1; b < Ek.size(); b++) s1 += Ek[b] / b;
  L = M_PI / (2.0 * U * U) * s1;  // 3D-convention integral scale
  Re = U * L / P.nu;
  eta = std::pow(P.nu * P.nu * P.nu / std::max(epsd, 1e-300), 0.25);
  int kc = N / 3; if (3 * kc >= N) kc = (N - 1) / 3;
  kmeta = kc * eta;
}

static void write_json(const char* fn, const Stats& S, const Field* u, double t, long nsteps,
                       double wall, const char* phase, double dtlast) {
  std::string tmp = std::string(fn) + ".tmp";
  FILE* f = fopen(tmp.c_str(), "w");
  if (!f) return;
  fprintf(f, "{\n \"problem\":\"PC-4611\",\"tag\":\"%s\",\"phase\":\"%s\",\n", P.tag.c_str(), phase);
  fprintf(f, " \"params\":{\"d\":6,\"N\":%d,\"nu\":%.8g,\"eps_in\":%.8g,\"kf\":%.4g,\"cfl\":%.3g,\"tau_r\":%.4g,\"delta0\":%.3g,\"seed\":%d,\"t_spin\":%.4g,\"t_trans\":%.4g},\n",
          P.N, P.nu, P.eps, P.kf, P.cfl, P.tau_r, P.delta0, P.seed, P.t_spin, P.t_trans);
  fprintf(f, " \"t\":%.8g,\"steps\":%ld,\"wall_s\":%.1f,\"dt_last\":%.6g,\n", t, nsteps, wall, dtlast);
  double T = S.T > 0 ? S.T : 1;
  double eps_m = S.eps_d / T, E_m = S.E / T, U_m = S.U / T, L_m = S.L / T, Re_m = S.Re / T, km = S.kmeta / T;
  double lam = S.Tlam > 0 ? S.lnsum / S.Tlam : NAN;
  double taueta = std::sqrt(P.nu / std::max(eps_m, 1e-300));
  // block error of lambda: split windows into 10 blocks
  double err = NAN; int nb = 10;
  if ((int)S.lam_windows.size() >= 2 * nb) {
    int per = S.lam_windows.size() / nb; std::vector<double> bm(nb, 0);
    for (int b = 0; b < nb; b++) { for (int k = 0; k < per; k++) bm[b] += S.lam_windows[b * per + k]; bm[b] /= per; }
    double mu = 0; for (double x : bm) mu += x; mu /= nb;
    double v = 0; for (double x : bm) v += (x - mu) * (x - mu); v /= (nb - 1);
    err = std::sqrt(v / nb);
  }
  fprintf(f, " \"meas_time\":%.6g,\"E_mean\":%.8g,\"eps_diss_mean\":%.8g,\"U_rms\":%.6g,\"L_int\":%.6g,\"Re\":%.6g,\"kmax_eta\":%.5g,\"tau_eta\":%.6g,\"T_L\":%.6g,\n",
          S.T, E_m, eps_m, U_m, L_m, Re_m, km, taueta, L_m / std::max(U_m, 1e-300));
  auto num=[](double v) -> std::string {
    if (!std::isfinite(v)) return "null";
    char b[64]; snprintf(b, sizeof b, "%.10g", v); return b;
  };
  fprintf(f, " \"lambda\":%s,\"lambda_err\":%s,\"lambda_tau_eta\":%s,\"lambda_T_L\":%s,\"n_renorm\":%d,\n",
          num(lam).c_str(), num(err).c_str(), num(lam*taueta).c_str(), num(lam*L_m/std::max(U_m,1e-300)).c_str(), S.nren);
  fprintf(f, " \"lambda_windows_tail\":[");
  size_t st = S.lam_windows.size() > 2000 ? S.lam_windows.size() - 2000 : 0;
  for (size_t i = st; i < S.lam_windows.size(); i++) fprintf(f, "%s%.6g", i > st ? "," : "", S.lam_windows[i]);
  fprintf(f, "],\n \"E_hist\":[");
  size_t s2 = S.Ehist.size() > 2000 ? S.Ehist.size() - 2000 : 0;
  for (size_t i = s2; i < S.Ehist.size(); i++) fprintf(f, "%s[%.6g,%.8g]", i > s2 ? "," : "", S.thist[i], S.Ehist[i]);
  fprintf(f, "],\n \"spectrum\":[");
  if (u) { auto Ek = spectrum(*u); for (size_t b = 0; b < Ek.size(); b++) fprintf(f, "%s%.6e", b ? "," : "", Ek[b]); }
  fprintf(f, "]\n}\n");
  fclose(f);
  rename(tmp.c_str(), fn);
}

int main(int argc, char** argv) {
  parse(argc, argv);
  std::string mode = "run";
  for (int a = 1; a < argc; a++) if (!strncmp(argv[a], "mode=", 5)) mode = argv[a] + 5;
  N = P.N; NH = N / 2 + 1;
  R = 1; for (int d = 0; d < D; d++) R *= N;
  M = R / N * NH;
  fftw_init_threads();
  fftw_plan_with_nthreads(omp_get_max_threads());
  auto t0 = std::chrono::steady_clock::now();
  auto wall = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
  setup_k();
  for (int i = 0; i < D; i++) ur[i] = ralloc();
  rw = ralloc(); cw = calloc_c();
  int n[D]; for (int d = 0; d < D; d++) n[d] = N;
  pr2c = fftw_plan_dft_r2c(D, n, rw, reinterpret_cast<fftw_complex*>(cw), FFTW_ESTIMATE);
  pc2r = fftw_plan_dft_c2r(D, n, reinterpret_cast<fftw_complex*>(cw), rw, FFTW_ESTIMATE);
  fprintf(stderr, "N=%d R=%zu M=%zu threads=%d setup %.2fs\n", N, R, M, omp_get_max_threads(), wall());

  Field u, q, v, qv; u.alloc(); q.alloc();
  std::mt19937_64 g(1000003ULL * P.seed + 17);
  random_field(u, g, 1.0, 3.0, P.E0, true);
  for (int i = 0; i < D; i++) std::memset((void*)q.c[i], 0, M * sizeof(cd));
  double dx = 2 * M_PI / N;
  int kc = N / 3; if (3 * kc >= N) kc = (N - 1) / 3;
  double dt_visc = 1.0 / (P.nu * D * kc * kc + 1e-300);  // RK3 stable for nu k^2 dt < 2.5

  if (mode == "test") {
    // inviscid unforced: energy must be conserved by the Galerkin-truncated nonlinearity
    double E0 = energy(u), nu0 = P.nu, ep0 = P.eps; P.nu = 0; P.eps = 0;
    double um = to_real(u), dt = P.cfl * dx / um, t = 0;
    for (int s = 0; s < 40; s++) { step(u, q, dt, false, &um); t += dt; }
    double E1 = energy(u);
    printf("TEST inviscid: E0=%.12g E1=%.12g relerr=%.3e t=%.4f maxdiv=%.3e\n", E0, E1, std::fabs(E1 - E0) / E0, t, max_div(u));
    // halve dt to show RK3 convergence of energy error
    P.nu = nu0; P.eps = ep0;
    // viscous decay of a single mode-shell: compare to exp(-2 nu k^2 t) with tiny amplitude (linear regime)
    Field w; w.alloc();
    for (int i = 0; i < D; i++) std::memset((void*)w.c[i], 0, M * sizeof(cd));
    // set u = A sin(x2) e1 : Fourier at k=(0,+-1,0,0,0,0)? choose k along last dim: k5=1 (half-storage index)
    size_t m1 = 1;  // idx5=1, others 0 -> k=(0,0,0,0,0,1)
    w.c[0][m1] = cd(0, -0.5e-3);
    double Ew0 = energy(w); double epsS = P.eps; P.eps = 0;
    for (int i = 0; i < D; i++) std::memset((void*)q.c[i], 0, M * sizeof(cd));
    double dtv = 0.01; int ns = 100;
    for (int s = 0; s < ns; s++) step(w, q, dtv, false, &um);
    double Ew1 = energy(w), ex = Ew0 * std::exp(-2 * P.nu * 1.0 * dtv * ns);
    printf("TEST viscous single mode: E/E_exact=%.10f (exact nonlinear: shear mode is an exact NS solution)\n", Ew1 / ex);
    P.eps = epsS;
    return 0;
  }

  Stats S; double t = 0; long nst = 0; double dt = P.dtmax;
  double last_ck = wall();
  double wall_lim = P.wall_hours * 3600.0;
  // ---- spin-up ----
  while (t < P.t_spin && wall() < wall_lim) {
    double um; step(u, q, dt, false, &um);
    t += dt; nst++;
    dt = std::min({P.cfl * dx / std::max(um, 1e-12), P.dtmax, dt_visc});
    if (nst % 20 == 0) { S.thist.push_back(t); S.Ehist.push_back(energy(u)); }
    if (nst % 200 == 0 || nst <= 5) fprintf(stderr, "spin t=%.3f E=%.5g dt=%.4g wall=%.0f\n", t, energy(u), dt, wall());
    if (wall() - last_ck > 60 * P.ckpt_min) { write_json(P.out.c_str(), S, &u, t, nst, wall(), "spinup", dt); last_ck = wall(); }
  }
  // ---- twin ----
  v.alloc(); qv.alloc();
  for (int i = 0; i < D; i++) { std::memcpy(v.c[i], u.c[i], M * sizeof(cd)); std::memset((void*)qv.c[i], 0, M * sizeof(cd)); }
  Field pert; pert.alloc();
  random_field(pert, g, 1.0, 1e9, 1.0, false);
  double dnorm = P.delta0 * std::sqrt(2.0 * energy(u));
  { double pn = std::sqrt(2.0 * energy(pert)); for (int i = 0; i < D; i++) for (size_t m = 0; m < M; m++) v.c[i][m] += pert.c[i][m] * (dnorm / pn); }
  for (int i = 0; i < D; i++) fftw_free(pert.c[i]);
  double t_twin0 = t, tr = 0;
  // Note: both trajectories advance with the same dt sequence (dt set from reference umax).
  while (wall() < wall_lim && t - t_twin0 < P.t_trans + P.t_meas) {
    double um, umv;
    // Advance the twin first at each substep, while the reference forcing is still available.
    for(int j=0;j<3;j++){
      double mv=to_real(v);
      stage(v,qv,RA[j],RB[j],dt,&u);
      double mu=to_real(u);
      stage(u,q,RA[j],RB[j],dt);
      if(!j){um=mu;umv=mv;}
    }
    t += dt; nst++; tr += dt;
    bool meas = (t - t_twin0) > P.t_trans;
    if (meas) {
      double E, epsd, U, L, Re, eta, kme;
      if (nst % 5 == 0) {
        flow_diag(u, E, epsd, U, L, Re, eta, kme);
        double w = 5 * dt;
        S.T += w; S.E += w * E; S.eps_d += w * epsd; S.U += w * U; S.L += w * L; S.Re += w * Re; S.kmeta += w * kme;
      }
    }
    if (tr >= P.tau_r) {
      double dn = diffnorm(u, v);
      double g1 = std::log(dn / dnorm);
      if (meas) { S.lnsum += g1; S.Tlam += tr; S.nren++; S.lam_windows.push_back(g1 / tr); }
      rescale(u, v, dnorm / dn);
      tr = 0;
    }
    dt = std::min({P.cfl * dx / std::max(std::max(um, umv), 1e-12), P.dtmax, dt_visc});
    if (nst % 20 == 0) { S.thist.push_back(t); S.Ehist.push_back(energy(u)); }
    if (nst % 200 == 0) fprintf(stderr, "twin t=%.3f E=%.5g dt=%.4g nren=%d lam=%.5g wall=%.0f\n", t, energy(u), dt, S.nren,
                                S.Tlam > 0 ? S.lnsum / S.Tlam : NAN, wall());
    if (wall() - last_ck > 60 * P.ckpt_min) { write_json(P.out.c_str(), S, &u, t, nst, wall(), meas ? "measure" : "transient", dt); last_ck = wall(); }
  }
  write_json(P.out.c_str(), S, &u, t, nst, wall(), "final", dt);
  fprintf(stderr, "done t=%.3f steps=%ld wall=%.1f\n", t, nst, wall());
  return 0;
}
