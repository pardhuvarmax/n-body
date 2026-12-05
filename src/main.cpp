// nbody: direct O(N^2) softened-gravity N-body, KDK leapfrog, seq / OpenMP.
// Usage: nbody <run|kepler|bench> [--config file.cfg] [--key value ...]
#include <sys/resource.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <sstream>

#include "nbody.hpp"

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;
static double secs(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); }

double Config::d(const std::string& k, double def) const { auto it = kv.find(k); return it == kv.end() ? def : std::stod(it->second); }
long long Config::i(const std::string& k, long long def) const { auto it = kv.find(k); return it == kv.end() ? def : std::stoll(it->second); }
std::string Config::s(const std::string& k, const std::string& def) const { auto it = kv.find(k); return it == kv.end() ? def : it->second; }

static void load_file(Config& c, const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open config " + path);
  std::string line;
  while (std::getline(in, line)) {
    if (auto h = line.find('#'); h != std::string::npos) line.erase(h);
    auto eq = line.find('=');
    if (eq == std::string::npos) continue;
    auto trim = [](std::string s) { s.erase(0, s.find_first_not_of(" \t")); s.erase(s.find_last_not_of(" \t\r") + 1); return s; };
    c.kv[trim(line.substr(0, eq))] = trim(line.substr(eq + 1));
  }
}
static Config parse(int argc, char** argv) {
  Config c;
  for (int a = 2; a + 1 < argc; a += 2) {  // config files first so CLI overrides
    if (std::string(argv[a]) == "--config") load_file(c, argv[a + 1]);
  }
  for (int a = 2; a + 1 < argc; a += 2) {
    std::string k = argv[a];
    if (k == "--config") continue;
    if (k.rfind("--", 0) != 0) throw std::runtime_error("bad arg " + k);
    c.kv[k.substr(2)] = argv[a + 1];
  }
  return c;
}
static std::vector<double> list(const std::string& s) {
  std::vector<double> v; std::stringstream ss(s); std::string t;
  while (std::getline(ss, t, ',')) v.push_back(std::stod(t));
  return v;
}
static double median(std::vector<double> v) { std::sort(v.begin(), v.end()); size_t n = v.size(); return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]); }
static double maxrss_mb() { rusage r; getrusage(RUSAGE_SELF, &r); return r.ru_maxrss / 1024.0; }

static MergerParams merger_params(const Config& c) {
  MergerParams p;
  p.n = c.i("n", 4000); p.mass_ratio = c.d("mass_ratio", p.mass_ratio); p.bulge_frac = c.d("bulge_frac", p.bulge_frac);
  p.halo_frac = c.d("halo_frac", p.halo_frac); p.halo_a = c.d("halo_a", p.halo_a);
  p.rd = c.d("rd", p.rd); p.rmax = c.d("rmax", p.rmax); p.zd = c.d("zd", p.zd); p.sigma_frac = c.d("sigma_frac", p.sigma_frac);
  p.rp = c.d("rp", p.rp); p.d0 = c.d("d0", p.d0);
  p.incl1 = c.d("incl1", p.incl1); p.incl2 = c.d("incl2", p.incl2); p.omega1 = c.d("omega1", p.omega1); p.omega2 = c.d("omega2", p.omega2);
  p.halo_model = (int)c.i("halo_model", 0);
  p.isolated = c.s("scenario", "merger") == "isolated";  // (also: "plummer", "satellite" handled in run_mode)
  p.seed = (unsigned long long)c.i("seed", 12345);
  return p;
}

static void set_threads(int t) { omp_set_num_threads(t); }
static void print_mem(size_t n) {
  std::printf("memory estimate: %.2f MB (11 double arrays + ids) for N=%zu\n", n * (11 * 8 + 4) / 1e6, n);
}

static const char* DIAG_HDR = "step,time,ke,pe,etot,dE_rel,px,py,pz,pmag,lx,ly,lz,dL_rel,cx,cy,cz\n";

static int run_mode(const Config& c) {
  MergerParams mp = merger_params(c);
  System s;
  s.eps = c.d("eps", 0.05);
  if (mp.n > 100000 && c.i("force", 0) == 0) { std::fprintf(stderr, "n>100000 needs --force 1\n"); return 1; }
  print_mem(mp.n);
  const double dt = c.d("dt", 0.005);
  const long steps = c.i("steps", 12000), out_every = c.i("out_every", 200), diag_every = c.i("diag_every", 100);
  const std::string impl = c.s("impl", "omp");
  const Method meth = impl == "seq" ? Method::Seq : impl == "bh" ? Method::BH : Method::Omp;
  const bool omp = meth != Method::Seq;
  s.theta = c.d("theta", 0.5); s.quad = c.i("quad", 0) != 0; s.par_build = c.i("par_build", 0) != 0; s.walk_order = c.i("walk_order", 1) != 0; s.build_depth = (int)c.i("build_depth", 3);
  const std::string scen = c.s("scenario", "merger");
  int threads = (int)c.i("threads", 12);
  set_threads(omp ? threads : 1);
  const std::string out = c.s("out", "data/run");
  fs::create_directories(out);
  PlummerParams pp; pp.n = (size_t)c.i("n", 4000); pp.M = c.d("M", 1.0); pp.a = c.d("a", 1.0); pp.ms = scen == "satellite" ? c.d("ms", 0.02) : 0.0;
  pp.r0 = c.d("r0", 0.6); pp.seed = mp.seed; pp.umax = c.d("umax", 0.999); pp.model = (int)c.i("model", 0);
  if (scen == "plummer" || scen == "satellite") { make_plummer(s, pp); mp.n = s.n; } else make_merger(s, mp);
  long track2 = c.i("track2", -1);
  if (scen == "merger" && !mp.isolated && track2 < 0) track2 = (long)std::llround(mp.n / (1.0 + mp.mass_ratio));  // index of galaxy-2 bulge
  // relaxation diagnostic: specific energy of initially-inner halo particles in the analytic Plummer potential
  std::vector<size_t> inner; std::vector<double> eps0;
  auto spec_e = [&](size_t i, const Diag& d) {
    double X = s.x[i] - d.cx, Y = s.y[i] - d.cy, Z = s.z[i] - d.cz;
    return 0.5 * (s.vx[i]*s.vx[i] + s.vy[i]*s.vy[i] + s.vz[i]*s.vz[i]) - s.G * pp.M / std::sqrt(X*X + Y*Y + Z*Z + pp.a*pp.a);
  };
  if (scen == "plummer") {
    Diag dd = diagnostics(s);
    for (size_t i = 0; i < s.n; ++i) { double X = s.x[i]-dd.cx, Y = s.y[i]-dd.cy, Z = s.z[i]-dd.cz; if (std::sqrt(X*X+Y*Y+Z*Z) < 2 * pp.a) { inner.push_back(i); eps0.push_back(spec_e(i, dd)); } }
  }
  double est = (double)mp.n * mp.n * steps / (omp ? 2e9 : 3e8);
  std::printf("N=%zu steps=%ld dt=%g T=%g eps=%g impl=%s theta=%g threads=%d  rough runtime estimate ~%.0f s\n", s.n, steps, dt, steps * dt, s.eps, impl.c_str(), s.theta, omp ? threads : 1, est);

  accel(s, meth);
  if (auto dp = c.s("dump_accel", ""); !dp.empty()) {  // for external cross-checks (REBOUND)
    std::ofstream da(dp); da << "ax,ay,az\n"; char b[128];
    for (size_t i = 0; i < s.n; ++i) { std::snprintf(b, sizeof b, "%.17g,%.17g,%.17g\n", s.ax[i], s.ay[i], s.az[i]); da << b; }
  }
  Diag d0 = diagnostics(s);
  std::ofstream dcsv(out + "/diagnostics.csv");
  dcsv << DIAG_HDR;
  std::ofstream tcsv(out + "/track.csv"); tcsv << "time,x0,y0,z0,vx0,vy0,vz0,x1,y1,z1,relax_de2,relax_n,lag10,lag50,lag90,virial_2K_over_W\n";
  std::vector<std::pair<double, std::string>> frames;
  auto t0 = Clock::now();
  double tforce = 0;
  for (long k = 0; k <= steps; ++k) {
    if (k % diag_every == 0) {
      Diag d = diagnostics(s);
      double L0 = std::sqrt(d0.lx*d0.lx + d0.ly*d0.ly + d0.lz*d0.lz), L = std::sqrt(d.lx*d.lx + d.ly*d.ly + d.lz*d.lz);
      char buf[512];
      std::snprintf(buf, sizeof buf, "%ld,%.9g,%.12g,%.12g,%.12g,%.6e,%.6e,%.6e,%.6e,%.6e,%.9g,%.9g,%.9g,%.6e,%.9g,%.9g,%.9g\n", k, k * dt, d.ke, d.pe, d.etot,
                    (d.etot - d0.etot) / std::fabs(d0.etot), d.px, d.py, d.pz, std::sqrt(d.px*d.px + d.py*d.py + d.pz*d.pz), d.lx, d.ly, d.lz, (L - L0) / L0, d.cx, d.cy, d.cz);
      dcsv << buf;
      {
        double de2 = 0; for (size_t j = 0; j < inner.size(); ++j) { double e = spec_e(inner[j], d) - eps0[j]; de2 += e * e; }
        if (!inner.empty()) de2 /= inner.size();
        const size_t k2 = track2 >= 0 ? (size_t)track2 : 0;
        double l10 = 0, l50 = 0, l90 = 0;
        if (scen == "isolated") {  // lag10 = disk r50, lag50 = halo r50, lag90 = disk r90 (about the centre of mass)
          std::vector<double> rd, rh; for (size_t i = 0; i < s.n; ++i) { double r = std::sqrt((s.x[i]-d.cx)*(s.x[i]-d.cx) + (s.y[i]-d.cy)*(s.y[i]-d.cy) + (s.z[i]-d.cz)*(s.z[i]-d.cz)); if (s.comp[i] == 1) rd.push_back(r); else if (s.comp[i] == 2) rh.push_back(r); }
          std::sort(rd.begin(), rd.end()); std::sort(rh.begin(), rh.end()); if (!rd.empty()) { l10 = rd[rd.size() / 2]; l90 = rd[rd.size() * 9 / 10]; } if (!rh.empty()) l50 = rh[rh.size() / 2];
        }
        if (scen == "plummer") { std::vector<double> rr(s.n); for (size_t i = 0; i < s.n; ++i) rr[i] = std::sqrt((s.x[i]-d.cx)*(s.x[i]-d.cx) + (s.y[i]-d.cy)*(s.y[i]-d.cy) + (s.z[i]-d.cz)*(s.z[i]-d.cz));
          std::sort(rr.begin(), rr.end()); l10 = rr[s.n / 10]; l50 = rr[s.n / 2]; l90 = rr[s.n * 9 / 10]; }
        char tb[600]; std::snprintf(tb, sizeof tb, "%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9e,%zu,%.5g,%.5g,%.5g,%.6g\n", k * dt, s.x[0], s.y[0], s.z[0], s.vx[0], s.vy[0], s.vz[0], s.x[k2], s.y[k2], s.z[k2], de2, inner.size(), l10, l50, l90, -2 * d.ke / d.pe);
        tcsv << tb;
      }
      if (k % (diag_every * 10) == 0) std::printf("step %ld t=%.3f dE/|E0|=%.3e |p|=%.2e  (%.1fs)\n", k, k * dt, (d.etot - d0.etot) / std::fabs(d0.etot), std::sqrt(d.px*d.px + d.py*d.py + d.pz*d.pz), secs(t0, Clock::now()));
    }
    if (out_every > 0 && k % out_every == 0) {
      char name[64]; std::snprintf(name, sizeof name, "frame_%05ld.vtp", k / out_every);
      write_vtp(s, out + "/" + name);
      frames.emplace_back(k * dt, name);
    }
    if (k == steps) break;
    auto a = Clock::now();
    step_kdk(s, dt, meth);
    tforce += secs(a, Clock::now());
  }
  if (out_every > 0 && out_every <= steps) write_pvd(frames, out + "/series.pvd");
  if (c.i("final_csv", 0)) {
    std::ofstream f(out + "/final.csv"); f << "x,y,z,vx,vy,vz,m,gal,comp\n"; char b[256];
    for (size_t i = 0; i < s.n; ++i) { std::snprintf(b, sizeof b, "%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%d,%d\n", s.x[i], s.y[i], s.z[i], s.vx[i], s.vy[i], s.vz[i], s.m[i], s.gal[i], s.comp[i]); f << b; }
  }
  double wall = secs(t0, Clock::now());
  std::printf("done: wall %.2f s, %.3f ms/step (integrate), %zu frames, peak RSS %.1f MB\n", wall, 1e3 * tforce / steps, frames.size(), maxrss_mb());
  return 0;
}

// Kepler two-body sanity check, softening = 0: analytic period, energy, L; convergence in dt.
static int kepler_mode(const Config& c) {
  const double e = c.d("e", 0.6), m1 = 1.0, m2 = c.d("m2", 0.5), a = 1.0;
  const int orbits = (int)c.i("orbits", 10);
  std::ofstream csv(c.s("out", "output/kepler_convergence.csv"));
  csv << "steps_per_orbit,dt,orbits,max_dE_rel,max_dL_rel,pos_err_after_n_orbits,period_analytic\n";
  for (double spo : list(c.s("spo", "50,100,200,400,800,1600"))) {
    System s; double T = make_kepler(s, m1, m2, a, e);
    double dt = T / spo; long steps = (long)std::llround(spo * orbits);
    accel_seq(s);
    Diag d0 = diagnostics(s); double L0 = d0.lz, x0 = s.x[0] - s.x[1], y0 = s.y[0] - s.y[1];
    double maxdE = 0, maxdL = 0;
    for (long k = 0; k < steps; ++k) {
      step_kdk(s, dt, Method::Seq);
      Diag d = diagnostics(s);
      maxdE = std::max(maxdE, std::fabs((d.etot - d0.etot) / d0.etot));
      maxdL = std::max(maxdL, std::fabs((d.lz - L0) / L0));
    }
    double err = std::hypot(s.x[0] - s.x[1] - x0, s.y[0] - s.y[1] - y0);  // should return to start after integer orbits
    char b[256]; std::snprintf(b, sizeof b, "%g,%.9g,%d,%.6e,%.6e,%.6e,%.9g\n", spo, dt, orbits, maxdE, maxdL, err, T);
    csv << b; std::fputs(b, stdout);
  }
  return 0;
}

static int bench_mode(const Config& c) {
  const auto ns = list(c.s("ns", "500,1000,2000,4000,8000"));
  const auto ths = list(c.s("threads", "2,4,8,12,16,24"));
  const long steps = c.i("steps", 20); const int reps = (int)c.i("reps", 9);
  const double dt = c.d("dt", 0.005);
  const bool base_omp1 = c.s("baseline", "seq") == "omp1";  // baseline = 1 OpenMP thread under the same pinning (for core-type studies)
  std::ofstream csv(c.s("out", "output/benchmark.csv"));
  csv << "impl,threads,n,steps,dt,sim_time,reps,median_s,min_s,max_s,ms_per_step_median,ms_per_step_min,ms_per_step_max,gpairs_per_s,speedup,efficiency,max_pos_diff_vs_ref,peak_rss_mb\n";
  for (double nd : ns) {
    MergerParams mp = merger_params(c); mp.n = (size_t)nd;
    System ref; ref.eps = c.d("eps", 0.05); make_merger(ref, mp);
    System reffinal; double tref = 0;
    const double warm = c.d("warmup_s", 3.0);  // spin the target cores up to their steady clock before timing (CPU starts in a low-power state)
    auto run = [&](Method meth, int th, System& out) {
      std::vector<double> t;
      { System w = ref; set_threads(th); accel(w, meth); auto a0 = Clock::now(); while (secs(a0, Clock::now()) < warm) step_kdk(w, dt, meth); }
      for (int r = 0; r < reps; ++r) {
        System s = ref; set_threads(th);
        accel(s, meth);
        auto a = Clock::now();
        for (long k = 0; k < steps; ++k) step_kdk(s, dt, meth);
        t.push_back(secs(a, Clock::now()));
        if (r == 0) out = s;
      }
      return t;
    };
    auto emit = [&](const char* impl, int th, std::vector<double> t, double diff, double sp) {
      double med = median(t), mn = *std::min_element(t.begin(), t.end()), mx = *std::max_element(t.begin(), t.end());
      double pairs = (double)mp.n * (mp.n - 1) * steps;
      char b[640]; std::snprintf(b, sizeof b, "%s,%d,%zu,%ld,%g,%g,%d,%.6f,%.6f,%.6f,%.4f,%.4f,%.4f,%.4f,%.3f,%.3f,%.3e,%.1f\n", impl, th, mp.n, steps, dt, steps * dt, reps, med, mn, mx,
                    1e3 * med / steps, 1e3 * mn / steps, 1e3 * mx / steps, pairs / med / 1e9, sp, sp / th, diff, maxrss_mb());
      csv << b << std::flush; std::fputs(b, stdout);
    };
    if (!base_omp1) {
      auto t = run(Method::Seq, 1, reffinal); tref = median(t);
      emit("seq", 1, t, 0.0, 1.0);
    }
    for (double th : ths) {
      System f; auto t = run(Method::Omp, (int)th, f);
      if (base_omp1 && reffinal.n == 0) { reffinal = f; tref = median(t) * th; }  // first entry must be 1 thread; tref*th makes speedup = t1/t, eff = speedup/th
      double diff = 0;
      for (size_t i = 0; i < f.n; ++i) diff = std::max({diff, std::fabs(f.x[i] - reffinal.x[i]), std::fabs(f.y[i] - reffinal.y[i]), std::fabs(f.z[i] - reffinal.z[i])});
      emit("omp", (int)th, t, diff, base_omp1 ? (tref / th) / median(t) : tref / median(t));
    }
  }
  return 0;
}

// Barnes-Hut accuracy/speed vs direct summation on the same initial conditions (monopole and quadrupole).
static int bhtest_mode(const Config& c) {
  const auto ns = list(c.s("ns", "4000,16000,64000")), thetas = list(c.s("thetas", "0.3,0.5,0.7,1.0")), quads = list(c.s("quads", "0,1"));
  const int th = (int)c.i("threads", 16), reps = (int)c.i("reps", 7); set_threads(th);
  std::ofstream csv(c.s("out", "output/barneshut.csv"));
  csv << "n,theta,quad,threads,reps,t_direct_ms,t_bh_ms_median,t_bh_ms_min,t_bh_ms_max,build_ms,traverse_ms,speedup_vs_direct,rms_rel_force_err,p99_rel_force_err,max_rel_force_err\n";
  auto timed = [&](auto&& fn, std::vector<double>* parts = nullptr) {
    std::vector<double> t, b, tr;
    for (int r = 0; r < reps; ++r) { auto a = Clock::now(); fn(); t.push_back(secs(a, Clock::now())); b.push_back(bh_times.bbox + bh_times.insert + bh_times.moments); tr.push_back(bh_times.traverse); }
    if (parts) *parts = {median(b), median(tr)};
    return t;
  };
  for (double nd : ns) {
    MergerParams mp = merger_params(c); mp.n = (size_t)nd;
    System s; s.eps = c.d("eps", 0.05); make_merger(s, mp);
    { auto a0 = Clock::now(); while (secs(a0, Clock::now()) < c.d("warmup_s", 3.0)) accel_omp(s); }
    double td = median(timed([&] { accel_omp(s); }));
    auto ax = s.ax, ay = s.ay, az = s.az;
    for (double q : quads) for (double theta : thetas) {
      s.theta = theta; s.quad = q != 0;
      { auto a0 = Clock::now(); while (secs(a0, Clock::now()) < 0.5) accel_bh(s); }
      std::vector<double> parts; auto t = timed([&] { accel_bh(s); }, &parts);
      std::vector<double> err(s.n);
      for (size_t i = 0; i < s.n; ++i)
        err[i] = std::sqrt((s.ax[i]-ax[i])*(s.ax[i]-ax[i]) + (s.ay[i]-ay[i])*(s.ay[i]-ay[i]) + (s.az[i]-az[i])*(s.az[i]-az[i])) / std::sqrt(ax[i]*ax[i] + ay[i]*ay[i] + az[i]*az[i]);
      double ms = 0; for (double e : err) ms += e * e;
      std::sort(err.begin(), err.end());
      double med = median(t);
      char b[512]; std::snprintf(b, sizeof b, "%zu,%g,%d,%d,%d,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.2f,%.4e,%.4e,%.4e\n", s.n, theta, (int)q, th, reps, 1e3 * td, 1e3 * med, 1e3 * *std::min_element(t.begin(), t.end()),
                    1e3 * *std::max_element(t.begin(), t.end()), 1e3 * parts[0], 1e3 * parts[1], td / med, std::sqrt(ms / s.n), err[(size_t)(0.99 * s.n)], err.back());
      csv << b << std::flush; std::fputs(b, stdout);
    }
  }
  return 0;
}

// Barnes-Hut scaling: build / traverse breakdown vs N and vs threads (fixed theta, monopole or quadrupole).
static int bhscale_mode(const Config& c) {
  const auto ns = list(c.s("ns", "1000,4000,16000,64000,256000")), ths = list(c.s("threads", "24"));
  const int reps = (int)c.i("reps", 7);
  std::ofstream csv(c.s("out", "output/bh_scaling.csv"));
  csv << "n,threads,theta,quad,par_build,reps,total_ms_median,total_ms_min,total_ms_max,bbox_ms,insert_ms,moments_ms,traverse_ms,build_fraction,order_ms,walk_order\n";
  for (double nd : ns) {
    MergerParams mp = merger_params(c); mp.n = (size_t)nd;
    System s; s.eps = c.d("eps", 0.05); s.theta = c.d("theta", 0.5); s.quad = c.i("quad", 0) != 0; s.par_build = c.i("par_build", 0) != 0; s.walk_order = c.i("walk_order", 1) != 0; s.build_depth = (int)c.i("build_depth", 3); make_merger(s, mp);
    for (double th : ths) {
      set_threads((int)th);
      { auto a0 = Clock::now(); while (secs(a0, Clock::now()) < c.d("warmup_s", 2.0)) accel_bh(s); }
      std::vector<double> t, b0, b1, b2, b3, b4;
      for (int r = -1; r < reps; ++r) {  // r=-1: warm-up
        auto a = Clock::now(); accel_bh(s); double e = secs(a, Clock::now());
        if (r < 0) continue;
        t.push_back(e); b0.push_back(bh_times.bbox); b1.push_back(bh_times.insert); b2.push_back(bh_times.moments); b3.push_back(bh_times.traverse); b4.push_back(bh_times.order);
      }
      double med = median(t), build = median(b0) + median(b1) + median(b2);
      char b[512]; std::snprintf(b, sizeof b, "%zu,%d,%g,%d,%d,%d,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.4f,%.3f,%d\n", s.n, (int)th, s.theta, (int)s.quad, (int)s.par_build, reps, 1e3 * med, 1e3 * *std::min_element(t.begin(), t.end()),
                    1e3 * *std::max_element(t.begin(), t.end()), 1e3 * median(b0), 1e3 * median(b1), 1e3 * median(b2), 1e3 * median(b3), build / (build + median(b3)), 1e3 * median(b4), (int)s.walk_order);
      csv << b << std::flush; std::fputs(b, stdout);
    }
  }
  return 0;
}

// Block (individual) timesteps with direct summation. Step of particle i: dt_max / 2^level_i, level chosen from dt <= eta sqrt(eps/|a|).
// Every tick (= dt_max / 2^L) all particles drift; only particles whose step ends get a new force, a closing and an opening half-kick.
// levels=0 reproduces a fixed global step dt_max. Energy is evaluated at the synchronisation points (multiples of dt_max).
static int block_mode(const Config& c) {
  MergerParams mp = merger_params(c); System s; s.eps = c.d("eps", 0.05); make_merger(s, mp);
  set_threads((int)c.i("threads", 24));
  const double dtmax = c.d("dt_max", 0.04), eta = c.d("eta", 0.1), T = c.d("T", 60.0); const int L = (int)c.i("levels", 5);
  const double dtmin = dtmax / (double)(1 << L); const long ticks_total = (long)std::llround(T / dtmin), nsync = 1L << L;
  const size_t n = s.n; std::vector<int> lev(n, 0), act; act.reserve(n);
  auto level_for = [&](size_t i, int cur, long tick) {
    double a = std::sqrt(s.ax[i]*s.ax[i] + s.ay[i]*s.ay[i] + s.az[i]*s.az[i]) + 1e-300, dtc = eta * std::sqrt(s.eps / a);
    int l = 0; while (l < L && dtmax / (double)(1 << l) > dtc) ++l;                 // smallest level with dt <= dtc
    if (l < cur && (tick % (nsync >> l)) != 0) l = cur;                            // may only coarsen when the new step is aligned with the grid
    return l;
  };
  auto ticks_of = [&](int l) { return nsync >> l; };
  auto a0 = Clock::now(); accel_omp(s); double pairs = (double)n * (n - 1);
  const Diag d0 = diagnostics(s);
  for (size_t i = 0; i < n; ++i) { lev[i] = level_for(i, 0, 0); double h = 0.5 * dtmax / (double)(1 << lev[i]); s.vx[i] += h * s.ax[i]; s.vy[i] += h * s.ay[i]; s.vz[i] += h * s.az[i]; }
  double maxdE = 0; std::vector<long> hist(L + 1, 0);
  for (long tick = 1; tick <= ticks_total; ++tick) {
    for (size_t i = 0; i < n; ++i) { s.x[i] += dtmin * s.vx[i]; s.y[i] += dtmin * s.vy[i]; s.z[i] += dtmin * s.vz[i]; }
    act.clear(); for (size_t i = 0; i < n; ++i) if (tick % ticks_of(lev[i]) == 0) act.push_back((int)i);
    if (act.empty()) continue;
    accel_subset(s, act); pairs += (double)act.size() * (n - 1);
    for (int i : act) { double h = 0.5 * dtmax / (double)(1 << lev[i]); s.vx[i] += h * s.ax[i]; s.vy[i] += h * s.ay[i]; s.vz[i] += h * s.az[i]; }  // close the step
    if (tick % nsync == 0) { Diag d = diagnostics(s); maxdE = std::max(maxdE, std::fabs((d.etot - d0.etot) / d0.etot)); }                       // all particles synchronised here
    for (int i : act) { lev[i] = level_for(i, lev[i], tick); double h = 0.5 * dtmax / (double)(1 << lev[i]); s.vx[i] += h * s.ax[i]; s.vy[i] += h * s.ay[i]; s.vz[i] += h * s.az[i]; }  // open the next step
    if (tick % nsync == 0) for (size_t i = 0; i < n; ++i) ++hist[lev[i]];
  }
  double wall = secs(a0, Clock::now()); Diag dN = diagnostics(s);
  std::ofstream csv(c.s("out", "output/exp/blockstep.csv"), std::ios::app); if (csv.tellp() == 0) csv << "n,T,dt_max,levels,eta,max_abs_dE_rel,pair_interactions,wall_s,mean_level,final_pmag\n";
  double ml = 0, tot = 0; for (int l = 0; l <= L; ++l) { ml += l * (double)hist[l]; tot += hist[l]; }
  char b[300]; std::snprintf(b, sizeof b, "%zu,%g,%g,%d,%g,%.4e,%.4e,%.3f,%.3f,%.3e\n", n, T, dtmax, L, eta, maxdE, pairs, wall, tot > 0 ? ml / tot : 0.0, std::sqrt(dN.px*dN.px + dN.py*dN.py + dN.pz*dN.pz));
  csv << b; std::fputs(b, stdout); return 0;
}

// Check that the parallel tree build reproduces the serial build (forces agree to round-off) and compare timings.
static int bhcheck_mode(const Config& c) {
  MergerParams mp = merger_params(c); mp.n = (size_t)c.i("n", 50000);
  System s; s.eps = c.d("eps", 0.05); s.theta = c.d("theta", 0.5); s.quad = c.i("quad", 1) != 0; s.build_depth = (int)c.i("build_depth", 3); make_merger(s, mp);
  set_threads((int)c.i("threads", 24));
  s.par_build = false; accel_bh(s); auto ax = s.ax, ay = s.ay, az = s.az; auto tser = bh_times;
  s.par_build = true; accel_bh(s); auto tpar = bh_times;
  double mx = 0, ms = 0;
  for (size_t i = 0; i < s.n; ++i) { double a = std::sqrt(ax[i]*ax[i] + ay[i]*ay[i] + az[i]*az[i]), d = std::sqrt((s.ax[i]-ax[i])*(s.ax[i]-ax[i]) + (s.ay[i]-ay[i])*(s.ay[i]-ay[i]) + (s.az[i]-az[i])*(s.az[i]-az[i])) / a; mx = std::max(mx, d); ms += d * d; }
  s.par_build = false; s.walk_order = true; accel_bh(s); double mw = 0; for (size_t i = 0; i < s.n; ++i) mw = std::max({mw, std::fabs(s.ax[i]-ax[i]), std::fabs(s.ay[i]-ay[i]), std::fabs(s.az[i]-az[i])});
  std::printf("walk_order on/off: max absolute force difference %.3e (identical if 0)\n", mw);
  std::printf("N=%zu quad=%d depth=%d: serial-vs-parallel build force difference: max %.3e rms %.3e\nserial build ms: bbox %.2f insert %.2f moments %.2f | parallel: bbox %.2f build %.2f skeleton-moments %.2f\n", s.n, (int)s.quad, s.build_depth, mx, std::sqrt(ms / s.n),
              1e3 * tser.bbox, 1e3 * tser.insert, 1e3 * tser.moments, 1e3 * tpar.bbox, 1e3 * tpar.insert, 1e3 * tpar.moments);
  return mx < 1e-10 ? 0 : 2;
}

int main(int argc, char** argv) {
  try {
    if (argc < 2) { std::fprintf(stderr, "usage: nbody <run|kepler|bench> [--config f] [--key val]...\n"); return 1; }
    std::string mode = argv[1]; Config c = parse(argc, argv);
    if (mode == "run") return run_mode(c);
    if (mode == "kepler") return kepler_mode(c);
    if (mode == "bhtest") return bhtest_mode(c);
    if (mode == "bench") return bench_mode(c);
    if (mode == "bhscale") return bhscale_mode(c);
    if (mode == "bhcheck") return bhcheck_mode(c);
    if (mode == "block") return block_mode(c);
    if (mode == "kernels") return kernels_mode(c);
    if (mode == "precision") return precision_mode(c);
    std::fprintf(stderr, "unknown mode %s\n", mode.c_str()); return 1;
  } catch (std::exception& e) { std::fprintf(stderr, "error: %s\n", e.what()); return 1; }
}
