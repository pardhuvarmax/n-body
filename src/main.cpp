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
static double maxrss_mb() { rusage r; getrusage(RUSAGE_SELF, &r); return r.ru_maxrss / 1024.0; }

static MergerParams merger_params(const Config& c) {
  MergerParams p;
  p.n = c.i("n", 4000); p.mass_ratio = c.d("mass_ratio", p.mass_ratio); p.bulge_frac = c.d("bulge_frac", p.bulge_frac);
  p.halo_frac = c.d("halo_frac", p.halo_frac); p.halo_a = c.d("halo_a", p.halo_a);
  p.rd = c.d("rd", p.rd); p.rmax = c.d("rmax", p.rmax); p.zd = c.d("zd", p.zd); p.sigma_frac = c.d("sigma_frac", p.sigma_frac);
  p.rp = c.d("rp", p.rp); p.d0 = c.d("d0", p.d0);
  p.incl1 = c.d("incl1", p.incl1); p.incl2 = c.d("incl2", p.incl2); p.omega1 = c.d("omega1", p.omega1); p.omega2 = c.d("omega2", p.omega2);
  p.isolated = c.s("scenario", "merger") == "isolated";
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
  s.theta = c.d("theta", 0.5);
  int threads = (int)c.i("threads", 12);
  set_threads(omp ? threads : 1);
  const std::string out = c.s("out", "data/run");
  fs::create_directories(out);
  make_merger(s, mp);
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
      if (k % (diag_every * 10) == 0) std::printf("step %ld t=%.3f dE/|E0|=%.3e |p|=%.2e  (%.1fs)\n", k, k * dt, (d.etot - d0.etot) / std::fabs(d0.etot), std::sqrt(d.px*d.px + d.py*d.py + d.pz*d.pz), secs(t0, Clock::now()));
    }
    if (k % out_every == 0) {
      char name[64]; std::snprintf(name, sizeof name, "frame_%05ld.vtp", k / out_every);
      write_vtp(s, out + "/" + name);
      frames.emplace_back(k * dt, name);
    }
    if (k == steps) break;
    auto a = Clock::now();
    step_kdk(s, dt, meth);
    tforce += secs(a, Clock::now());
  }
  write_pvd(frames, out + "/series.pvd");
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
  const long steps = c.i("steps", 20); const int reps = (int)c.i("reps", 5);
  const double dt = c.d("dt", 0.005);
  std::ofstream csv(c.s("out", "output/benchmark.csv"));
  csv << "impl,threads,n,steps,dt,sim_time,total_s,ms_per_step,gpairs_per_s,speedup,efficiency,max_pos_diff_vs_seq,peak_rss_mb\n";
  for (double nd : ns) {
    MergerParams mp = merger_params(c); mp.n = (size_t)nd;
    System ref; ref.eps = c.d("eps", 0.05); make_merger(ref, mp);
    System seqfinal; double tseq = 0;
    auto run = [&](Method meth, int th, System& out) {
      std::vector<double> t;
      for (int r = 0; r < reps; ++r) {
        System s = ref; set_threads(th);
        accel(s, meth);
        auto a = Clock::now();
        for (long k = 0; k < steps; ++k) step_kdk(s, dt, meth);
        t.push_back(secs(a, Clock::now()));
        if (r == 0) out = s;
      }
      std::sort(t.begin(), t.end()); return t.front();  // min of reps (least noisy estimate on a shared machine)
    };
    auto emit = [&](const char* impl, int th, double t, double diff, double sp) {
      double pairs = (double)mp.n * (mp.n - 1) * steps;
      char b[512]; std::snprintf(b, sizeof b, "%s,%d,%zu,%ld,%g,%g,%.6f,%.4f,%.4f,%.3f,%.3f,%.3e,%.1f\n", impl, th, mp.n, steps, dt, steps * dt, t, 1e3 * t / steps, pairs / t / 1e9, sp, sp / th, diff, maxrss_mb());
      csv << b << std::flush; std::fputs(b, stdout);
    };
    tseq = run(Method::Seq, 1, seqfinal);
    emit("seq", 1, tseq, 0.0, 1.0);
    for (double th : ths) {
      System f; double t = run(Method::Omp, (int)th, f), diff = 0;
      for (size_t i = 0; i < f.n; ++i) diff = std::max({diff, std::fabs(f.x[i] - seqfinal.x[i]), std::fabs(f.y[i] - seqfinal.y[i]), std::fabs(f.z[i] - seqfinal.z[i])});
      emit("omp", (int)th, t, diff, tseq / t);
    }
  }
  return 0;
}

// Barnes-Hut accuracy/speed vs direct summation on the same initial conditions.
static int bhtest_mode(const Config& c) {
  const auto ns = list(c.s("ns", "4000,16000,64000")), thetas = list(c.s("thetas", "0.3,0.5,0.7,1.0"));
  const int th = (int)c.i("threads", 16); set_threads(th);
  std::ofstream csv(c.s("out", "output/barneshut.csv"));
  csv << "n,theta,threads,t_direct_ms,t_bh_ms,speedup_vs_direct,rms_rel_force_err,p99_rel_force_err,max_rel_force_err\n";
  auto best = [&](auto&& fn) { double b = 1e300; for (int r = 0; r < 3; ++r) { auto a = Clock::now(); fn(); b = std::min(b, secs(a, Clock::now())); } return b; };
  for (double nd : ns) {
    MergerParams mp = merger_params(c); mp.n = (size_t)nd;
    System s; s.eps = c.d("eps", 0.05); make_merger(s, mp);
    double td = best([&] { accel_omp(s); });
    std::vector<double> ax = s.ax, ay = s.ay, az = s.az;
    for (double theta : thetas) {
      s.theta = theta;
      double tb = best([&] { accel_bh(s); });
      std::vector<double> err(s.n);
      for (size_t i = 0; i < s.n; ++i)
        err[i] = std::sqrt((s.ax[i]-ax[i])*(s.ax[i]-ax[i]) + (s.ay[i]-ay[i])*(s.ay[i]-ay[i]) + (s.az[i]-az[i])*(s.az[i]-az[i])) / std::sqrt(ax[i]*ax[i] + ay[i]*ay[i] + az[i]*az[i]);
      double ms = 0; for (double e : err) ms += e * e;
      std::sort(err.begin(), err.end());
      char b[256]; std::snprintf(b, sizeof b, "%zu,%g,%d,%.3f,%.3f,%.2f,%.4e,%.4e,%.4e\n", s.n, theta, th, 1e3 * td, 1e3 * tb, td / tb, std::sqrt(ms / s.n), err[(size_t)(0.99 * s.n)], err.back());
      csv << b << std::flush; std::fputs(b, stdout);
    }
  }
  return 0;
}

int main(int argc, char** argv) {
  try {
    if (argc < 2) { std::fprintf(stderr, "usage: nbody <run|kepler|bench> [--config f] [--key val]...\n"); return 1; }
    std::string mode = argv[1]; Config c = parse(argc, argv);
    if (mode == "run") return run_mode(c);
    if (mode == "kepler") return kepler_mode(c);
    if (mode == "bhtest") return bhtest_mode(c);
    if (mode == "bench") return bench_mode(c);
    std::fprintf(stderr, "unknown mode %s\n", mode.c_str()); return 1;
  } catch (std::exception& e) { std::fprintf(stderr, "error: %s\n", e.what()); return 1; }
}
