// Memory-layout / precision study of the direct force kernel + machine peak (FMA, triad) for a roofline.
// Convention: 20 floating-point operations per pair interaction (sqrt and division counted as one each).
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>

#include "nbody.hpp"

using Clock = std::chrono::steady_clock;
static double secs(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); }
static double med(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; }

template <class T> using avec = std::vector<T, AlignedAlloc<T>>;
struct P4 { double x, y, z, m; };

// ---- kernels: acceleration on every particle, parallel over i (dynamic,16) -----------------------------------------
static void k_soa_double(const System& s, double* ax, double* ay, double* az) {
  const double* X = s.x.data(); const double* Y = s.y.data(); const double* Z = s.z.data(); const double* M = s.m.data(); const long n = s.n; const double e2 = s.eps * s.eps;
#pragma omp parallel for schedule(dynamic, 16)
  for (long i = 0; i < n; ++i) {
    double sx = 0, sy = 0, sz = 0; const double xi = X[i], yi = Y[i], zi = Z[i];
#pragma omp simd reduction(+ : sx, sy, sz)
    for (long j = 0; j < n; ++j) {
      double dx = X[j] - xi, dy = Y[j] - yi, dz = Z[j] - zi, r2 = dx * dx + dy * dy + dz * dz + e2, inv = 1.0 / std::sqrt(r2), f = M[j] * inv * inv * inv;
      sx += f * dx; sy += f * dy; sz += f * dz;  // j == i contributes exactly 0 (dx=dy=dz=0)
    }
    ax[i] = sx; ay[i] = sy; az[i] = sz;
  }
}
static void k_aos_double(const avec<P4>& p, long n, double e2, double* ax, double* ay, double* az) {
  const P4* Q = p.data();
#pragma omp parallel for schedule(dynamic, 16)
  for (long i = 0; i < n; ++i) {
    double sx = 0, sy = 0, sz = 0; const double xi = Q[i].x, yi = Q[i].y, zi = Q[i].z;
#pragma omp simd reduction(+ : sx, sy, sz)
    for (long j = 0; j < n; ++j) {
      double dx = Q[j].x - xi, dy = Q[j].y - yi, dz = Q[j].z - zi, r2 = dx * dx + dy * dy + dz * dz + e2, inv = 1.0 / std::sqrt(r2), f = Q[j].m * inv * inv * inv;
      sx += f * dx; sy += f * dy; sz += f * dz;
    }
    ax[i] = sx; ay[i] = sy; az[i] = sz;
  }
}
static void k_soa_float(const avec<float>& X, const avec<float>& Y, const avec<float>& Z, const avec<float>& M, long n, float e2, double* ax, double* ay, double* az) {
  const float* x = X.data(); const float* y = Y.data(); const float* z = Z.data(); const float* m = M.data();
#pragma omp parallel for schedule(dynamic, 16)
  for (long i = 0; i < n; ++i) {
    float sx = 0, sy = 0, sz = 0; const float xi = x[i], yi = y[i], zi = z[i];
#pragma omp simd reduction(+ : sx, sy, sz)
    for (long j = 0; j < n; ++j) {
      float dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi, r2 = dx * dx + dy * dy + dz * dz + e2, inv = 1.0f / std::sqrt(r2), f = m[j] * inv * inv * inv;
      sx += f * dx; sy += f * dy; sz += f * dz;
    }
    ax[i] = sx; ay[i] = sy; az[i] = sz;
  }
}
// mixed: float arithmetic in blocks of 128 sources, block sums accumulated in double (limits float round-off growth)
static void k_soa_mixed(const avec<float>& X, const avec<float>& Y, const avec<float>& Z, const avec<float>& M, long n, float e2, double* ax, double* ay, double* az) {
  const float* x = X.data(); const float* y = Y.data(); const float* z = Z.data(); const float* m = M.data();
#pragma omp parallel for schedule(dynamic, 16)
  for (long i = 0; i < n; ++i) {
    double Sx = 0, Sy = 0, Sz = 0; const float xi = x[i], yi = y[i], zi = z[i];
    for (long b = 0; b < n; b += 128) {
      float sx = 0, sy = 0, sz = 0; const long e = std::min(n, b + 128);
#pragma omp simd reduction(+ : sx, sy, sz)
      for (long j = b; j < e; ++j) {
        float dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi, r2 = dx * dx + dy * dy + dz * dz + e2, inv = 1.0f / std::sqrt(r2), f = m[j] * inv * inv * inv;
        sx += f * dx; sy += f * dy; sz += f * dz;
      }
      Sx += sx; Sy += sy; Sz += sz;
    }
    ax[i] = Sx; ay[i] = Sy; az[i] = Sz;
  }
}

// ---- machine peaks ------------------------------------------------------------------------------------------------
typedef double v4d __attribute__((vector_size(32)));
typedef float v8f __attribute__((vector_size(32)));
template <class V, int LANES> static double fma_peak_gflops(long iters) {  // all threads run the same dependent-free FMA streams
  double flops = 0; const double t0 = omp_get_wtime();
#pragma omp parallel reduction(+ : flops)
  {
    V a[12], b, c; for (int k = 0; k < 12; ++k) for (int l = 0; l < LANES; ++l) a[k][l] = 1.0 + 1e-3 * (k + l);
    for (int l = 0; l < LANES; ++l) { b[l] = 1.0000001; c[l] = 1e-9; }
    for (long it = 0; it < iters; ++it)
      for (int k = 0; k < 12; ++k) a[k] = a[k] * b + c;
    V sum = a[0]; for (int k = 1; k < 12; ++k) sum += a[k];
    volatile double sink = sum[0]; (void)sink;
    flops += (double)iters * 12 * LANES * 2;
  }
  return flops / (omp_get_wtime() - t0) / 1e9;
}
static double triad_gbs(size_t n) {
  std::vector<double> a(n, 1.0), b(n, 2.0), c(n, 0.5); double best = 1e300;
  for (int r = 0; r < 4; ++r) {
    const double t0 = omp_get_wtime();
#pragma omp parallel for schedule(static)
    for (long i = 0; i < (long)n; ++i) a[i] = b[i] + 1.5 * c[i];
    best = std::min(best, omp_get_wtime() - t0);
  }
  volatile double sink = a[n / 2]; (void)sink;
  return 24.0 * n / best / 1e9;
}

int kernels_mode(const Config& c) {
  const int th = (int)c.i("threads", 1), reps = (int)c.i("reps", 9); omp_set_num_threads(th);
  const std::string out = c.s("out", "output/exp/kernels.csv");
  std::ofstream csv(out); csv << "kind,variant,n,threads,ms_median,ms_min,ms_max,gpairs_per_s,gflops,rms_rel_force_err_vs_double,bytes_per_pair_from_L2_or_DRAM\n";
  auto line = [&](const char* kind, const char* var, long n, double a, double b, double cc, double pairs, double err) {
    char buf[400]; std::snprintf(buf, sizeof buf, "%s,%s,%ld,%d,%.4f,%.4f,%.4f,%.4f,%.3f,%.3e,\n", kind, var, n, th, a, b, cc, pairs, 20 * pairs, err); csv << buf << std::flush; std::fputs(buf, stdout); };
  // peaks first (also warms the cores)
  { double p64 = fma_peak_gflops<v4d, 4>(c.i("fma_iters", 40000000)), p32 = fma_peak_gflops<v8f, 8>(c.i("fma_iters", 40000000)), bw = triad_gbs(1ul << 26);
    p64 = fma_peak_gflops<v4d, 4>(c.i("fma_iters", 40000000)); p32 = fma_peak_gflops<v8f, 8>(c.i("fma_iters", 40000000));
    char buf[300]; std::snprintf(buf, sizeof buf, "peak,fp64_fma_gflops,0,%d,%.2f,%.2f,%.2f,0,%.2f,0,\npeak,fp32_fma_gflops,0,%d,%.2f,%.2f,%.2f,0,%.2f,0,\npeak,triad_GBs,0,%d,%.2f,%.2f,%.2f,0,0,0,\n", th, p64, p64, p64, p64, th, p32, p32, p32, p32, th, bw, bw, bw);
    csv << buf; std::fputs(buf, stdout); }
  for (double nd : std::vector<double>{4000, 16000}) {
    MergerParams mp; mp.n = (size_t)nd; System s; s.eps = c.d("eps", 0.05); make_merger(s, mp); const long n = (long)s.n; const double e2 = s.eps * s.eps;
    avec<P4> aos(n); avec<float> fx(n), fy(n), fz(n), fm(n);
    for (long i = 0; i < n; ++i) { aos[i] = {s.x[i], s.y[i], s.z[i], s.m[i]}; fx[i] = (float)s.x[i]; fy[i] = (float)s.y[i]; fz[i] = (float)s.z[i]; fm[i] = (float)s.m[i]; }
    avec<double> rx(n), ry(n), rz(n), ox(n), oy(n), oz(n);
    auto run = [&](const char* name, auto&& fn, bool is_ref) {
      std::vector<double> t; const auto a0 = Clock::now(); do fn(); while (secs(a0, Clock::now()) < c.d("warmup_s", 1.0));
      for (int r = 0; r < reps; ++r) { auto a = Clock::now(); fn(); t.push_back(secs(a, Clock::now())); }
      double err = 0;
      if (is_ref) { rx = ox; ry = oy; rz = oz; }
      else { double ms = 0; for (long i = 0; i < n; ++i) { double d = std::sqrt((ox[i]-rx[i])*(ox[i]-rx[i]) + (oy[i]-ry[i])*(oy[i]-ry[i]) + (oz[i]-rz[i])*(oz[i]-rz[i])) / std::sqrt(rx[i]*rx[i] + ry[i]*ry[i] + rz[i]*rz[i]); ms += d * d; } err = std::sqrt(ms / n); }
      double m = med(t); line("kernel", name, n, 1e3 * m, 1e3 * *std::min_element(t.begin(), t.end()), 1e3 * *std::max_element(t.begin(), t.end()), (double)n * n / m / 1e9, err);
    };
    run("SoA_double", [&] { k_soa_double(s, ox.data(), oy.data(), oz.data()); }, true);
    run("AoS_double", [&] { k_aos_double(aos, n, e2, ox.data(), oy.data(), oz.data()); }, false);
    run("SoA_float", [&] { k_soa_float(fx, fy, fz, fm, n, (float)e2, ox.data(), oy.data(), oz.data()); }, false);
    run("SoA_mixed_float_blocks_double_sum", [&] { k_soa_mixed(fx, fy, fz, fm, n, (float)e2, ox.data(), oy.data(), oz.data()); }, false);
  }
  return 0;
}
