#include <cmath>
#include <omp.h>

#include "nbody.hpp"

void System::resize(size_t N) {
  n = N;
  for (auto* v : {&x, &y, &z, &vx, &vy, &vz, &m, &ax, &ay, &az}) v->assign(N, 0.0);
  gal.assign(N, 0);
  comp.assign(N, 0);
}

// Acceleration on particle i from all j != i (Plummer-softened Newtonian gravity).
// noinline: serial and OpenMP paths must run the exact same compiled inner loop (fair baseline).
__attribute__((noinline)) static void accel_one(const System& s, size_t i, double& ox, double& oy, double& oz) {
  const double* __restrict X = (const double*)__builtin_assume_aligned(s.x.data(), 64);
  const double* __restrict Y = (const double*)__builtin_assume_aligned(s.y.data(), 64);
  const double* __restrict Z = (const double*)__builtin_assume_aligned(s.z.data(), 64);
  const double* __restrict M = (const double*)__builtin_assume_aligned(s.m.data(), 64);
  const double xi = X[i], yi = Y[i], zi = Z[i], e2 = s.eps * s.eps;
  double sx = 0, sy = 0, sz = 0;
  auto range = [&](size_t a, size_t b) {
#pragma omp simd reduction(+ : sx, sy, sz)
    for (size_t j = a; j < b; ++j) {
      double dx = X[j] - xi, dy = Y[j] - yi, dz = Z[j] - zi;
      double r2 = dx * dx + dy * dy + dz * dz + e2;
      double inv = 1.0 / std::sqrt(r2);
      double f = M[j] * inv * inv * inv;
      sx += f * dx; sy += f * dy; sz += f * dz;
    }
  };
  range(0, i);
  range(i + 1, s.n);
  ox = s.G * sx; oy = s.G * sy; oz = s.G * sz;
}

void accel_seq(System& s) {
  for (size_t i = 0; i < s.n; ++i) accel_one(s, i, s.ax[i], s.ay[i], s.az[i]);
}

void accel_omp(System& s) {
// dynamic chunks balance load across this CPU's mixed P/E cores; per-i summation order is unchanged.
#pragma omp parallel for schedule(dynamic, 16)
  for (long i = 0; i < (long)s.n; ++i) accel_one(s, i, s.ax[i], s.ay[i], s.az[i]);
}

void accel_subset(System& s, const std::vector<int>& idx) {
#pragma omp parallel for schedule(dynamic, 4)
  for (long k = 0; k < (long)idx.size(); ++k) { size_t i = idx[k]; accel_one(s, i, s.ax[i], s.ay[i], s.az[i]); }
}

void accel(System& s, Method m) {
  if (m == Method::Seq) accel_seq(s); else if (m == Method::Omp) accel_omp(s); else accel_bh(s);
}

void step_kdk(System& s, double dt, Method m) {
  const double h = 0.5 * dt;
  for (size_t i = 0; i < s.n; ++i) {
    s.vx[i] += h * s.ax[i]; s.vy[i] += h * s.ay[i]; s.vz[i] += h * s.az[i];
    s.x[i] += dt * s.vx[i]; s.y[i] += dt * s.vy[i]; s.z[i] += dt * s.vz[i];
  }
  accel(s, m);
  for (size_t i = 0; i < s.n; ++i) {
    s.vx[i] += h * s.ax[i]; s.vy[i] += h * s.ay[i]; s.vz[i] += h * s.az[i];
  }
}

Diag diagnostics(const System& s) {
  Diag d{};
  double M = 0;
  for (size_t i = 0; i < s.n; ++i) {
    double m = s.m[i];
    d.ke += 0.5 * m * (s.vx[i] * s.vx[i] + s.vy[i] * s.vy[i] + s.vz[i] * s.vz[i]);
    d.px += m * s.vx[i]; d.py += m * s.vy[i]; d.pz += m * s.vz[i];
    d.lx += m * (s.y[i] * s.vz[i] - s.z[i] * s.vy[i]);
    d.ly += m * (s.z[i] * s.vx[i] - s.x[i] * s.vz[i]);
    d.lz += m * (s.x[i] * s.vy[i] - s.y[i] * s.vx[i]);
    d.cx += m * s.x[i]; d.cy += m * s.y[i]; d.cz += m * s.z[i];
    M += m;
  }
  d.cx /= M; d.cy /= M; d.cz /= M;
  double pe = 0;
  const double e2 = s.eps * s.eps;
#pragma omp parallel for reduction(+ : pe) schedule(dynamic, 16)
  for (long i = 0; i < (long)s.n; ++i)
    for (size_t j = i + 1; j < s.n; ++j) {
      double dx = s.x[i] - s.x[j], dy = s.y[i] - s.y[j], dz = s.z[i] - s.z[j];
      pe -= s.G * s.m[i] * s.m[j] / std::sqrt(dx * dx + dy * dy + dz * dz + e2);
    }
  d.pe = pe;
  d.etot = d.ke + d.pe;
  return d;
}
