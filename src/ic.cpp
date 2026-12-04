#include <algorithm>
#include <cmath>
#include <numeric>

#include "nbody.hpp"

namespace {
using Rng = std::mt19937_64;
const double PI = 3.14159265358979323846;

// Inverse CDF of exponential-disk radius, p(R) ~ R exp(-R/Rd), truncated at Rmax.
double sample_radius(double u, double rd, double rmax) {
  auto F = [](double x) { return 1.0 - (1.0 + x) * std::exp(-x); };
  double target = u * F(rmax / rd), lo = 0, hi = rmax / rd;
  for (int k = 0; k < 60; ++k) { double mid = 0.5 * (lo + hi); (F(mid) < target ? lo : hi) = mid; }
  return 0.5 * (lo + hi) * rd;
}

struct Gal { double M, bf, hf, ha, rd, rmax, zd, sig, incl, omega; };

// Fills particles [k0, k0+np): 1 central "bulge" point mass, nd disk particles, nh halo particles.
// Disk and halo particles have (approximately) equal mass.
void add_galaxy(System& s, size_t k0, size_t np, const Gal& g, int id, Rng& rng,
                const double cp[3], const double cv[3]) {
  std::uniform_real_distribution<double> U(1e-9, 1.0 - 1e-9);
  std::normal_distribution<double> N01(0.0, 1.0);
  const size_t nh = g.hf > 0 ? (size_t)std::llround((np - 1) * g.hf / (1 - g.bf)) : 0;
  const size_t nd = np - 1 - nh;
  const double mc = g.M * g.bf, mdisk = g.M * (1 - g.bf - g.hf), mhalo = g.M * g.hf;
  const double md = mdisk / nd, mh = nh ? mhalo / nh : 0;
  const double umax = 0.8;  // halo truncated at 80 % of the untruncated Plummer mass (r ~ 2.5 a)
  const double rtrunc = g.ha / std::sqrt(std::pow(umax, -2.0 / 3) - 1);
  auto Fdisk = [&](double R) { double x = std::min(R, g.rmax) / g.rd; double xm = g.rmax / g.rd;
    return (1 - (1 + x) * std::exp(-x)) / (1 - (1 + xm) * std::exp(-xm)); };
  auto Mhalo_enc = [&](double r) { return r >= rtrunc ? mhalo : mhalo * (r * r * r / std::pow(r * r + g.ha * g.ha, 1.5)) / umax; };
  // total enclosed mass (disk treated as spherical for this purpose): used for disk v_c and halo Jeans dispersion
  auto Menc = [&](double r) { return mc + mdisk * Fdisk(r) + Mhalo_enc(r); };

  std::vector<double> R(nd), phi(nd), zz(nd);
  for (size_t i = 0; i < nd; ++i) {
    R[i] = sample_radius(U(rng), g.rd, g.rmax);
    phi[i] = 2 * PI * U(rng);
    zz[i] = 0.5 * g.zd * std::log(U(rng) / (1 - U(rng)));  // vertical density ~ sech^2(z/zd)
  }
  double ci = std::cos(g.incl * PI / 180), si = std::sin(g.incl * PI / 180);
  double co = std::cos(g.omega * PI / 180), so = std::sin(g.omega * PI / 180);
  auto rot = [&](double& x, double& y, double& z) {  // Rz(omega) * Rx(incl)
    double y1 = ci * y - si * z, z1 = si * y + ci * z;
    double x2 = co * x - so * y1, y2 = so * x + co * y1;
    x = x2; y = y2; z = z1;
  };
  auto put = [&](size_t k, int comp, double m, double x, double y, double z, double vx, double vy, double vz) {
    rot(x, y, z); rot(vx, vy, vz);
    s.m[k] = m; s.gal[k] = id; s.comp[k] = comp;
    s.x[k] = x + cp[0]; s.y[k] = y + cp[1]; s.z[k] = z + cp[2];
    s.vx[k] = vx + cv[0]; s.vy[k] = vy + cv[1]; s.vz[k] = vz + cv[2];
  };
  put(k0, 0, mc, 0, 0, 0, 0, 0, 0);
  const double e2 = s.eps * s.eps;
  for (size_t i = 0; i < nd; ++i) {
    double r2 = R[i] * R[i];
    double vc = std::sqrt(s.G * Menc(R[i]) * r2 / std::pow(r2 + e2, 1.5));
    double sg = g.sig * vc;
    double vR = sg * N01(rng), vt = vc + sg * N01(rng), vz = sg * N01(rng);
    double c = std::cos(phi[i]), sn = std::sin(phi[i]);
    put(k0 + 1 + i, 1, md, R[i] * c, R[i] * sn, zz[i], vR * c - vt * sn, vR * sn + vt * c, vz);
  }
  if (nh) {
    // Isotropic Jeans dispersion: sigma^2(r) = (1/rho) int_r^rtrunc rho G M(<r')/r'^2 dr', Plummer rho ~ (1+r^2/a^2)^(-5/2).
    const int K = 600; const double rmin = 0.02;
    std::vector<double> rg(K), sg2(K, 0.0);
    for (int k = 0; k < K; ++k) rg[k] = rmin * std::pow(rtrunc / rmin, (double)k / (K - 1));
    auto rho = [&](double r) { return std::pow(1 + r * r / (g.ha * g.ha), -2.5); };
    double acc = 0;
    for (int k = K - 2; k >= 0; --k) {  // integrate inward with trapezoid rule
      double f0 = rho(rg[k]) * s.G * Menc(rg[k]) / (rg[k] * rg[k]), f1 = rho(rg[k + 1]) * s.G * Menc(rg[k + 1]) / (rg[k + 1] * rg[k + 1]);
      acc += 0.5 * (f0 + f1) * (rg[k + 1] - rg[k]);
      sg2[k] = acc / rho(rg[k]);
    }
    for (size_t i = 0; i < nh; ++i) {
      double u = umax * U(rng);
      double r = g.ha / std::sqrt(std::pow(u, -2.0 / 3) - 1);
      r = std::max(r, rmin);
      double z = 2 * U(rng) - 1, ph = 2 * PI * U(rng), q = std::sqrt(1 - z * z);
      int k = (int)std::lround((K - 1) * std::log(r / rmin) / std::log(rtrunc / rmin)); k = std::clamp(k, 0, K - 1);
      double sgm = std::sqrt(std::max(sg2[k], 0.0));
      put(k0 + 1 + nd + i, 2, mh, r * q * std::cos(ph), r * q * std::sin(ph), r * z, sgm * N01(rng), sgm * N01(rng), sgm * N01(rng));
    }
  }
}
}  // namespace

static void recentre(System& s) {  // shift to the exact centre-of-mass frame (zero net momentum)
  double M = 0, c[3] = {0, 0, 0}, v[3] = {0, 0, 0};
  for (size_t i = 0; i < s.n; ++i) {
    M += s.m[i]; c[0] += s.m[i] * s.x[i]; c[1] += s.m[i] * s.y[i]; c[2] += s.m[i] * s.z[i];
    v[0] += s.m[i] * s.vx[i]; v[1] += s.m[i] * s.vy[i]; v[2] += s.m[i] * s.vz[i];
  }
  for (size_t i = 0; i < s.n; ++i) {
    s.x[i] -= c[0] / M; s.y[i] -= c[1] / M; s.z[i] -= c[2] / M;
    s.vx[i] -= v[0] / M; s.vy[i] -= v[1] / M; s.vz[i] -= v[2] / M;
  }
}

void make_merger(System& s, const MergerParams& p) {
  Rng rng(p.seed);
  s.resize(p.n);
  double M1 = 1.0, M2 = p.mass_ratio;
  Gal g1{M1, p.bulge_frac, p.halo_frac, p.halo_a * p.rd, p.rd, p.rmax, p.zd, p.sigma_frac, p.incl1, p.omega1};
  Gal g2{M2, p.bulge_frac, p.halo_frac, p.halo_a * p.rd * std::sqrt(M2), p.rd * std::sqrt(M2), p.rmax * std::sqrt(M2), p.zd, p.sigma_frac, p.incl2, p.omega2};
  const double zero[3] = {0, 0, 0};
  if (p.isolated) {
    add_galaxy(s, 0, p.n, g1, 0, rng, zero, zero);
    recentre(s);
    return;
  }
  size_t n1 = (size_t)std::llround(p.n * M1 / (M1 + M2)), n2 = p.n - n1;
  // Parabolic relative orbit (E=0) with pericentre rp, starting at separation d0.
  double Mt = M1 + M2, v2 = 2 * s.G * Mt / p.d0;
  double h = std::sqrt(2 * s.G * Mt * p.rp), vt = h / p.d0, vr = std::sqrt(v2 - vt * vt);
  double rel_p[3] = {p.d0, 0, 0}, rel_v[3] = {-vr, vt, 0};
  double c1[3], v1[3], c2[3], v2_[3];
  for (int k = 0; k < 3; ++k) {
    c1[k] = M2 / Mt * rel_p[k];  v1[k] = M2 / Mt * rel_v[k];
    c2[k] = -M1 / Mt * rel_p[k]; v2_[k] = -M1 / Mt * rel_v[k];
  }
  add_galaxy(s, 0, n1, g1, 0, rng, c1, v1);
  add_galaxy(s, n1, n2, g2, 1, rng, c2, v2_);
  recentre(s);
}

double make_kepler(System& s, double m1, double m2, double a, double e) {
  s.resize(2);
  s.eps = 0.0;
  s.m[0] = m1; s.m[1] = m2; s.gal[1] = 1; s.comp[0] = s.comp[1] = 0;
  double Mt = m1 + m2, r = a * (1 + e), v = std::sqrt(s.G * Mt * (1 - e) / (a * (1 + e)));
  s.x[0] = m2 / Mt * r;  s.vy[0] = m2 / Mt * v;
  s.x[1] = -m1 / Mt * r; s.vy[1] = -m1 / Mt * v;
  return 2 * PI * std::sqrt(a * a * a / (s.G * Mt));
}
