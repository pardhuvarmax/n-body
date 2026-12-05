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

void make_plummer(System& s, const PlummerParams& p) {
  Rng rng(p.seed);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  const size_t off = p.ms > 0 ? 1 : 0;
  s.resize(p.n + off);
  const double mp = p.M / p.n;
  // Hernquist isotropic DF (Hernquist 1990, eq. 17): f(q) ~ (1-q^2)^(-5/2) [3 asin q + q sqrt(1-q^2) (1-2q^2) (8q^4-8q^2-3)], q = sqrt(-E a / GM)
  auto fH = [](double q) { double w = 1 - q * q; return std::pow(w, -2.5) * (3 * std::asin(q) + q * std::sqrt(w) * (1 - 2 * q * q) * (8 * q * q * q * q - 8 * q * q - 3)); };
  for (size_t i = 0; i < p.n; ++i) {
    const size_t k = off + i;
    double u = p.umax * (1e-12 + U(rng)), r, ve, v;
    if (p.model == 2) { double su = std::sqrt(u); r = p.a * su / (1 - su); ve = std::sqrt(2 * s.G * p.M / (r + p.a)); }
    else { r = p.a / std::sqrt(std::pow(u, -2.0 / 3) - 1.0); ve = std::sqrt(2 * s.G * p.M / std::sqrt(r * r + p.a * p.a)); }
    if (p.model == 0) {
      double q, g;
      do { q = U(rng); g = 0.1 * U(rng); } while (g > q * q * std::pow(1 - q * q, 3.5));  // g(q)=q^2(1-q^2)^{7/2} <= 0.0921
      v = q * ve;
    } else if (p.model == 1) {  // Gaussian, sigma^2 = GM / (6 sqrt(r^2+a^2)) (exact isotropic Jeans solution for the Plummer sphere)
      std::normal_distribution<double> N01(0.0, 1.0); double sg = std::sqrt(s.G * p.M / (6 * std::sqrt(r * r + p.a * p.a)));
      v = std::sqrt(std::pow(sg * N01(rng), 2) + std::pow(sg * N01(rng), 2) + std::pow(sg * N01(rng), 2));
    } else {  // Hernquist: rejection on v^2 f(q(v)) with a per-radius maximum found on a fine non-uniform grid
      const double psi = s.G * p.M / (r + p.a), qmax2 = psi * p.a / (s.G * p.M); double gmax = 0; const int NG = 400;
      auto gv = [&](double x) { double vv = x * ve, q2 = (psi - 0.5 * vv * vv) * p.a / (s.G * p.M); if (q2 <= 0) return 0.0; if (q2 >= 1) q2 = 1 - 1e-12; return vv * vv * fH(std::sqrt(q2)); };
      for (int j = 1; j < NG; ++j) { double x = (double)j / NG; x = x * x; gmax = std::max(gmax, gv(x)); }
      gmax *= 1.2; double x; do { x = U(rng); } while (U(rng) * gmax > gv(x)); v = x * ve; (void)qmax2;
    }
    double c = 2 * U(rng) - 1, ph = 2 * PI * U(rng), q3 = std::sqrt(1 - c * c);
    double c2 = 2 * U(rng) - 1, ph2 = 2 * PI * U(rng), q32 = std::sqrt(1 - c2 * c2);
    s.m[k] = mp; s.gal[k] = 0; s.comp[k] = 2;
    s.x[k] = r * q3 * std::cos(ph); s.y[k] = r * q3 * std::sin(ph); s.z[k] = r * c;
    s.vx[k] = v * q32 * std::cos(ph2); s.vy[k] = v * q32 * std::sin(ph2); s.vz[k] = v * c2;
  }
  if (off) {
    double Menc = p.M * std::pow(p.r0, 3) / std::pow(p.r0 * p.r0 + p.a * p.a, 1.5);
    s.m[0] = p.ms; s.gal[0] = 1; s.comp[0] = 0;
    s.x[0] = p.r0; s.vy[0] = std::sqrt(s.G * Menc / p.r0);
  }
  recentre(s);
}
