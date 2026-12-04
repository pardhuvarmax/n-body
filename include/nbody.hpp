#pragma once
#include <cstddef>
#include <map>
#include <random>
#include <string>
#include <vector>

// Units: G = 1 (N-body units). Galaxy 1 has mass 1, disk scale length 1.
struct System {
  size_t n = 0;
  std::vector<double> x, y, z, vx, vy, vz, m, ax, ay, az;
  std::vector<int> gal;   // galaxy id per particle
  std::vector<int> comp;  // 0 = bulge point, 1 = disk, 2 = halo
  double eps = 0.05, G = 1.0;
  double theta = 0.5;     // Barnes-Hut opening angle
  void resize(size_t N);
};

struct Diag {
  double ke, pe, etot;
  double px, py, pz;  // total linear momentum
  double lx, ly, lz;  // total angular momentum
  double cx, cy, cz;  // centre of mass
};

enum class Method { Seq, Omp, BH };  // direct serial, direct OpenMP, Barnes-Hut (OpenMP traversal)
void accel(System& s, Method m);
void accel_bh(System& s);
// Force kernels (identical arithmetic; one serial, one OpenMP over i).
void accel_seq(System& s);
void accel_omp(System& s);
// One kick-drift-kick leapfrog step (acceleration must be valid on entry).
void step_kdk(System& s, double dt, Method m);
Diag diagnostics(const System& s);

struct MergerParams {
  size_t n = 4000;
  double mass_ratio = 0.6;  // M2/M1
  double bulge_frac = 0.3;  // central (bulge) particle mass fraction
  double halo_frac = 0.0;   // live Plummer halo, fraction of galaxy mass (0 = none)
  double halo_a = 3.0;      // halo Plummer scale length (in units of Rd)
  double rd = 1.0, rmax = 4.0, zd = 0.05, sigma_frac = 0.2;
  double rp = 3.0, d0 = 14.0;  // parabolic orbit: pericentre, start separation
  double incl1 = 30, incl2 = -60, omega1 = 0, omega2 = 45;  // degrees
  bool isolated = false;  // only galaxy 1, at rest
  unsigned long long seed = 12345;
};
void make_merger(System& s, const MergerParams& p);
// Two-body Kepler orbit, COM frame, starting at apocentre. Returns period.
double make_kepler(System& s, double m1, double m2, double a, double e);

void write_vtp(const System& s, const std::string& path);
void write_pvd(const std::vector<std::pair<double, std::string>>& frames, const std::string& path);

struct Config {
  std::map<std::string, std::string> kv;
  double d(const std::string& k, double def) const;
  long long i(const std::string& k, long long def) const;
  std::string s(const std::string& k, const std::string& def) const;
};
