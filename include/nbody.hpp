#pragma once
#include <cstddef>
#include <map>
#include <random>
#include <string>
#include <cstdlib>
#include <new>
#include <vector>

// 64-byte aligned allocator (cache-line / SIMD-friendly arrays). Note: it did NOT remove the run-to-run timing variation we
// saw, which turned out to be CPU clock-state switching under the laptop's power profile (see docs/report, Lessons learned).
template <class T, std::size_t A = 64>
struct AlignedAlloc {
  using value_type = T;
  template <class U> struct rebind { using other = AlignedAlloc<U, A>; };
  AlignedAlloc() = default;
  template <class U> AlignedAlloc(const AlignedAlloc<U, A>&) {}
  T* allocate(std::size_t n) { std::size_t b = (n * sizeof(T) + A - 1) / A * A; void* p = std::aligned_alloc(A, b ? b : A); if (!p) throw std::bad_alloc(); return static_cast<T*>(p); }
  void deallocate(T* p, std::size_t) { std::free(p); }
  template <class U> bool operator==(const AlignedAlloc<U, A>&) const { return true; }
  template <class U> bool operator!=(const AlignedAlloc<U, A>&) const { return false; }
};
using dvec = std::vector<double, AlignedAlloc<double>>;

// Units: G = 1 (N-body units). Galaxy 1 has mass 1, disk scale length 1.
struct System {
  size_t n = 0;
  dvec x, y, z, vx, vy, vz, m, ax, ay, az;
  std::vector<int> gal;   // galaxy id per particle
  std::vector<int> comp;  // 0 = bulge point, 1 = disk, 2 = halo
  double eps = 0.05, G = 1.0;
  double theta = 0.5;     // Barnes-Hut opening angle
  bool quad = false;      // Barnes-Hut: add cell quadrupole moments to the monopole
  bool par_build = false; // Barnes-Hut: build the tree in parallel (independent subtrees below depth build_depth)
  bool walk_order = true;  // Barnes-Hut: evaluate targets in tree (depth-first) order for cache locality
  int build_depth = 3;    // top-level skeleton depth for the parallel build (8^depth cells)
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
// Wall-clock breakdown of the most recent accel_bh call (seconds).
struct BHTimes { double bbox = 0, insert = 0, moments = 0, traverse = 0, order = 0; };
extern BHTimes bh_times;
// Force kernels (identical arithmetic; one serial, one OpenMP over i).
void accel_seq(System& s);
void accel_omp(System& s);
// Direct-sum acceleration only for the particles listed in `idx` (sources: all particles). Used by block timesteps.
void accel_subset(System& s, const std::vector<int>& idx);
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
  int halo_model = 0;     // halo velocities: 0 = Gaussian from the Jeans equation; 1 = Eddington inversion in the total (spherically averaged) potential
  bool isolated = false;  // only galaxy 1, at rest
  unsigned long long seed = 12345;
};
void make_merger(System& s, const MergerParams& p);
// Isotropic Plummer sphere (exact distribution function), G=1. If ms>0 a heavy "satellite" particle (index 0,
// galaxy id 1) is added on a circular orbit of radius r0 in the x-y plane (for the dynamical-friction test).
struct PlummerParams {
  size_t n = 4000;          // number of halo particles (equal mass M/n)
  double M = 1.0, a = 1.0;  // total mass and scale length
  double ms = 0.0, r0 = 0.6;
  double umax = 0.999;      // truncate at this enclosed-mass fraction
  int model = 0;            // 0: Plummer, exact distribution function; 1: Plummer, Gaussian velocities from the Jeans equation; 2: Hernquist, exact distribution function
  unsigned long long seed = 1;
};
void make_plummer(System& s, const PlummerParams& p);
// Two-body Kepler orbit, COM frame, starting at apocentre. Returns period.
double make_kepler(System& s, double m1, double m2, double a, double e);

void write_vtp(const System& s, const std::string& path);
void write_pvd(const std::vector<std::pair<double, std::string>>& frames, const std::string& path);

struct Config;
int kernels_mode(const Config& c);
int precision_mode(const Config& c);

struct Config {
  std::map<std::string, std::string> kv;
  double d(const std::string& k, double def) const;
  long long i(const std::string& k, long long def) const;
  std::string s(const std::string& k, const std::string& def) const;
};
