// Barnes-Hut octree (monopole, optional quadrupole), Plummer-softened.
// Opening criterion: cell size s / distance-to-COM d < theta  -> use cell multipoles.
// Tree build: serial insertion (default) or parallel (skeleton to depth D, independent subtrees built per thread, merged).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <omp.h>

#include "nbody.hpp"

namespace {
struct Node {
  double cx, cy, cz, half;  // geometric cell centre and half-width
  double m, wx, wy, wz;     // mass and mass-weighted position sums -> COM after finalisation
  double q[6];              // second moments sum m x_a x_b (xx,xy,xz,yy,yz,zz): about origin, then about the COM
  int child[8];
  int parent, body;         // body >= 0: single-particle leaf; -2: aggregate leaf (depth cap); -1: internal/empty
  bool leaf;
};
using NVec = std::vector<Node>;
const int MAXDEPTH = 48;
NVec nodes;

int new_node(NVec& v, double cx, double cy, double cz, double half, int parent) {
  Node n{cx, cy, cz, half, 0, 0, 0, 0, {0, 0, 0, 0, 0, 0}, {-1, -1, -1, -1, -1, -1, -1, -1}, parent, -1, true};
  v.push_back(n);
  return (int)v.size() - 1;
}
inline int octant(const Node& n, double x, double y, double z) { return (x > n.cx) | ((y > n.cy) << 1) | ((z > n.cz) << 2); }
int child_of(NVec& v, int ni, int oct) {
  if (v[ni].child[oct] < 0) {
    double h = v[ni].half * 0.5;
    int c = new_node(v, v[ni].cx + ((oct & 1) ? h : -h), v[ni].cy + ((oct & 2) ? h : -h), v[ni].cz + ((oct & 4) ? h : -h), h, ni);
    v[ni].child[oct] = c;
  }
  return v[ni].child[oct];
}
inline void add_q(Node& n, const System& s, int p) {
  const double m = s.m[p], x = s.x[p], y = s.y[p], z = s.z[p];
  n.q[0] += m * x * x; n.q[1] += m * x * y; n.q[2] += m * x * z; n.q[3] += m * y * y; n.q[4] += m * y * z; n.q[5] += m * z * z;
}
void set_leaf(NVec& v, const System& s, int ni, int p) {
  Node& n = v[ni];
  n.body = p; n.m = s.m[p]; n.wx = s.m[p] * s.x[p]; n.wy = s.m[p] * s.y[p]; n.wz = s.m[p] * s.z[p];
  add_q(n, s, p);
}
// Insert particle p starting from node `ni0` (at tree depth `depth0`).
void insert(NVec& v, const System& s, int p, int ni0 = 0, int depth0 = 0) {
  int ni = ni0, depth = depth0;
  while (true) {
    Node& n = v[ni];
    if (n.leaf) {
      if (n.body == -1) { set_leaf(v, s, ni, p); return; }  // empty leaf
      if (depth >= MAXDEPTH || n.body == -2) {              // (near-)coincident points: aggregate
        n.body = -2; n.m += s.m[p]; n.wx += s.m[p] * s.x[p]; n.wy += s.m[p] * s.y[p]; n.wz += s.m[p] * s.z[p]; add_q(n, s, p);
        return;
      }
      int old = n.body;  // split: push the resident particle one level down
      n.leaf = false; n.body = -1; n.m = n.wx = n.wy = n.wz = 0; for (double& q : n.q) q = 0;
      int c = child_of(v, ni, octant(v[ni], s.x[old], s.y[old], s.z[old]));
      set_leaf(v, s, c, old);
    }
    ni = child_of(v, ni, octant(v[ni], s.x[p], s.y[p], s.z[p]));
    ++depth;
  }
}
inline void accumulate(Node& p, const Node& c, bool quad) {
  p.m += c.m; p.wx += c.wx; p.wy += c.wy; p.wz += c.wz;
  if (quad) for (int k = 0; k < 6; ++k) p.q[k] += c.q[k];
}
inline void finalise(Node& nd, bool quad) {
  if (nd.m <= 0) return;
  nd.wx /= nd.m; nd.wy /= nd.m; nd.wz /= nd.m;  // now COM
  if (quad) {  // parallel-axis shift: second moments about the COM
    nd.q[0] -= nd.m * nd.wx * nd.wx; nd.q[1] -= nd.m * nd.wx * nd.wy; nd.q[2] -= nd.m * nd.wx * nd.wz;
    nd.q[3] -= nd.m * nd.wy * nd.wy; nd.q[4] -= nd.m * nd.wy * nd.wz; nd.q[5] -= nd.m * nd.wz * nd.wz;
  }
}

// Parallel build. Returns the time spent in the serial skeleton moment pass.
double build_parallel(const System& s, double cx, double cy, double cz, double half, bool quad, int D, double& t_insert_end) {
  const long n = (long)s.n;
  const size_t ncell = (size_t)1 << (3 * D);
  std::vector<uint32_t> key(n);
#pragma omp parallel for schedule(static)
  for (long i = 0; i < n; ++i) {  // same midpoint comparisons as octant()/child_of()
    double ccx = cx, ccy = cy, ccz = cz, h = half; uint32_t k = 0;
    for (int l = 0; l < D; ++l) {
      int o = (s.x[i] > ccx) | ((s.y[i] > ccy) << 1) | ((s.z[i] > ccz) << 2); k = (k << 3) | o; h *= 0.5;
      ccx += (o & 1) ? h : -h; ccy += (o & 2) ? h : -h; ccz += (o & 4) ? h : -h;
    }
    key[i] = k;
  }
  std::vector<long> start(ncell + 1, 0);
  for (long i = 0; i < n; ++i) ++start[key[i] + 1];
  for (size_t c = 0; c < ncell; ++c) start[c + 1] += start[c];
  std::vector<int> order(n); { std::vector<long> pos(start.begin(), start.end() - 1); for (long i = 0; i < n; ++i) order[pos[key[i]]++] = (int)i; }

  nodes.clear(); nodes.reserve(3 * n + 16 + 8 * ncell);
  new_node(nodes, cx, cy, cz, half, -1);
  std::vector<size_t> cells;  // non-empty top cells
  std::vector<int> cellnode;
  for (size_t c = 0; c < ncell; ++c) if (start[c + 1] > start[c]) {
    int ni = 0;
    for (int l = 0; l < D; ++l) { nodes[ni].leaf = false; ni = child_of(nodes, ni, (int)((c >> (3 * (D - 1 - l))) & 7)); }
    cells.push_back(c); cellnode.push_back(ni);
  }
  const size_t S = nodes.size(), nk = cells.size();
  std::vector<int> topidx(S, -1); for (size_t i = 0; i < nk; ++i) topidx[cellnode[i]] = (int)i;
  std::vector<size_t> idx(nk); std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return start[cells[a] + 1] - start[cells[a]] > start[cells[b] + 1] - start[cells[b]]; });  // big first
  std::vector<NVec> locs(nk); std::vector<Node> rawroot(nk);
#pragma omp parallel for schedule(dynamic, 1)
  for (long ii = 0; ii < (long)nk; ++ii) {
    const size_t k = idx[ii]; const Node& cn = nodes[cellnode[k]]; NVec& L = locs[k];
    const long a = start[cells[k]], b = start[cells[k] + 1];
    L.reserve(2 * (b - a) + 8); new_node(L, cn.cx, cn.cy, cn.cz, cn.half, -1);
    for (long j = a; j < b; ++j) insert(L, s, order[j], 0, D);
    for (int i = (int)L.size() - 1; i > 0; --i) accumulate(L[L[i].parent], L[i], quad);  // raw sums (children have larger indices)
    rawroot[k] = L[0];
    for (auto& nd : L) finalise(nd, quad);
  }
  std::vector<size_t> base(nk + 1); base[0] = S;
  for (size_t k = 0; k < nk; ++k) base[k + 1] = base[k] + locs[k].size() - 1;
  nodes.resize(base[nk]);
#pragma omp parallel for schedule(dynamic, 1)
  for (long k = 0; k < (long)nk; ++k) {
    NVec& L = locs[k]; const int cn = cellnode[k]; const int par = nodes[cn].parent;
    auto gi = [&](int j) { return j == 0 ? cn : (int)(base[k] + j - 1); };
    for (size_t j = 0; j < L.size(); ++j) {
      Node nd = L[j];
      for (int c = 0; c < 8; ++c) if (nd.child[c] >= 0) nd.child[c] = gi(nd.child[c]);
      nd.parent = j == 0 ? par : gi(nd.parent);
      nodes[gi((int)j)] = nd;
    }
  }
  t_insert_end = omp_get_wtime();
  for (int i = (int)S - 1; i > 0; --i) {  // serial skeleton moments (a few thousand nodes)
    Node& c = nodes[i];
    if (topidx[i] >= 0) accumulate(nodes[c.parent], rawroot[topidx[i]], quad); else accumulate(nodes[c.parent], c, quad);
  }
  for (size_t i = 0; i < S; ++i) if (topidx[i] < 0) finalise(nodes[i], quad);
  return 0;
}
}  // namespace

BHTimes bh_times;

void accel_bh(System& s) {
  const size_t n = s.n;
  const double t0 = omp_get_wtime();
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (size_t i = 0; i < n; ++i) {
    lo[0] = std::min(lo[0], s.x[i]); hi[0] = std::max(hi[0], s.x[i]);
    lo[1] = std::min(lo[1], s.y[i]); hi[1] = std::max(hi[1], s.y[i]);
    lo[2] = std::min(lo[2], s.z[i]); hi[2] = std::max(hi[2], s.z[i]);
  }
  double half = 0.5 * std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}) * 1.0001 + 1e-12;
  const double t1 = omp_get_wtime();
  const bool quad = s.quad;
  double t2, t3;
  if (s.par_build && n > 64) {
    build_parallel(s, 0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2]), half, quad, s.build_depth, t2);
    t3 = omp_get_wtime();
  } else {
    nodes.clear(); nodes.reserve(3 * n + 16);
    new_node(nodes, 0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2]), half, -1);
    for (size_t i = 0; i < n; ++i) insert(nodes, s, (int)i);
    t2 = omp_get_wtime();
    for (int i = (int)nodes.size() - 1; i > 0; --i) accumulate(nodes[nodes[i].parent], nodes[i], quad);  // children have larger indices than parents
    for (auto& nd : nodes) finalise(nd, quad);
    t3 = omp_get_wtime();
  }

  std::vector<int> ord;
  if (s.walk_order) {  // depth-first (Z-order) list of the particles; any particle not held in a single-particle leaf is appended
    ord.reserve(n); std::vector<char> seen(n, 0); std::vector<int> st; st.push_back(0);
    while (!st.empty()) {
      const Node& nd = nodes[st.back()]; st.pop_back();
      if (nd.leaf) { if (nd.body >= 0 && !seen[nd.body]) { seen[nd.body] = 1; ord.push_back(nd.body); } continue; }
      for (int k = 7; k >= 0; --k) if (nd.child[k] >= 0) st.push_back(nd.child[k]);
    }
    for (size_t i = 0; i < n; ++i) if (!seen[i]) ord.push_back((int)i);
  }
  const double t4 = omp_get_wtime();
  const double th2 = s.theta * s.theta, e2 = s.eps * s.eps, G = s.G;
  const Node* T = nodes.data();
  const int* ORD = ord.empty() ? nullptr : ord.data();
#pragma omp parallel for schedule(dynamic, 16)
  for (long ii = 0; ii < (long)n; ++ii) {
    const long i = ORD ? ORD[ii] : ii;
    const double xi = s.x[i], yi = s.y[i], zi = s.z[i];
    double sx = 0, sy = 0, sz = 0;
    int stack[8 * MAXDEPTH + 8], sp = 0;
    stack[sp++] = 0;
    while (sp) {
      const Node& nd = T[stack[--sp]];
      if (nd.m == 0) continue;
      if (nd.leaf && nd.body == i) continue;  // skip self
      double dx = nd.wx - xi, dy = nd.wy - yi, dz = nd.wz - zi, d2 = dx * dx + dy * dy + dz * dz;
      double size = 2 * nd.half;
      if (nd.leaf || size * size < th2 * d2) {
        double r2 = d2 + e2, inv = 1.0 / std::sqrt(r2), inv2 = inv * inv, f = nd.m * inv2 * inv;
        sx += f * dx; sy += f * dy; sz += f * dz;
        if (quad && !(nd.leaf && nd.body >= 0)) {  // quadrupole correction, d = x_i - COM = -(dx,dy,dz)
          const double ex = -dx, ey = -dy, ez = -dz;
          const double Sx = nd.q[0] * ex + nd.q[1] * ey + nd.q[2] * ez, Sy = nd.q[1] * ex + nd.q[3] * ey + nd.q[4] * ez,
                       Sz = nd.q[2] * ex + nd.q[4] * ey + nd.q[5] * ez;
          const double dSd = ex * Sx + ey * Sy + ez * Sz, tr = nd.q[0] + nd.q[3] + nd.q[5];
          const double i5 = inv2 * inv2 * inv, i7 = i5 * inv2;
          // a_q/G = (1/2)[(6 S d + 3 tr(S) d) r^-5 - 15 (d.S.d) d r^-7]   (monopole sums use the opposite sign of d)
          const double k1 = 3.0 * i5, k2 = 1.5 * tr * i5 - 7.5 * dSd * i7;
          sx += k1 * Sx + k2 * ex; sy += k1 * Sy + k2 * ey; sz += k1 * Sz + k2 * ez;
        }
      } else {
        for (int k = 0; k < 8; ++k) if (nd.child[k] >= 0) stack[sp++] = nd.child[k];
      }
    }
    s.ax[i] = G * sx; s.ay[i] = G * sy; s.az[i] = G * sz;
  }
  bh_times = {t1 - t0, t2 - t1, t3 - t2, omp_get_wtime() - t4, t4 - t3};
}
