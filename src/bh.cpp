// Barnes-Hut octree (monopole), Plummer-softened, tree built serially, forces evaluated with OpenMP.
// Opening criterion: cell size s / distance-to-COM d < theta  -> use cell monopole.
#include <algorithm>
#include <cmath>
#include <omp.h>

#include "nbody.hpp"

namespace {
struct Node {
  double cx, cy, cz, half;  // geometric cell centre and half-width
  double m, wx, wy, wz;     // mass and mass-weighted position sums -> COM after finalisation
  int child[8];
  int parent, body;         // body >= 0: single-particle leaf; -2: aggregate leaf (depth cap); -1: internal/empty
  bool leaf;
};
const int MAXDEPTH = 48;
std::vector<Node> nodes;

int new_node(double cx, double cy, double cz, double half, int parent) {
  Node n{cx, cy, cz, half, 0, 0, 0, 0, {-1, -1, -1, -1, -1, -1, -1, -1}, parent, -1, true};
  nodes.push_back(n);
  return (int)nodes.size() - 1;
}
inline int octant(const Node& n, double x, double y, double z) { return (x > n.cx) | ((y > n.cy) << 1) | ((z > n.cz) << 2); }
int child_of(int ni, int oct) {
  if (nodes[ni].child[oct] < 0) {
    double h = nodes[ni].half * 0.5;
    int c = new_node(nodes[ni].cx + ((oct & 1) ? h : -h), nodes[ni].cy + ((oct & 2) ? h : -h), nodes[ni].cz + ((oct & 4) ? h : -h), h, ni);
    nodes[ni].child[oct] = c;
  }
  return nodes[ni].child[oct];
}
void set_leaf(const System& s, int ni, int p) {
  Node& n = nodes[ni];
  n.body = p; n.m = s.m[p]; n.wx = s.m[p] * s.x[p]; n.wy = s.m[p] * s.y[p]; n.wz = s.m[p] * s.z[p];
}
void insert(const System& s, int p) {
  int ni = 0, depth = 0;
  while (true) {
    Node& n = nodes[ni];
    if (n.leaf) {
      if (n.body == -1) { set_leaf(s, ni, p); return; }  // empty leaf
      if (depth >= MAXDEPTH || n.body == -2) {            // (near-)coincident points: aggregate
        n.body = -2; n.m += s.m[p]; n.wx += s.m[p] * s.x[p]; n.wy += s.m[p] * s.y[p]; n.wz += s.m[p] * s.z[p];
        return;
      }
      int old = n.body;  // split: push the resident particle one level down
      n.leaf = false; n.body = -1; n.m = n.wx = n.wy = n.wz = 0;
      int c = child_of(ni, octant(nodes[ni], s.x[old], s.y[old], s.z[old]));
      set_leaf(s, c, old);
    }
    ni = child_of(ni, octant(nodes[ni], s.x[p], s.y[p], s.z[p]));
    ++depth;
  }
}
}  // namespace

void accel_bh(System& s) {
  const size_t n = s.n;
  double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
  for (size_t i = 0; i < n; ++i) {
    lo[0] = std::min(lo[0], s.x[i]); hi[0] = std::max(hi[0], s.x[i]);
    lo[1] = std::min(lo[1], s.y[i]); hi[1] = std::max(hi[1], s.y[i]);
    lo[2] = std::min(lo[2], s.z[i]); hi[2] = std::max(hi[2], s.z[i]);
  }
  double half = 0.5 * std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]}) * 1.0001 + 1e-12;
  nodes.clear(); nodes.reserve(3 * n + 16);
  new_node(0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2]), half, -1);
  for (size_t i = 0; i < n; ++i) insert(s, (int)i);
  for (int i = (int)nodes.size() - 1; i > 0; --i) {  // children have larger indices than parents
    Node& c = nodes[i]; Node& p = nodes[c.parent];
    p.m += c.m; p.wx += c.wx; p.wy += c.wy; p.wz += c.wz;
  }
  for (auto& nd : nodes) if (nd.m > 0) { nd.wx /= nd.m; nd.wy /= nd.m; nd.wz /= nd.m; }  // now COM

  const double th2 = s.theta * s.theta, e2 = s.eps * s.eps, G = s.G;
  const Node* T = nodes.data();
#pragma omp parallel for schedule(dynamic, 16)
  for (long i = 0; i < (long)n; ++i) {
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
        double r2 = d2 + e2, inv = 1.0 / std::sqrt(r2), f = nd.m * inv * inv * inv;
        sx += f * dx; sy += f * dy; sz += f * dz;
      } else {
        for (int k = 0; k < 8; ++k) if (nd.child[k] >= 0) stack[sp++] = nd.child[k];
      }
    }
    s.ax[i] = G * sx; s.ay[i] = G * sy; s.az[i] = G * sz;
  }
}
