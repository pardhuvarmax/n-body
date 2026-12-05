// GPU direct-summation kernel (Plummer-softened gravity, G=1), FP64 and FP32, shared-memory tiling.
// Same physics as src/solver.cpp: a_i = sum_j m_j (r_j - r_i) / (|r_j - r_i|^2 + eps^2)^{3/2}. 20 flop per pair (sqrt, div counted as one each).
// Usage: nbody_gpu [out.csv]. Prints device info, accuracy against a host double-precision reference, and timings.
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { std::fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e), __FILE__, __LINE__); std::exit(1); } } while (0)

template <typename T> __device__ __forceinline__ T inv_sqrt(T v);
template <> __device__ __forceinline__ double inv_sqrt<double>(double v) { return 1.0 / sqrt(v); }
template <> __device__ __forceinline__ float inv_sqrt<float>(float v) { return rsqrtf(v); }

template <typename T>
__global__ void accel_kernel(const T* __restrict__ x, const T* __restrict__ y, const T* __restrict__ z, const T* __restrict__ m,
                             T* __restrict__ ax, T* __restrict__ ay, T* __restrict__ az, int n, T e2) {
  extern __shared__ unsigned char smem_raw[];
  T* sx = reinterpret_cast<T*>(smem_raw); T* sy = sx + blockDim.x; T* sz = sy + blockDim.x; T* sm = sz + blockDim.x;
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  const T xi = i < n ? x[i] : T(0), yi = i < n ? y[i] : T(0), zi = i < n ? z[i] : T(0);
  T sax = 0, say = 0, saz = 0;
  for (int tile = 0; tile < n; tile += blockDim.x) {
    const int j = tile + threadIdx.x;
    if (j < n) { sx[threadIdx.x] = x[j]; sy[threadIdx.x] = y[j]; sz[threadIdx.x] = z[j]; sm[threadIdx.x] = m[j]; }
    else { sx[threadIdx.x] = 0; sy[threadIdx.x] = 0; sz[threadIdx.x] = 0; sm[threadIdx.x] = 0; }  // zero mass: no contribution
    __syncthreads();
#pragma unroll 8
    for (int k = 0; k < blockDim.x; ++k) {
      const T dx = sx[k] - xi, dy = sy[k] - yi, dz = sz[k] - zi;
      const T r2 = dx * dx + dy * dy + dz * dz + e2, inv = inv_sqrt<T>(r2), f = sm[k] * inv * inv * inv;  // j == i gives dx=dy=dz=0
      sax += f * dx; say += f * dy; saz += f * dz;
    }
    __syncthreads();
  }
  if (i < n) { ax[i] = sax; ay[i] = say; az[i] = saz; }
}

template <typename T> struct Dev {
  T *x, *y, *z, *m, *ax, *ay, *az; int n;
  void alloc(int N) { n = N; for (T** p : {&x, &y, &z, &m, &ax, &ay, &az}) CK(cudaMalloc((void**)p, sizeof(T) * N)); }
  void freeAll() { for (T* p : {x, y, z, m, ax, ay, az}) cudaFree(p); }
};

template <typename T>
static void run_once(Dev<T>& d, T e2, int block) {
  const int blocks = (d.n + block - 1) / block;
  accel_kernel<T><<<blocks, block, 4 * block * sizeof(T)>>>(d.x, d.y, d.z, d.m, d.ax, d.ay, d.az, d.n, e2);
}

// Plummer sphere (exact isotropic DF), G = M = a = 1, equal masses -- positions only matter for accuracy; cost does not depend on them.
static void plummer(int n, std::vector<double>& x, std::vector<double>& y, std::vector<double>& z, std::vector<double>& m) {
  std::mt19937_64 rng(1); std::uniform_real_distribution<double> U(0, 1); x.resize(n); y.resize(n); z.resize(n); m.assign(n, 1.0 / n);
  for (int i = 0; i < n; ++i) {
    double u = 0.999 * (1e-12 + U(rng)), r = 1.0 / std::sqrt(std::pow(u, -2.0 / 3) - 1.0), c = 2 * U(rng) - 1, ph = 2 * M_PI * U(rng), s = std::sqrt(1 - c * c);
    x[i] = r * s * std::cos(ph); y[i] = r * s * std::sin(ph); z[i] = r * c;
  }
}

static double median(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; }

template <typename T>
static void benchmark(const char* name, const std::vector<int>& ns, const std::vector<double>& X, const std::vector<double>& Y, const std::vector<double>& Z, const std::vector<double>& M,
                      double eps, int block, FILE* csv) {
  for (int n : ns) {
    Dev<T> d; d.alloc(n);
    std::vector<T> hx(X.begin(), X.begin() + n), hy(Y.begin(), Y.begin() + n), hz(Z.begin(), Z.begin() + n), hm(M.begin(), M.begin() + n);
    const double mscale = (double)X.size() / n;  // keep total mass 1 for every n
    for (auto& v : hm) v = (T)(v * mscale);
    CK(cudaMemcpy(d.x, hx.data(), sizeof(T) * n, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d.y, hy.data(), sizeof(T) * n, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d.z, hz.data(), sizeof(T) * n, cudaMemcpyHostToDevice)); CK(cudaMemcpy(d.m, hm.data(), sizeof(T) * n, cudaMemcpyHostToDevice));
    const T e2 = (T)(eps * eps);
    for (int w = 0; w < 3; ++w) run_once(d, e2, block);  // warm-up
    CK(cudaDeviceSynchronize());
    const int inner = n < 8000 ? 20 : (n < 70000 ? 5 : 1);
    std::vector<double> t; cudaEvent_t a, b; CK(cudaEventCreate(&a)); CK(cudaEventCreate(&b));
    for (int r = 0; r < 9; ++r) {
      CK(cudaEventRecord(a)); for (int k = 0; k < inner; ++k) run_once(d, e2, block); CK(cudaEventRecord(b)); CK(cudaEventSynchronize(b));
      float ms; CK(cudaEventElapsedTime(&ms, a, b)); t.push_back(ms / inner);
    }
    CK(cudaGetLastError());
    double med = median(t), mn = *std::min_element(t.begin(), t.end()), mx = *std::max_element(t.begin(), t.end());
    double pairs = (double)n * n, err = -1;
    if (n <= 16000) {  // accuracy against a host double-precision reference
      std::vector<T> gx(n), gy(n), gz(n); CK(cudaMemcpy(gx.data(), d.ax, sizeof(T) * n, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(gy.data(), d.ay, sizeof(T) * n, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(gz.data(), d.az, sizeof(T) * n, cudaMemcpyDeviceToHost));
      double ms2 = 0; const double e2d = eps * eps;
      for (int i = 0; i < n; i += (n > 4000 ? 16 : 1)) {  // subsample targets for large n
        double rx = 0, ry = 0, rz = 0;
        for (int j = 0; j < n; ++j) { double dx = hx[j] - hx[i], dy = hy[j] - hy[i], dz = hz[j] - hz[i], r2 = dx*dx + dy*dy + dz*dz + e2d, inv = 1.0 / std::sqrt(r2), f = (double)hm[j] * inv * inv * inv; rx += f * dx; ry += f * dy; rz += f * dz; }
        double dd = std::sqrt((gx[i]-rx)*(gx[i]-rx) + (gy[i]-ry)*(gy[i]-ry) + (gz[i]-rz)*(gz[i]-rz)) / std::sqrt(rx*rx + ry*ry + rz*rz); ms2 += dd * dd;
      }
      err = std::sqrt(ms2 / ((n + (n > 4000 ? 15 : 0)) / (n > 4000 ? 16 : 1)));
    }
    std::printf("CSV,%s,%d,%.5f,%.5f,%.5f,%.4f,%.2f,%.3e\n", name, n, med, mn, mx, pairs / (med * 1e-3) / 1e9, 20 * pairs / (med * 1e-3) / 1e9, err);
    if (csv) std::fprintf(csv, "%s,%d,%.5f,%.5f,%.5f,%.4f,%.2f,%.3e\n", name, n, med, mn, mx, pairs / (med * 1e-3) / 1e9, 20 * pairs / (med * 1e-3) / 1e9, err);
    cudaEventDestroy(a); cudaEventDestroy(b); d.freeAll();
  }
}

int main(int argc, char** argv) {
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0)); int rt = 0, drv = 0, khz = 0; cudaDeviceGetAttribute(&khz, cudaDevAttrClockRate, 0); cudaRuntimeGetVersion(&rt); cudaDriverGetVersion(&drv);
  std::printf("DEVICE %s, compute capability %d.%d, %d SMs, %.0f MHz, mem %.1f GB, CUDA runtime %d, driver %d\n", p.name, p.major, p.minor, p.multiProcessorCount, khz / 1e3, p.totalGlobalMem / 1e9, rt, drv);
  std::vector<int> ns = {1000, 2000, 4000, 8000, 16000, 32000, 64000, 128000, 262144};
  int maxn = ns.back(); std::vector<double> X, Y, Z, M; plummer(maxn, X, Y, Z, M);
  FILE* csv = argc > 1 ? std::fopen(argv[1], "w") : nullptr; if (csv) std::fprintf(csv, "variant,n,ms_median,ms_min,ms_max,gpairs_per_s,gflops,rms_rel_force_err_vs_host_double\n");
  const int block = 256, eps_ = 0; (void)eps_;
  std::printf("CSV,variant,n,ms_median,ms_min,ms_max,gpairs_per_s,gflops,rms_rel_force_err\n");
  benchmark<double>("gpu_fp64", ns, X, Y, Z, M, 0.05, block, csv);
  benchmark<float>("gpu_fp32", ns, X, Y, Z, M, 0.05, block, csv);
  if (csv) std::fclose(csv);
  return 0;
}
