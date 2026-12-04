#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "nbody.hpp"

void write_vtp(const System& s, const std::string& path) {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) throw std::runtime_error("cannot write " + path);
  const size_t n = s.n;
  std::fprintf(f, "<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"1.0\" byte_order=\"LittleEndian\">\n"
                  "<PolyData><Piece NumberOfPoints=\"%zu\" NumberOfVerts=\"%zu\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n", n, n);
  std::fprintf(f, "<PointData Scalars=\"speed\">\n");
  auto scalar = [&](const char* name, const char* type, auto fn, const char* fmt) {
    std::fprintf(f, "<DataArray type=\"%s\" Name=\"%s\" format=\"ascii\">\n", type, name);
    for (size_t i = 0; i < n; ++i) std::fprintf(f, fmt, fn(i));
    std::fprintf(f, "\n</DataArray>\n");
  };
  scalar("speed", "Float64", [&](size_t i) { return std::sqrt(s.vx[i]*s.vx[i] + s.vy[i]*s.vy[i] + s.vz[i]*s.vz[i]); }, "%.9g ");
  scalar("mass", "Float64", [&](size_t i) { return s.m[i]; }, "%.9g ");
  scalar("galaxy_id", "Int32", [&](size_t i) { return s.gal[i]; }, "%d ");
  scalar("component", "Int32", [&](size_t i) { return s.comp[i]; }, "%d ");
  scalar("particle_id", "Int32", [&](size_t i) { return (int)i; }, "%d ");
  std::fprintf(f, "<DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n");
  for (size_t i = 0; i < n; ++i) std::fprintf(f, "%.9g %.9g %.9g\n", s.vx[i], s.vy[i], s.vz[i]);
  std::fprintf(f, "</DataArray>\n</PointData>\n<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n");
  for (size_t i = 0; i < n; ++i) std::fprintf(f, "%.9g %.9g %.9g\n", s.x[i], s.y[i], s.z[i]);
  std::fprintf(f, "</DataArray>\n</Points>\n<Verts>\n<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n");
  for (size_t i = 0; i < n; ++i) std::fprintf(f, "%zu ", i);
  std::fprintf(f, "\n</DataArray>\n<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n");
  for (size_t i = 0; i < n; ++i) std::fprintf(f, "%zu ", i + 1);
  std::fprintf(f, "\n</DataArray>\n</Verts>\n</Piece></PolyData>\n</VTKFile>\n");
  std::fclose(f);
}

void write_pvd(const std::vector<std::pair<double, std::string>>& frames, const std::string& path) {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) throw std::runtime_error("cannot write " + path);
  std::fprintf(f, "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\">\n<Collection>\n");
  for (auto& [t, name] : frames) std::fprintf(f, "<DataSet timestep=\"%.9g\" part=\"0\" file=\"%s\"/>\n", t, name.c_str());
  std::fprintf(f, "</Collection>\n</VTKFile>\n");
  std::fclose(f);
}
