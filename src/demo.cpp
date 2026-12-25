// SPDX-License-Identifier: MIT
#include "fold.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>

constexpr int n = 50, nodes = (n + 1) * D, fps = 30, sub = 36, frames = 120, facets = 96;
constexpr double pitch = .006, radius = .05, span = n * pitch / 2, height = .056,
                 dt = 1. / (fps * sub);
static_assert(n + 1 <= Nmax, "Increase the matrix storage for this mesh");
using State = array<V, nodes>;
static Matrix mat;

void makeDrum() {
  vector<Tri> mesh;
  auto point = [](int i, double z) {
    double t = 2 * acos(-1.) * i / facets;
    return V{radius * sin(t), radius * cos(t), z};
  };
  for (int k = 0; k < facets; k++) {
    V a = point(k, -.04), b = point(k, .04), c = point(k + 1, -.04), d = point(k + 1, .04);
    mesh.push_back({a, b, c});
    mesh.push_back({b, d, c});
  }
  trees[0].init(mesh.size(), mesh.data());
}

double smooth(double u) {
  u = clamp(u, 0., 1.);
  return u * u * (3 - 2 * u);
}
// A kinematic jaw follows an approximate involute. Only the last row is commanded.
V jaw(double t) {
  double theta = 1.76 * smooth((t - .5) / 2.85);
  double r = radius + skin, freeLength = span - r * theta;
  return {r * sin(theta) + freeLength * cos(theta),
          r * cos(theta) - freeLength * sin(theta) + (height - r) * (1 - smooth(t - .5)), 0};
}
double advance(State &p, State &velocity, double t) {
  State prev = p, pred, dx;
  for (int j = 0; j < nodes; ++j)
    pred[j] = p[j] + velocity[j] * (exp(-3.8 * dt) * dt) + V{0, -9.81 * dt * dt, 0};
  for (int j = nodes - D; j < nodes; ++j)
    p[j] = pred[j] = jaw(t) + V{0, 0, p[j].z};
  for (int j = 0; j < D; j++)
    pred[j] = p[j];
  Validator drum;
  drum.audit(prev.data(), pred.data(), n, true);
  int row = -1;
  double record[10] = {1};
  active.clear();
  scanFolds(prev.data(), pred.data(), n, row, true, record);
  for (int retry = 0; retry < 6; ++retry) {
    double res = 0;
    for (int iter = 0; iter < 16; iter++) {
      ranks.clear();
      assemble(mat, p.data(), pred.data(), n, pitch, dt);
      for (auto &f : active)
        f.solve(mat, p.data(), prev.data(), .25, dt);
      for (auto &c : drum.contacts)
        c.apply(mat, p.data(), prev.data());
      constrain(mat);
      mat.solve(dx.data());
      coupled(mat, dx.data(), nodes - D);
      res = 0;
      for (auto d : dx) {
        if (!isfinite(d.sq()))
          throw runtime_error("nonfinite update");
        res = max(res, d.sq());
      }
      for (int j = D; j < nodes - D; j++)
        p[j] = p[j] + dx[j] * (iter > 1 && res > 1e-14 ? .55 : 1.);
      if (res < 1e-16)
        break;
    }
    if (res > 1e-6)
      throw runtime_error("iteration limit");
    if (!drum.audit(prev.data(), p.data(), n, false))
      continue;
    if (!scanFolds(prev.data(), p.data(), n, row, false, record)) {
      active.clear();
      scanFolds(prev.data(), p.data(), n, row, true, record);
      continue;
    }
    for (int j = 0; j < nodes; j++)
      velocity[j] = (p[j] - prev[j]) * (1. / dt);
    double force = 0;
    for (auto &c : drum.contacts)
      c.apply(mat, p.data(), prev.data(), &force);
    return force;
  }
  throw runtime_error("unresolved swept contact");
}
int main() {
  makeDrum();
  State p{}, velocity{};
  for (int i = 0; i <= n; i++) {
    arcLength[i] = i * pitch;
    for (int k = 0; k < D; k++)
      p[i * D + k] = {-span + pitch * i, height, width * (k * 1. / (D - 1) - .5)};
  }
  ofstream out("motion.csv");
  out.exceptions(ios::badbit | ios::failbit);
  out << "frame,row,col,x_m,y_m,z_m,normal_N\n" << setprecision(12);
  double force = 0;
  for (int step = 0; step <= frames * sub; ++step) {
    try {
      if (step)
        force = advance(p, velocity, dt * step);
    } catch (const exception &e) {
      cerr << "Step " << step << " failed: " << e.what() << '\n';
      return 1;
    }
    if (step % sub)
      continue;
    for (int j = 0; j < nodes; j++)
      out << step / sub << ',' << j / D << ',' << j % D << ',' << p[j].x << ',' << p[j].y << ','
          << p[j].z << ',' << force << '\n';
    if (step % (sub * 10) == 0)
      cout << "Frame " << step / sub << "   normal sum " << force << " N" << endl;
  }
  out.close();
}
