// SPDX-License-Identifier: MIT
#pragma once
#include "geometry.hpp"
// Backward Euler with Gauss-Newton iterations, banded LDL^T and 3D elastic forces.
constexpr int D = 5, W = 6 * D + 5, Nmax = 80, M = 3 * D * Nmax;
constexpr double width = .045, skin = .0006;
static_assert(sizeof(V) == 3 * sizeof(double));
static double arcLength[Nmax + 1];
struct Matrix {
  double H[M][W + 1], b[M];
  int n;
  void clear(int cnt) {
    n = cnt;
    memset(H, 0, sizeof(*H) * n);
    memset(b, 0, sizeof(double) * n);
  }
  void solve(V *dx) {
    for (int i = 0; i < n; i++) {
      if (!(H[i][0] > 0))
        throw runtime_error("Invalid LDL pivot");
      double f = 1. / H[i][0];
      int m = min(W, n - 1 - i);
      double buf[W];
      for (int k = 1; k <= m; k++) {
        double z = H[i + k][k];
        buf[W - k] = z * f;
        if (!z)
          continue;
        b[i + k] -= b[i] * buf[W - k];
        for (int j = 0; j < k; j++)
          H[i + k][j] -= z * buf[W - k + j];
      }
      H[i][0] = f;
    }
    for (int i = n - 1; i >= 0; i--) {
      double v = b[i];
      for (int j = 1; j <= min(W, n - 1 - i); j++)
        v -= H[i + j][j] * b[i + j];
      b[i] = v * H[i][0];
    }
    for (int i = 0; i < n / 3; ++i)
      dx[i] = {b[3 * i], b[3 * i + 1], b[3 * i + 2]};
  }
  void vectorial(int count, int *idx, double *w, V delta, double k) {
    for (int j = 0; j < count; j++) {
      int l = idx[j] * 3;
      for (int d = 0; d < 3; d++)
        b[l + d] -= k * w[j] * delta[d];
      for (int a = 0; a < count; a++)
        if (idx[j] >= idx[a]) {
          int h = l - idx[a] * 3;
          double s = k * w[j] * w[a];
          for (int d = 0; d < 3; d++)
            H[l + d][h] += s;
        }
    }
  }
  void normal(int count, int *idx, double *w, V axis, double g, double k) {
    for (int j = 0; j < count; j++)
      for (int h = 0; h < 3; h++) {
        int r = 3 * idx[j] + h;
        double s = w[j] * axis[h];
        b[r] -= s * g;
        for (int a = 0; a < count; a++)
          if (idx[j] >= idx[a]) {
            int p = r - 3 * idx[a];
            for (int d = 0; d <= min(2, p); d++)
              H[r][p - d] += s * k * w[a] * axis[d];
          }
      }
  }
};

// Both end rows have zero increments. Remove their off-diagonal couplings.
static inline void constrain(Matrix &mat) {
  for (int i = 0; i < mat.n; i++) {
    if (i < 3 * D || i >= mat.n - 3 * D) {
      fill_n(mat.H[i], W + 1, 0.);
      mat.H[i][0] = 1;
      mat.b[i] = 0;
    } else
      for (int j = max(1, i - 3 * D + 1); j <= min(i, W); ++j)
        mat.H[i][j] = 0;
  }
}
static inline void assemble(Matrix &mat, V *p, V *pred, int n, double L, double dt) {
  int nodes = D * (n + 1);
  mat.clear(3 * nodes);
  auto cell = [L](int) { return L; };
  for (int i = 0; i < nodes; i++) {
    double weight = (i % D == 0 || i % D == D - 1 ? .5 : 1.) / (D - 1);
    double mass = .057 * .5 * weight *
                  ((i >= D ? (cell(i / D - 1)) : 0) + (i < nodes - D ? (cell(i / D)) : 0));
    double inertia = mass / (dt * dt);
    for (int h = 0; h < 3; h++) {
      mat.H[3 * i + h][0] = inertia;
      mat.b[3 * i + h] = inertia * (pred[i][h] - p[i][h]);
    }
  }
  auto axial = [&](int m, int *ix, double *w, V r, double len, double K) {
    double l = r.len();
    if (l < 1e-10)
      return 0.;
    double kg = D > 2 ? K * max(0., 1. - len / l) : 0.;
    if (kg > 0)
      mat.vectorial(m, ix, w, {}, kg);
    mat.normal(m, ix, w, r * (1. / l), (l - len) * K, K - kg);
    return (l - len) * K;
  };
  // Orthotropic strip. Integrate membrane and bending energies over
  // physical area, using half weights at free boundaries.
  constexpr double h = width / (D - 1);
  for (int i = 0; i <= n; i++)
    for (int k = 0; k < D; k++) {
      int j = i * D + k;
      double l = L, wt = (k == 0 || k == D - 1 ? .5 : 1.) / (D - 1);
      double dl = .5 * ((i == n ? 0 : l) + (i == 0 ? 0 : L));
      if (k < D - 1) {
        int ii[] = {j, j + 1};
        double w[] = {-1., 1.};
        axial(2, ii, w, p[j + 1] - p[j], h, 2.e5 * dl / .006 * (D - 1));
      }
      if (k > 0 && k < D - 1) {
        int ii[] = {j - 1, j, j + 1};
        double w[] = {1., -2., 1.};
        mat.vectorial(3, ii, w, p[j - 1] + p[j + 1] - p[j] * 2.,
                      1. * .000045 / width * dl / (h * h * h));
      }
      if (i >= n)
        continue;
      int jj[] = {j, j + D};
      double zz[] = {-1., 1.};
      axial(2, jj, zz, p[j + D] - p[j], l, 1200. * wt / l);

      if (i > 0) {
        int ii[] = {j - D, j, j + D};
        double w[] = {1., -1. - L / l, L / l};
        mat.vectorial(3, ii, w, (p[j - D] - p[j]) + (p[j + D] - p[j]) * (L / l),
                      .00009 * wt / (L * L * (L + l)));
      }
      if (k == D - 1)
        continue;
      int ids[] = {j, j + 1, j + D, j + D + 1};
      V x = p[j + D] - p[j], y = p[j + D + 1] - p[j + 1];
      V u = (x + y) * .5, b = (p[j + 1] - p[j] + p[j + D + 1] - p[j + D]) * .5;
      double shear = u.dot(b) / h, kr = 180. / (l * (D - 1));
      V g[4] = {(b * (-1) - u) * (.5 / h), (u - b) * (.5 / h), (b - u) * (.5 / h),
                (b + u) * (.5 / h)};
      for (int z = 0; z < 4; z++)
        for (int m = 0; m < 3; m++) {
          int d = ids[z] * 3 + m;
          double a = kr * g[z][m];
          mat.b[d] -= a * shear;
          for (int e = 0; e <= z; e++)
            for (int v = 0; v < 3 && 3 * ids[e] + v <= d; v++)
              mat.H[d][d - 3 * ids[e] - v] += a * g[e][v];
        }
      double w[] = {1., -1., -1., 1.};
      mat.vectorial(4, ids, w, y - x, .000045 / (width * h * l));
    }
}
