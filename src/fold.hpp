// SPDX-License-Identifier: MIT
#pragma once
#include "contact.hpp"
// Exact rank-one updates of banded inverse for non-local contact Hessians.
// Uses already factorized matrix. No artificial pinning of either face.
struct RankUpdate {
  int id[6];
  double w[6];
  V dir;
  double k;
  double dot(const double *a) const {
    double v = 0;
    for (int j = 0; j < 6; j++)
      for (int i = 0; i < 3; i++)
        v += w[j] * dir[i] * a[3 * id[j] + i];
    return v;
  }
};
static vector<RankUpdate> ranks;
static inline void coupled(Matrix &mat, V *dx, int freeNodes) {
  if (ranks.empty())
    return;
  vector<vector<double>> yy;
  for (size_t i = 0; i < ranks.size(); i++) {
    auto &r = ranks[i];
    vector<double> v(mat.n);
    for (int j = 0; j < 6; j++) {
      if (r.id[j] < D || r.id[j] >= freeNodes)
        r.w[j] = 0;
      for (int k = 0; k < 3; k++)
        v[3 * r.id[j] + k] += r.w[j] * r.dir[k];
    }
    for (int h = 0; h < mat.n; h++) {
      double a = v[h] * mat.H[h][0];
      if (a == 0)
        continue;
      for (int j = 1; j <= min(W, mat.n - h - 1); j++)
        v[h + j] -= mat.H[h + j][j] * a;
    }
    for (int h = mat.n - 1; h >= 0; h--) {
      double a = v[h];
      for (int j = 1; j <= min(W, mat.n - h - 1); j++)
        a -= mat.H[h + j][j] * v[h + j];
      v[h] = a * mat.H[h][0];
    }
    for (size_t j = 0; j < i; j++) {
      double a = ranks[j].dot(v.data());
      for (int h = 0; h < mat.n; h++)
        v[h] -= a * yy[j][h];
    }
    double scale = 1. / (1. / r.k + r.dot(v.data())), s = r.dot(mat.b);
    for (int h = 0; h < mat.n; h++) {
      v[h] *= scale;
      mat.b[h] -= v[h] * s;
    }
    yy.push_back(move(v));
  }
  for (int i = 0; i < mat.n / 3; ++i)
    dx[i] = {mat.b[3 * i], mat.b[3 * i + 1], mat.b[3 * i + 2]};
}
bool sweptPair(Tri a, Tri b, Tri c, Tri d, int depth = 0) {
  double shift = max({(b.a - a.a).len(), (b.b - a.b).len(), (b.c - a.c).len()}) +
                 max({(d.a - c.a).len(), (d.b - c.b).len(), (d.c - c.c).len()});
  Tri x = interpolate(a, b, .5), y = interpolate(c, d, .5);
  double g = gapTriangle(x, y);
  if (g > .0012 + .5 * shift)
    return true;
  if (g <= .0012 || depth == 10)
    return false;
  return sweptPair(a, x, c, y, depth + 1) && sweptPair(x, b, y, d, depth + 1);
}

struct Fold {
  int id[6];
  double w[6];
  V axis, pt;
  V rel(V *p) const {
    V r{};
    for (int h = 0; h < 6; h++)
      r = r + p[id[h]] * w[h];
    return r;
  }
  void solve(Matrix &mat, V *p, V *old, double mu, double dt, double *out = nullptr) {
    V r = rel(p);
    double gap = r.dot(axis), kn = 32000., fn = kn * max(0., .00124 - gap);
    V ds = r - rel(old);
    ds = ds - axis * axis.dot(ds);
    double kt = min(4500., mu * fn / max(1.e-14, ds.len()));
    if (out) {
      if (gap < out[0]) {
        out[0] = gap;
        out[1] = out[2] = 0;
        for (int i = 0; i < 3; i++) {
          out[1] += w[i] * arcLength[id[i] / D];
          out[2] -= w[i + 3] * arcLength[id[i + 3] / D];
        }
        out[3] = ds.len() / dt;
      }
      out[4] += fn;
      out[5] += kt * ds.len();
      out[6] -= kt * ds.sq();
      out[7] += fn > 0;
      return;
    }
    if (fn <= 0)
      return;
    auto add = [&](V dir, double K, double force) {
      RankUpdate r{};
      r.dir = dir;
      r.k = K;
      for (int i = 0; i < 6; i++) {
        r.id[i] = id[i];
        r.w[i] = w[i];
        for (int j = 0; j < 3; j++)
          mat.b[id[i] * 3 + j] += w[i] * dir[j] * force;
      }
      if (K > 0)
        ranks.push_back(r);
    };
    add(axis, kn, fn);
    V u = axis.cross(abs(axis.x) < .8 ? V{1, 0, 0} : V{0, 1, 0}).unit(), v = axis.cross(u);
    add(u, kt, -kt * ds.dot(u));
    add(v, kt, -kt * ds.dot(v));
  }
};
static vector<Fold> active;
bool scanFolds(V *old, V *p, int n, int &row, bool build, double *rec) {
  const double gap = build ? .00137 : .0012;
  Box rows[Nmax], cells[Nmax][D - 1];
  for (int i = 0; i < n; i++)
    for (int k = 0; k < D - 1; k++) {
      int a = i * D + k;
      Box b{p[a], p[a]};
      for (int j : {a, a + 1, a + D, a + D + 1})
        b = mergeBox(b, bb({p[j], old[j], old[j]}));
      cells[i][k] = b;
      rows[i] = k ? mergeBox(rows[i], b) : b;
    }
  for (int i = 0; i < n; i++)
    for (int j = i; j < n; j++) {
      if (bound(rows[i], rows[j]) > gap)
        continue;
      for (int k = 0; k < D - 1; k++) {
        if (bound(cells[i][k], rows[j]) > gap)
          continue;
        for (int l = (i == j ? k + 2 : 0); l < D - 1; l++) {
          if ((j - i < 2 && abs(l - k) < 2) || bound(cells[i][k], cells[j][l]) > gap)
            continue;
          int a = i * D + k, b = j * D + l;
          for (int u : {1, D})
            for (int v : {1, D}) {
              Tri x{p[a], p[a + u], p[a + D + 1]}, y{p[b], p[b + v], p[b + D + 1]};
              Tri xo{old[a], old[a + u], old[a + D + 1]}, yo{old[b], old[b + v], old[b + D + 1]};
              if (!build) {
                if (!sweptPair(xo, x, yo, y)) {
                  row = i;
                  rec[8] = j;
                  rec[9] = gapTriangle(x, y);
                  return false;
                }
                continue;
              }
              Pair best;
              best.triangles(x, y);
              if (best.d > gap * gap || best.d < 1.e-22)
                continue;
              Fold f{
                  {a, a + u, a + D + 1, b, b + v, b + D + 1}, {}, (best.x - best.y).unit(), best.x};
              auto coord = [](Tri t, V point, double *w, double sign) {
                V u = t.b - t.a, v = t.c - t.a, r = point - t.a, n = u.cross(v);
                if (n.sq() < 1e-24)
                  return false;
                w[1] = sign * r.cross(v).dot(n) / n.sq();
                w[2] = sign * u.cross(r).dot(n) / n.sq();
                w[0] = sign - w[1] - w[2];
                return true;
              };
              if (!coord(x, best.x, f.w, 1) || !coord(y, best.y, f.w + 3, -1))
                continue;
              if (f.axis.dot(f.rel(old)) < 0)
                f.axis = f.rel(old).unit();
              bool dup = false;
              for (auto &m : active)
                if ((m.pt - f.pt).sq() < 1e-10 && m.axis.dot(f.axis) > .999) {
                  dup = true;
                  break;
                }
              if (!dup)
                active.push_back(f);
            }
        }
      }
    }
  return true;
}
