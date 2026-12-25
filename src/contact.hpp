// SPDX-License-Identifier: MIT
#pragma once
#include "elastic.hpp"
// Minimum-feature pair including vertex-face and interior edge-edge cases.
struct Pair {
  double d = 1.;
  V x{}, y{};
  void add(V a, V b) {
    double r = (a - b).sq();
    if (r < d) {
      d = r;
      x = a;
      y = b;
    }
  }
  void triangles(Tri t, Tri h) {
    V a[] = {t.a, t.b, t.c, t.a}, b[] = {h.a, h.b, h.c, h.a};
    for (int i = 0; i < 3; i++) {
      add(a[i], closest(h, a[i]));
      add(closest(t, b[i]), b[i]);
      for (int j = 0; j < 3; j++) {
        V u = a[i + 1] - a[i], v = b[j + 1] - b[j], w = b[j] - a[i], n = u.cross(v);
        double l = n.sq();
        if (l < 1.e-25)
          continue;
        double s = w.cross(v).dot(n) / l, r = w.cross(u).dot(n) / l;
        if (s >= 0 && s <= 1 && r >= 0 && r <= 1)
          add(a[i] + u * s, b[j] + v * r);
      }
    }
  }
};
constexpr double barrier = .000630;
struct Side {
  int ix[4];
  double w[4], mu, kn = 80000;
  V normal, point;
  V eval(V *p) const {
    V x{};
    for (int i = 0; i < 4; i++)
      x = x + p[ix[i]] * w[i];
    return x;
  }
  void apply(Matrix &mat, V *p, V *prev, double *reaction = nullptr) {
    V x = eval(p), r = x - eval(prev);
    double gap = (x - point).dot(normal);
    double fn = max(0., kn * (barrier - gap));
    if (!fn)
      return;
    V t = r - normal * r.dot(normal);
    double ds = t.len(), kt = min(6000., mu * fn / max(ds, 1.e-15));
    if (reaction) {
      *reaction += fn;
      return;
    }
    mat.vectorial(4, ix, w, t, kt);
    mat.normal(4, ix, w, normal, -fn, kn - kt);
  }
};
struct Validator {
  vector<Side> contacts;
  // Find closest mesh features in the static drum frame.
  void near(int i, V *a, V *b, double radius) {
    for (int k = 0; k < D - 1; ++k) {
      V q[4], e[4];
      for (int h = 0; h < 4; h++) {
        int t = k + (h / 2) * D + h % 2;
        q[h] = a[t];
        e[h] = b[t];
      }
      for (int h : {1, 2}) {
        Tri A{q[0], q[h], q[3]}, B{e[0], e[h], e[3]};
        Patch patch;
        patch.update(0, expand(mergeBox(bb(A), bb(B)), radius));
        Pair best;
        best.d = radius * radius;
        for (int idx : patch.faces) {
          Tri t = trees[0].tri[idx];
          if (bound(bb(B), bb(t)) > radius)
            continue;
          best.triangles(B, t);
        }
        if (best.d >= radius * radius || best.d < 1.e-20)
          continue;
        V g = e[h] - e[0], f = e[3] - e[0], c = g.cross(f), r = best.x - e[0];
        if (c.sq() < 1e-24)
          continue;
        double m = clamp(r.cross(f).dot(c) / c.sq(), 0., 1.),
               n = clamp(g.cross(r).dot(c) / c.sq(), 0., 1. - m);
        Side s{};
        s.mu = .25;
        for (int o = 0; o < 4; o++)
          s.ix[o] = D * (i + o / 2) + k + o % 2;
        s.w[0] = 1 - m - n;
        s.w[h] = m;
        s.w[3] = n;
        s.normal = (best.x - best.y).unit();
        s.point = best.y;
        // Weld duplicate features on shared triangle edges.
        bool same = false;
        for (auto &a : contacts)
          if ((a.point - s.point).sq() < 1.e-10 && a.normal.dot(s.normal) > .9999) {
            same = true;
            break;
          }
        if (!same)
          contacts.push_back(s);
      }
    }
  }

  bool audit(V *x, V *y, int n, bool build) {
    constexpr double search = .00072;
    for (int i = 0; i < n; i++) {
      V *a = x + i * D, *b = y + i * D;
      Box span{a[0], a[0]};
      for (int u = 0; u < 2 * D; u++)
        span = mergeBox(span, bb({a[u], b[u], b[u]}));
      if (bound(span, trees[0].nodes[0].b) > search)
        continue;
      if (build) {
        near(i, a, b, search);
        continue;
      }
      for (int k = 0; k < D - 1; k++)
        for (int h : {1, D}) {
          Tri A = {a[k], a[k + h], a[k + D + 1]}, B = {b[k], b[k + h], b[k + D + 1]};
          if (!checktri(trees[0], 0, A, B, mergeBox(bb(A), bb(B)), skin)) {
            near(i, a, b, search);
            return false;
          }
        }
    }
    return true;
  }
};
