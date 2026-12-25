// SPDX-License-Identifier: MIT
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
struct V {
  double x, y, z;
  double operator[](int k) const { return k == 0 ? x : k == 1 ? y : z; }
  V operator+(V a) const { return {x + a.x, y + a.y, z + a.z}; }
  V operator-(V a) const { return {x - a.x, y - a.y, z - a.z}; }
  V operator*(double f) const { return {f * x, f * y, f * z}; }
  V cross(V a) const { return {y * a.z - z * a.y, z * a.x - x * a.z, x * a.y - y * a.x}; }
  double dot(V a) const { return x * a.x + y * a.y + z * a.z; }
  double sq() const { return dot(*this); }
  double len() const { return sqrt(sq()); }
  V unit() const { return (*this) * (1 / max(len(), 1e-12)); }
};
struct Box {
  V lo, hi;
};
struct Tri {
  V a, b, c;
};
inline Box bb(Tri t) {
  auto a = t.a, b = t.b, c = t.c;
  return {{min({a.x, b.x, c.x}), min({a.y, b.y, c.y}), min({a.z, b.z, c.z})},
          {max({a.x, b.x, c.x}), max({a.y, b.y, c.y}), max({a.z, b.z, c.z})}};
}
inline bool sep(Box a, Box b) {
  return a.hi.x < b.lo.x || a.hi.y < b.lo.y || a.hi.z < b.lo.z || a.lo.x > b.hi.x ||
         a.lo.y > b.hi.y || a.lo.z > b.hi.z;
}
inline bool seg(V p, V q, Tri t) {
  V v = q - p, e = t.b - t.a, f = t.c - t.a, r = v.cross(f);
  double det = e.dot(r);
  if (abs(det) < 1e-14)
    return false;
  V o = p - t.a;
  double u = o.dot(r) / det;
  if (u < 0 || u > 1)
    return false;
  V s = o.cross(e);
  double w = v.dot(s) / det;
  if (w < 0 || w + u > 1)
    return false;
  double l = f.dot(s) / det;
  return l > 1e-8 && l < 1 - 1e-8;
}
inline V nearline(V a, V b, V p) {
  V u = b - a;
  return a + u * clamp(u.dot(p - a) / max(1e-22, u.sq()), 0., 1.);
}
inline V closest(Tri t, V p) {
  V a = t.a, b = t.b, c = t.c, e = b - a, f = c - a, n = e.cross(f);
  if (n.sq() > 1e-23 && n.dot(e.cross(p - a)) >= 0 && n.dot((c - b).cross(p - b)) >= 0 &&
      n.dot((a - c).cross(p - c)) >= 0)
    return p - n * (n.dot(p - a) / n.sq());
  V r = nearline(a, b, p), s = nearline(a, c, p), v = nearline(b, c, p);
  if ((p - s).sq() < (p - r).sq())
    r = s;
  return (p - v).sq() < (p - r).sq() ? v : r;
}
struct Node {
  Box b;
  int a, l, r, n;
};
struct Tree {
  vector<Tri> tri;
  vector<Node> nodes;
  int build(int a, int n) {
    Box b = bb(tri[a]);
    for (int i = a + 1; i < a + n; i++) {
      Box c = bb(tri[i]);
      b.lo = {min(b.lo.x, c.lo.x), min(b.lo.y, c.lo.y), min(b.lo.z, c.lo.z)};
      b.hi = {max(b.hi.x, c.hi.x), max(b.hi.y, c.hi.y), max(b.hi.z, c.hi.z)};
    }
    int id = nodes.size();
    nodes.push_back({b, a, 0, 0, n});
    if (n > 6) {
      V d = b.hi - b.lo;
      int k = d.x > d.y ? 0 : 1;
      if (d.z > d[k])
        k = 2;
      nth_element(tri.begin() + a, tri.begin() + a + n / 2, tri.begin() + a + n,
                  [k](Tri s, Tri t) { return (s.a + s.b + s.c)[k] < (t.a + t.b + t.c)[k]; });
      int l = build(a, n / 2), r = build(a + n / 2, n - n / 2);
      nodes[id] = {b, a, l, r, 0};
    }
    return id;
  }
  void init(int n, Tri *q) {
    tri.assign(q, q + n);
    nodes.clear();
    build(0, n);
  }
};
static Tree trees[1];
// Conservative time subdivision for a linearly moving triangle and a fixed CAD facet.
// Projection intervals use all 6 endpoint positions. Axes cover both face normals,
// edge pairs, and in-plane directions for coplanar facets. Never discard on a time sample.
inline Box mergeBox(Box a, Box b) {
  return {{min(a.lo.x, b.lo.x), min(a.lo.y, b.lo.y), min(a.lo.z, b.lo.z)},
          {max(a.hi.x, b.hi.x), max(a.hi.y, b.hi.y), max(a.hi.z, b.hi.z)}};
}
inline Tri interpolate(Tri a, Tri b, double f) {
  return {a.a + (b.a - a.a) * f, a.b + (b.b - a.b) * f, a.c + (b.c - a.c) * f};
}
inline bool apart(V n, Tri a, Tri b, Tri t, double gap) {
  if (n.sq() < 1e-29)
    return false;
  double h = (t.b - t.a).dot(n), g = (t.c - t.a).dot(n), r = gap * sqrt(n.sq());
  double lo = min({0., h, g}) - r, hi = max({0., h, g}) + r;
  double x = (a.a - t.a).dot(n), y = (a.b - t.a).dot(n), z = (a.c - t.a).dot(n),
         X = (b.a - t.a).dot(n), Y = (b.b - t.a).dot(n), Z = (b.c - t.a).dot(n);
  return (min({x, y, z, X, Y, Z}) > hi || max({x, y, z, X, Y, Z}) < lo);
}
inline bool possible(Tri a, Tri b, Tri t, double gap) {
  V e[] = {t.b - t.a, t.c - t.b, t.a - t.c}, n = e[0].cross(e[1]);
  if (apart(n, a, b, t, gap))
    return false;
  Tri m = interpolate(a, b, .5);
  V w[] = {m.b - m.a, m.c - m.b, m.a - m.c}, k = w[0].cross(w[1]);
  if (apart(k, a, b, t, gap))
    return false;
  for (auto u : e) {
    if (apart(n.cross(u), a, b, t, gap))
      return false;
    for (auto v : w)
      if (apart(u.cross(v), a, b, t, gap))
        return false;
  }
  for (auto v : w)
    if (apart(k.cross(v), a, b, t, gap))
      return false;
  return true;
}
double timeOfImpact(Tri a, Tri b, Tri t, int level = 0) {
  if (!possible(a, b, t, 1e-10))
    return 2;
  if (level >= 15)
    return 0;
  Tri mid = interpolate(a, b, .5);
  double h = timeOfImpact(a, mid, t, level + 1);
  if (h < 1)
    return .5 * h;
  h = timeOfImpact(mid, b, t, level + 1);
  return h < 1 ? .5 + .5 * h : 2;
}

inline Box expand(Box b, double d) {
  V h{d, d, d};
  return {b.lo - h, b.hi + h};
}
struct Patch {
  Box cover;
  int tag = -1;
  vector<int> faces;
  void query(const Tree &tr, int j) {
    auto &v = tr.nodes[j];
    if (sep(cover, v.b))
      return;
    if (!v.n) {
      query(tr, v.l);
      query(tr, v.r);
      return;
    }
    for (int k = v.a; k < v.a + v.n; k++)
      if (!sep(cover, bb(tr.tri[k])))
        faces.push_back(k);
  }
  void update(int k, Box bound) {
    if (tag == k && bound.lo.x >= cover.lo.x && bound.lo.y >= cover.lo.y &&
        bound.lo.z >= cover.lo.z && bound.hi.x <= cover.hi.x && bound.hi.y <= cover.hi.y &&
        bound.hi.z <= cover.hi.z)
      return;
    tag = k;
    cover = expand(bound, .0015);
    faces.clear();
    query(trees[k], 0);
  }
};
static double linegap(V p, V q, V a, V b) {
  V u = q - p, v = b - a, w = a - p, n = u.cross(v);
  double d = n.sq();
  if (d > 1e-25) {
    double s = w.cross(v).dot(n) / d, t = w.cross(u).dot(n) / d;
    if (s >= 0 && s <= 1 && t >= 0 && t <= 1)
      return (p + u * s - a - v * t).sq();
  }
  return min({(p - nearline(a, b, p)).sq(), (q - nearline(a, b, q)).sq(),
              (a - nearline(p, q, a)).sq(), (b - nearline(p, q, b)).sq()});
}
static double gapTriangle(Tri t, Tri h) {
  V a[] = {t.a, t.b, t.c, t.a}, b[] = {h.a, h.b, h.c, h.a};
  double d = 1.;
  for (int i = 0; i < 3; i++) {
    if (seg(a[i], a[i + 1], h) || seg(b[i], b[i + 1], t))
      return 0;
    d = min({d, (a[i] - closest(h, a[i])).sq(), (b[i] - closest(t, b[i])).sq()});
    for (int j = 0; j < 3; j++)
      d = min(d, linegap(a[i], a[i + 1], b[j], b[j + 1]));
  }
  return sqrt(d);
}
inline bool safe(Tri a, Tri b, Tri t, double rad, int depth = 0) {
  if (!possible(a, b, t, rad))
    return true;
  double reach = .5 * max({(a.a - b.a).len(), (a.b - b.b).len(), (a.c - b.c).len()});
  if (reach < .00002 && gapTriangle(interpolate(a, b, .5), t) > rad + reach)
    return true;
  if (depth >= 10 || reach < 1e-8)
    return false;
  Tri c = interpolate(a, b, .5);
  return safe(a, c, t, rad, depth + 1) && safe(c, b, t, rad, depth + 1);
}
double bound(Box x, Box y) {
  V a = x.lo - y.hi, b = y.lo - x.hi;
  return max({0., a.x, a.y, a.z, b.x, b.y, b.z});
}
bool checktri(const Tree &tree, int id, Tri a, Tri b, Box span, double rad) {
  auto &node = tree.nodes[id];
  if (bound(span, node.b) > rad)
    return true;
  if (!node.n)
    return checktri(tree, node.l, a, b, span, rad) && checktri(tree, node.r, a, b, span, rad);
  for (int k = node.a; k < node.a + node.n; k++) {
    Tri t = tree.tri[k];
    if (bound(span, bb(t)) > rad)
      continue;
    if (!safe(a, b, t, rad))
      return false;
  }
  return true;
}
