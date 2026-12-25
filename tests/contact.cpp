// SPDX-License-Identifier: MIT
#include "../src/fold.hpp"
#include <iostream>

static void require(bool ok, const char *message) {
  if (!ok)
    throw runtime_error(message);
}
static Tri plane(double z, double x = 0) { return {{x, 0, z}, {x + .02, 0, z}, {x, .02, z}}; }
int main() {
  Tri start = plane(.01), end = plane(-.01), wall = plane(0), far = plane(0, .05);
  require(abs(timeOfImpact(start, end, wall) - .5) < .00004, "missed midpoint crossing");
  require(!safe(start, end, wall, skin), "accepted tunnelling");
  require(safe(start, end, far, skin), "rejected separated pass");
  require(!safe(start, plane(.0005), wall, skin), "ignored half thickness");
  require(!sweptPair(start, end, end, start), "missed moving fold");
  require(sweptPair(start, end, far, far), "rejected separate folds");
  // Two material patches, 1.21 mm apart, slide tangentially by 0.1 mm.
  static Matrix mat;
  mat.clear(18);
  Fold f{{0, 1, 2, 3, 4, 5}, {.5, .25, .25, -.5, -.25, -.25}, {0, 0, 1}, {}};
  V p[6]{}, old[6]{};
  for (int i = 0; i < 3; i++) {
    old[i] = {0, 0, .00121};
    p[i] = {.0001, 0, .00121};
  }
  double info[10] = {1};
  f.solve(mat, p, old, .25, .001);
  f.solve(mat, p, old, .25, .001, info);
  V net{};
  for (int i = 0; i < 6; i++)
    net = net + V{mat.b[3 * i], mat.b[3 * i + 1], mat.b[3 * i + 2]};
  require(net.len() < 1e-12 && info[4] > 0 && info[5] > 0 && info[5] <= .25 * info[4] + 1e-12 &&
              info[6] < 0,
          "invalid fold friction or force balance");
  cout << "PASS  swept triangle, thickness, moving folds, friction and force balance\n";
}
