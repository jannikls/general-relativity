#pragma once
#include <certified/arb_core.hpp>

// Complex orientation, counterclockwise contours, positive real ray.
namespace certified::e2 {
struct Crossings {
  int dirichlet = 0, robin = 0, leaves = 0;
  Crossings operator+(const Crossings &b) const {
    return {dirichlet + b.dirichlet, robin + b.robin, leaves + b.leaves};
  }
};
using Pair = std::array<Acb, 2>;

// Endpoint overlap alone says nothing about the path between the endpoints.
// tube must enclose the continuous image of the whole edge.
inline std::optional<int> crossing(Acb left, Acb right, Acb tube) {
  if (!tube.disjoint_from_zero() || !left.disjoint_from_zero() ||
      !right.disjoint_from_zero() || !acb_overlaps(tube.v, left.v) ||
      !acb_overlaps(tube.v, right.v))
    return {};
  if (!tube.im().contains_zero() || tube.re() < 0)
    return 0;
  if (!(tube.re() > 0) || left.im().contains_zero() ||
      right.im().contains_zero())
    return {};
  return int(right.im() > 0) - int(left.im() > 0);
}

// Planar Brouwer degree of a continuous map over a closed polygon.
// A parameter ball passed into the evaluator certifies the whole homotopy.
template <class Map>
int degree(const std::vector<Acb> &vertices, Map map, int depth = 16) {
  require(vertices.size() >= 3 && vertices.size() <= 100000 && depth >= 0 &&
              depth <= 16,
          "contour size");
  auto edge = [&](auto &self, Acb a, Acb b, Acb l, Acb r, int d) -> slong {
    if (auto jump = crossing(l, r, map(hull(a, b))))
      return *jump;
    require(d > 0, "unresolved contour");
    Acb m = (a + b) / 2, y = map(m);
    return self(self, a, m, l, y, d - 1) + self(self, m, b, y, r, d - 1);
  };
  slong sum = 0;
  for (size_t i = 0; i < vertices.size(); ++i) {
    Acb a = vertices[i], b = vertices[(i + 1) % vertices.size()];
    sum += edge(edge, a, b, map(a), map(b), depth);
  }
  require(sum >= -2147483647 && sum <= 2147483647, "degree range");
  return static_cast<int>(sum);
}

// For the paired angular/radial equations in C^2, transfer a *known*
// base degree. Cover all eight faces times the whole path. This assumes
// continuity, a common fixed box and an independently proved base degree.
struct Box {
  Arb lo, hi;
};
template <class Map>
int homotopy(int base, std::array<Box, 5> domain, Map map, int budget = 65536) {
  for (auto &d : domain)
    require(d.lo < d.hi, "homotopy domain");
  auto cover = [&](auto &self, std::array<Box, 5> b, int depth) -> void {
    require(budget > 0 && depth < 96, "unresolved lateral face");
    --budget;
    std::array<Arb, 5> x;
    int split = 0;
    Arb width = 0;
    for (int i = 0; i < 5; ++i) {
      x[i] = hull(b[i].lo, b[i].hi);
      Arb w = upper((b[i].hi - b[i].lo) / (domain[i].hi - domain[i].lo));
      if (w > width) {
        width = w;
        split = i;
      }
    }
    Pair f = map(Acb(x[0], x[1]), Acb(x[2], x[3]), x[4]);
    if (f[0].disjoint_from_zero() || f[1].disjoint_from_zero())
      return;
    auto &d = b[split];
    Arb midpt = mid((d.lo + d.hi) / 2), end = d.hi;
    require(d.lo < midpt && midpt < d.hi, "homotopy resolution");
    d.hi = midpt;
    self(self, b, depth + 1);
    d = {midpt, end};
    self(self, b, depth + 1);
  };
  for (int i = 0; i < 4; ++i)
    for (Arb side : {domain[i].lo, domain[i].hi}) {
      auto face = domain;
      face[i] = {side, side};
      cover(cover, face, 0);
    }
  return base;
}

// P=4x-5x^2+2x^3. Expand U at 0, 1/2, 3/4.
// Scale coefficients by h^n and propagate both value and derivative.
// Each of the last three coefficients bounds the next via the weighted
// induction at ratio 4/5. No stopping decision uses floating point.
inline Pair jost(Acb w, int order = 160) {
  require(arb_is_nonnegative(w.im().v) && abs(w) < 18 && order >= 128 &&
              order <= 4096,
          "Jost domain");
  Acb drift = Acb(0, -2) * w;
  Acb u = 1, du = 0;
  for (int step = 0; step < 3; ++step) {
    Arb x = step == 0 ? Arb(0) : Arb(step + 1) / 4, h = Arb(1) / (step ? 4 : 2);
    Arb p0 = x * (4 + x * (-5 + 2 * x)), p1 = 4 + x * (-10 + 6 * x),
        p2 = -5 + 6 * x;
    Arb r = 5 * h / 4;
    if (!step) {
      // |4 n^2 - 2 i w n| >= 4 n^2.
      require(5 * r + 2 * r * r < 4, "horizon tail");
    } else {
      require(r * (abs(p1) + abs(drift) / 128) +
                      r * r * (abs(p2) + 6 * x / 16384) + 2 * r * r * r <
                  p0 * 127 / 128,
              "ordinary tail");
    }
    Acb a = u, b = 0, c = 0, sum = a, ds = 0;
    if (step) {
      b = a;
      a = du * h;
      sum = sum + a;
      ds = a;
    }
    for (int n = step ? 2 : 1; n <= order; ++n) {
      Acb t;
      if (!step) {
        t = h * (5 * n * (n - 1) * a + h * (6 - 2 * n * (n - 2)) * b) /
            (n * (4 * n + drift));
      } else {
        t = -h *
            ((n - 1) * (p1 * (n - 1) + drift) * a +
             h * ((p2 * (n - 2) * (n - 1) - 6 * x) * b +
                  h * (2 * (n - 3) * (n - 1) - 6) * c)) /
            (p0 * n * (n - 1));
      }
      c = b;
      b = a;
      a = t;
      sum = sum + t;
      ds = ds + n * t;
    }
    Arb e = upper(abs(a) + abs(b) + abs(c));
    u = inflate(sum, 4 * e);
    du = inflate(ds, (4 * order + 20) * e) / h;
  }
  Acb rotate(1, 2);
  return {rotate * u,
          rotate * ((Acb(0, 1) * w - Arb(3) / 2 + w * w / 2) * u - du)};
}

inline constexpr int mesh = 4096;
inline Acb point(int i) {
  require(0 <= i && i <= 6 * mesh, "rectangle vertex");
  Arb d = Arb(12) / mesh;
  if (i <= 2 * mesh)
    return Acb(-12 + d * i);
  if (i <= 3 * mesh)
    return {12, d * (i - 2 * mesh)};
  if (i <= 5 * mesh)
    return {12 - d * (i - 3 * mesh), 12};
  return {-12, 12 - d * (i - 5 * mesh)};
}

// Volterra moment bounds for the two derivatives on an entire straight
// segment of the closed upper half-plane. The rotation has modulus sqrt(5).
namespace detail {
inline Pair tubes(const Pair &f, Acb a, Acb b) {
  Arb delta = abs(a - b) / 2, z = abs((a + b) / 2) + delta;
  Arb cost = 5 * (1 + z) + 8 * (z + Arb(3) / 2 + z * z / 2) + 39;
  return {inflate(f[0], 24 * delta), inflate(f[1], 3 * cost * delta)};
}
} // namespace detail

inline Crossings robin_edge(int index) {
  require(0 <= index && index < 6 * mesh, "rectangle edge");
  auto visit = [](auto &self, Acb a, Acb b, const Pair &l, const Pair &r,
                  int depth) -> Crossings {
    Acb m = (a + b) / 2;
    Pair f = jost(m);
    auto tube = detail::tubes(f, a, b);
    auto d = crossing(l[0], r[0], tube[0]);
    auto j = crossing(l[1], r[1], tube[1]);
    if (d && j)
      return {*d, *j, 1};
    require(depth < 18, "Robin subdivision");
    return self(self, a, m, l, f, depth + 1) +
           self(self, m, b, f, r, depth + 1);
  };
  Acb a = point(index), b = point(index + 1);
  return visit(visit, a, b, jost(a), jost(b), 0);
}

struct Winding {
  Crossings total;
  std::vector<std::pair<int, int>> dirichlet, robin;
};

// Traverse the entire rectangle. Combine consecutive mesh edges
// only when both tubes exclude the closed positive ray. Each possible
// jump is resolved at the original mesh scale or finer.
inline Winding robin_contour() {
  Winding out;
  auto visit = [&](auto &self, int i, int j) -> void {
    if (j == i + 1) {
      auto count = robin_edge(i);
      if (count.dirichlet)
        out.dirichlet.emplace_back(i, count.dirichlet);
      if (count.robin)
        out.robin.emplace_back(i, count.robin);
      out.total = out.total + count;
      return;
    }
    int k = (i + j) / 2;
    auto tube = detail::tubes(jost(point(k)), point(i), point(j));
    auto clear = [](const Acb &v) {
      return v.finite() && (v.re() < 0 || !v.im().contains_zero());
    };
    if (clear(tube[0]) && clear(tube[1])) {
      ++out.total.leaves;
      return;
    }
    self(self, i, k);
    self(self, k, j);
  };
  for (int i = 0; i < 6 * mesh; i += mesh)
    visit(visit, i, i + mesh);
  return out;
}

// Tensor power coefficients to a factorial-scaled Bernstein control net.
struct Term {
  int i, j;
  Arb coefficient;
};
inline ArbMat bernstein(int m, int n, const std::vector<Term> &terms) {
  require(m >= 0 && n >= 0 && m <= 8 && n <= 8, "Bernstein degrees");
  auto choose = [](int a, int b) {
    slong v = 1;
    for (int i = 1; i <= b; ++i)
      v = v * (a + 1 - i) / i;
    return v;
  };
  slong scale = 1;
  for (int i = 2; i <= m; ++i)
    scale *= i;
  for (int j = 2; j <= n; ++j)
    scale *= j;
  ArbMat net(m + 1, n + 1);
  for (const auto &[i, j, c] : terms) {
    require(0 <= i && i <= m && 0 <= j && j <= n && c.finite(),
            "Bernstein term");
    Arb factor = c * (scale / (choose(m, i) * choose(n, j)));
    for (int a = i; a <= m; ++a)
      for (int b = j; b <= n; ++b)
        net.set(a, b, net(a, b) + factor * choose(a, i) * choose(b, j));
  }
  return net;
}

// Both compact charts, including the equality arc. Return the slope.
inline Arb geometry_tile(int id) {
  require(id >= 0 && id < 32768, "geometry tile");
  auto sq = [](Arb a) { return a * a; };
  auto lt = [](Arb a, Arb b, const char *why) { require(a < b, why); };
  int h = id / 16384, i = id / 128 % 128, j = id % 128;
  auto cell = [](int k, int total) {
    return hull(Arb(k) / total, Arb(k + 1) / total);
  };
  Arb r = cell(i, 128), t = cell(j, 128);
  Arb a = h == 0 ? sq(r) * t : t, y = sq(r) * sq(t);
  Arb z = h == 0 ? sq(r) : Arb(1), v = h == 0 ? Arb(1) : sq(r);
  Arb b = 1 + a * a, Xi = 1 - a * a, g = 3 * z + v * (b - y);
  lt(Arb(1) / 2, b - y, "tile_gap");
  lt(Arb(1) / 2, g, "tile_lower_slope");
  lt(g, 8, "tile_upper_slope");
  for (int k = 0; k < 64; k++) {
    Arb x = cell(k, 64), A = 1 + y * x * x;
    Arb F = (1 - x) * (z * (1 + x + x * x) + v * (b - y * x) * x * x);
    Arb W = F / sq(A);
    Arb cx = -2 * Xi * v / A + (1 + y) * (z + v) * x * (3 - y * x * x) / sq(A);
    Arb hx = -Xi * v / A + (1 + y) * (z + v) * x / sq(A);
    lt(abs(W), 16, "tile_W");
    lt(abs(x * cx), 32, "tile_C");
    for (int u2 : {0, 1}) {
      Arb V = 18 * W * (hx + z * y * u2) - sq(x * cx) - 9 * cx * W - y * W * W;
      lt(abs(V), 4096, "tile_V");
    }
  }
  return g;
}
} // namespace certified::e2
