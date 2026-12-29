#pragma once
#include "arb_core.hpp"
#include <flint/fmpq.h>

namespace grproof {
struct Rational {
  fmpq_t v;
  Rational(slong n = 0, ulong d = 1) {
    require(d != 0, "zero denominator");
    fmpq_init(v);
    fmpq_set_si(v, n, d);
  }
  Rational(const Rational &x) : Rational() { fmpq_set(v, x.v); }
  Rational(Rational &&x) noexcept : Rational() { fmpq_swap(v, x.v); }
  Rational &operator=(Rational x) noexcept {
    fmpq_swap(v, x.v);
    return *this;
  }
  ~Rational() { fmpq_clear(v); }
  friend Rational operator+(const Rational &x, const Rational &y) {
    Rational z;
    fmpq_add(z.v, x.v, y.v);
    return z;
  }
  friend Rational operator*(const Rational &x, const Rational &y) {
    Rational z;
    fmpq_mul(z.v, x.v, y.v);
    return z;
  }
};
template <size_t D> class Bernstein {
  static_assert(D >= 1 && D <= 4);
  using Index = std::array<size_t, D>;
  using Net = std::vector<Rational>;
  Index degree, stride{};
  Net coeff;
  template <class Fn> void lines(size_t axis, Fn fn) const {
    auto step = stride[axis], len = degree[axis] + 1;
    for (size_t i = 0; i < coeff.size(); ++i)
      if ((i / step) % len == 0)
        fn(i, step, len);
  }
  Net convert() const {
    Net a = coeff;
    for (size_t d = 0; d < D; ++d) {
      // x^k = sum_{i>=k} binom(i,k)/binom(n,k) B_i^n(x)
      lines(d, [&](size_t base, size_t s, size_t len) {
        for (size_t i = len; i-- > 0;) {
          Rational total, ratio(1);
          for (size_t k = 0; k <= i; ++k) {
            total = total + a[base + k * s] * ratio;
            if (k < i)
              ratio = ratio * Rational(i - k, len - 1 - k);
          }
          a[base + i * s] = total;
        }
      });
    }
    return a;
  }

public:
  explicit Bernstein(Index degrees) : degree(degrees) {
    size_t n = 1;
    for (size_t i = 0; i < D; ++i) {
      require(degree[i] <= 1024 && n <= 10000000 / (degree[i] + 1),
              "tensor size");
      stride[i] = n;
      n *= degree[i] + 1;
    }
    coeff.resize(n);
  }
  void add(Index powers, Rational c) {
    size_t i = 0;
    for (size_t j = 0; j < D; ++j) {
      require(powers[j] <= degree[j], "degree exceeded");
      i += powers[j] * stride[j];
    }
    coeff[i] = coeff[i] + c;
  }
  struct Leaf {
    std::string path;
    Rational lower_bound;
  };
  std::vector<Leaf> certify(unsigned max_depth = 48,
                            size_t budget = 1000000) const {
    require(max_depth <= 128, "subdivision depth");
    std::vector<Leaf> leaves;
    auto visit = [&](auto &&self, const Net &net, std::string path) -> void {
      require(budget > 0, "node budget");
      --budget;
      auto low = std::min_element(net.begin(), net.end(), [](auto &x, auto &y) {
        return fmpq_cmp(x.v, y.v) < 0;
      });
      if (fmpq_sgn(low->v) > 0) {
        leaves.push_back({path, *low});
        return;
      }
      require(path.size() < max_depth && fmpq_sgn(net[0].v) > 0,
              "unresolved positivity");
      Net left(net), right(net);
      lines(path.size() % D, [&](size_t base, size_t s, size_t len) {
        Net tmp(len);
        for (size_t i = 0; i < len; ++i)
          tmp[i] = net[base + i * s];
        for (size_t k = 0; k < len; ++k) {
          left[base + k * s] = tmp[0];
          right[base + (len - 1 - k) * s] = tmp[len - 1 - k];
          for (size_t i = 0; i + 1 < len - k; ++i)
            tmp[i] = (tmp[i] + tmp[i + 1]) * Rational(1, 2);
        }
      });
      self(self, left, path + "0");
      self(self, right, path + "1");
    };
    visit(visit, convert(), "");
    return leaves;
  }
};
using Point2 = std::array<Arb, 2>;
struct Hessian2 {
  Arb xx, xy, yy;
};
template <class Grad, class Hess>
Point2 concave_peak(Point2 box, Grad grad, Hess hes) {
  auto [x, y, z] = hes(box);
  require(x < 0 && x * z - y * y > 0, "Sylvester");
  Point2 c{mid(box[0]), mid(box[1])};
  auto [u, v, w] = hes(c);
  auto [g, h] = grad(c);
  Arb det = u * w - v * v;
  Arb a = mid(w / det), b = mid(-v / det), d = mid(u / det);
  require((a * d - b * b).disjoint_from_zero(), "singular peak preconditioner");
  Arb dx = box[0] - c[0], dy = box[1] - c[1];
  Point2 k{
      c[0] - a * g - b * h + (1 - a * x - b * y) * dx - (a * y + b * z) * dy,
      c[1] - b * g - d * h - (b * x + d * y) * dx + (1 - b * y - d * z) * dy};
  require(box[0].strictly_contains(k[0]) && box[1].strictly_contains(k[1]),
          "peak Krawczyk");
  return k;
}
// For each parameter x, seek m in [lo,hi] with a_i(x)*m + b_i(x)>0.
// Uniform witnesses on cells prove feasibility. A failed necessary test at
// a single exact parameter proves obstruction.
enum class Feasibility { feasible, obstructed, unknown };
template <class Rows>
Feasibility multiplier(Arb domain, Arb lo, Arb hi, Rows rows,
                       unsigned depth = 12) {
  require(domain.finite() && lo < hi && arb_is_exact(lo.v) &&
              arb_is_exact(hi.v) && depth <= 48,
          "multiplier domain");
  auto test = [&](Arb x, bool necessary) {
    Arb l = lo, r = hi;
    for (auto [a, b] : rows(x)) {
      require(a.finite() && b.finite(), "invalid inequality");
      if (a > 0) {
        Arb t = necessary ? lower(-b / a) : upper(-b / a);
        if (l < t)
          l = t;
      } else if (a < 0) {
        Arb t = necessary ? upper(-b / a) : lower(-b / a);
        if (t < r)
          r = t;
      } else {
        auto value = a * hull(lo, hi) + b;
        if (arb_is_nonpositive(value.v))
          return false;
        if (!necessary && !(value > 0))
          return false;
      }
    }
    return l < r;
  };
  auto visit = [&](auto &&self, Arb x, unsigned left) -> Feasibility {
    if (test(x, false))
      return Feasibility::feasible;
    if (domain.contains(mid(x)) && !test(mid(x), true))
      return Feasibility::obstructed;
    if (!left)
      return Feasibility::unknown;
    auto a = self(self, hull(lower(x), mid(x)), left - 1);
    if (a == Feasibility::obstructed)
      return a;
    auto b = self(self, hull(mid(x), upper(x)), left - 1);
    return b == Feasibility::feasible ? a : b;
  };
  return visit(visit, domain, depth);
}
} // namespace grproof
