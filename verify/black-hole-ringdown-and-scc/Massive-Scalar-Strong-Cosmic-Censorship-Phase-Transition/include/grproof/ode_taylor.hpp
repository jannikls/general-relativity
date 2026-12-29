#pragma once
#include "arb_core.hpp"

namespace grproof {
// Truncated ordinary power series. Missing higher coefficients of constants are
// zero.
struct Jet {
  std::vector<Arb> c;
  Jet(Arb a = 0) : c{a} {}
  template <std::floating_point T> Jet(T) = delete;
  Jet(slong a) : Jet(Arb(a)) {}
  Arb at(size_t k) const { return k < c.size() ? c[k] : Arb(); }
  friend Jet operator+(const Jet &a, const Jet &b) {
    Jet y;
    y.c.resize(std::max(a.c.size(), b.c.size()));
    for (size_t i = 0; i < y.c.size(); ++i)
      y.c[i] = a.at(i) + b.at(i);
    return y;
  }
  friend Jet operator-(Jet a) {
    for (auto &x : a.c)
      x = -x;
    return a;
  }
  friend Jet operator-(const Jet &a, const Jet &b) { return a + (-b); }
  friend Jet operator*(const Jet &a, const Jet &b) {
    Jet y;
    y.c.resize(std::max(a.c.size(), b.c.size()));
    for (size_t i = 0; i < a.c.size(); ++i)
      for (size_t j = 0; j < b.c.size() && i + j < y.c.size(); ++j)
        arb_addmul(y.c[i + j].v, a.c[i].v, b.c[j].v, precision);
    return y;
  }
  friend Jet operator/(const Jet &a, const Jet &b) {
    Jet y;
    y.c.resize(std::max(a.c.size(), b.c.size()));
    for (size_t i = 0; i < y.c.size(); ++i) {
      Arb z = a.at(i);
      for (size_t j = 1; j <= i && j < b.c.size(); ++j)
        z = z - b.c[j] * y.c[i - j];
      y.c[i] = z / b.c[0];
    }
    return y;
  }
};
template <size_t N> struct Variation {
  Jet value;
  std::array<Jet, N> d{};
  Variation() = default;
  template <std::floating_point T> Variation(T) = delete;
  Variation(slong a) : value(a) {}
  Variation(Arb a) : value(a) {}
  Variation(Jet a) : value(std::move(a)) {}
  friend Variation operator+(const Variation &a, const Variation &b) {
    Variation y(a.value + b.value);
    for (size_t i = 0; i < N; ++i)
      y.d[i] = a.d[i] + b.d[i];
    return y;
  }
  friend Variation operator-(Variation a) {
    a.value = -a.value;
    for (auto &x : a.d)
      x = -x;
    return a;
  }
  friend Variation operator-(const Variation &a, const Variation &b) {
    return a + (-b);
  }
  friend Variation operator*(const Variation &a, const Variation &b) {
    Variation y(a.value * b.value);
    for (size_t i = 0; i < N; ++i)
      y.d[i] = a.d[i] * b.value + a.value * b.d[i];
    return y;
  }
  friend Variation operator/(const Variation &a, const Variation &b) {
    Variation y(a.value / b.value);
    for (size_t i = 0; i < N; ++i)
      y.d[i] = (a.d[i] - y.value * b.d[i]) / b.value;
    return y;
  }
};
template <size_t N> struct Flow {
  std::array<Arb, N> state;
  ArbMat df{N, N};
  size_t steps = 0, halvings = 0;
  Arb max_local_remainder;
};
// Taylor-Lagrange coefficient of order p+1 is recomputed over a strict
// Picard tube of the augmented system. Rational RHS must be regular there.
template <size_t N, class RHS>
Flow<N> integrate(RHS rhs, std::array<Arb, N> initial, Arb start, Arb finish,
                  Arb tolerance, unsigned order = 16, size_t budget = 10000) {
  static_assert(N >= 1 && N <= 32);
  require(order >= 2 && order <= 128 && tolerance > 0 && start.finite() &&
              finish.finite() && arb_is_exact(start.v) &&
              arb_is_exact(finish.v),
          "integration controls");
  constexpr size_t M = N * (N + 1);
  using State = std::array<Arb, M>;
  using Series = std::array<Jet, M>;
  using V = Variation<N>;
  State y{};
  for (size_t i = 0; i < N; ++i) {
    y[i] = initial[i];
    y[N + i * N + i] = 1;
  }
  auto expand = [&](Arb t, const State &base, unsigned degree) {
    Series s;
    for (size_t i = 0; i < M; ++i)
      s[i] = Jet(base[i]);
    Jet time(t);
    for (unsigned k = 0; k < degree; ++k) {
      time.c.resize(k + 1);
      if (k)
        time.c[1] = 1;
      std::array<V, N> u;
      for (size_t i = 0; i < N; ++i) {
        u[i].value = s[i];
        for (size_t j = 0; j < N; ++j)
          u[i].d[j] = s[N + i * N + j];
      }
      std::array<V, N> f = rhs(V(time), u);
      for (size_t i = 0; i < N; ++i) {
        s[i].c.push_back(f[i].value.at(k) / (k + 1));
        for (size_t j = 0; j < N; ++j)
          s[N + i * N + j].c.push_back(f[i].d[j].at(k) / (k + 1));
      }
    }
    return s;
  };
  Flow<N> result;
  Arb t = start, h = finish - start;
  while (!arb_equal(t.v, finish.v)) {
    require(budget > 0, "step budget");
    --budget;
    Arb left = finish - t;
    if (abs(h) > abs(left))
      h = left;
    require(arb_is_exact(h.v) && h.disjoint_from_zero(),
            "need exact dyadic step");
    auto s = expand(t, y, order);
    bool accepted = false;
    for (unsigned trial = 0; trial < 80; ++trial) {
      Arb span = hull(0, h), times = t + span;
      State tube = y, err;
      try {
        // Widen the initial Euler predictor until it is mapped strictly inside.
        bool included = false;
        for (unsigned it = 0; it < 10 && !included; ++it) {
          auto first = expand(times, tube, 1);
          included = true;
          for (size_t i = 0; i < M; ++i) {
            Arb drift = span * first[i].c[1];
            if (!tube[i].strictly_contains(y[i] + drift)) {
              included = false;
              tube[i] = inflate(y[i], upper(2 * abs(drift) + tolerance));
            }
          }
        }
        require(included, "Picard inclusion");
        auto bounds = expand(times, tube, order + 1);
        Arb scale = power(abs(h), order + 1);
        for (size_t i = 0; i < M; ++i) {
          err[i] = upper(abs(bounds[i].c.back()) * scale);
          require(err[i] < tolerance, "Taylor remainder");
        }
      } catch (const std::domain_error &) {
        h = h / 2;
        ++result.halvings;
        continue;
      }
      for (size_t i = 0; i < M; ++i) {
        Arb value = s[i].c.back();
        for (unsigned k = order; k > 0; --k)
          value = value * h + s[i].c[k - 1];
        y[i] = inflate(value, err[i]);
        if (err[i] > result.max_local_remainder)
          result.max_local_remainder = err[i];
      }
      t = t + h;
      require(arb_is_exact(t.v), "inexact step endpoint");
      ++result.steps;
      h = h * 2;
      accepted = true;
      break;
    }
    require(accepted, "step subdivision failed");
  }
  for (size_t i = 0; i < N; ++i) {
    result.state[i] = y[i];
    for (size_t j = 0; j < N; ++j)
      result.df.set(i, j, y[N + i * N + j]);
  }
  return result;
}

struct Frobenius {
  Arb value, derivative, value_error, derivative_error;
};
// x²A(x)u'' + x p(x)u' + q(x)u=0, polynomial p,q in increasing powers.
// The indicial exponent rho is integral. The leading coefficient is 1.
inline Frobenius frobenius(std::vector<Arb> p, std::vector<Arb> q, slong rho,
                           Arb x, Arb R, unsigned n, std::vector<Arb> A = {1}) {
  size_t d = std::max({A.size(), p.size(), q.size()});
  require(d && n >= d && n <= 100000 && rho >= -100000 && rho <= 100000 &&
              x > 0 && x < R,
          "Frobenius controls");
  A.resize(d);
  require(arb_is_one(A[0].v), "normalize leading term");
  p.resize(d);
  q.resize(d);
  auto I = [&](Arb m) { return m * (m - 1) + p[0] * m + q[0]; };
  auto zero = I(rho);
  require(arb_is_zero(zero.v), "indicial equation");
  std::vector<Arb> a(n + 1);
  a[0] = 1;
  for (unsigned i = 1; i <= n; ++i) {
    Arb m = Arb(i) + rho;
    for (size_t j = 1; j < d && j <= i; ++j) {
      Arb l = m - static_cast<slong>(j);
      a[i] = a[i] - (A[j] * l * (l - 1) + p[j] * l + q[j]) * a[i - j];
    }
    a[i] = a[i] / I(m);
  }
  // Divide the recurrence by m². For m>=m0>=d, |m-j|<=m.
  Arb m0 = Arb(n) + rho + 1;
  require(m0 > static_cast<slong>(d) - 1, "tail index");
  Arb denom = 1 - abs(p[0] - 1) / m0 - abs(q[0]) / (m0 * m0), weight;
  for (size_t j = 1; j < d; ++j)
    weight = weight +
             power(R, j) * (abs(A[j]) + abs(p[j]) / m0 + abs(q[j]) / (m0 * m0));
  require(weight < denom, "Frobenius majorant");
  Arb M;
  for (size_t i = n + 1 - d; i <= n; ++i) {
    Arb bound = upper(abs(a[i]) * power(R, i));
    if (bound > M)
      M = bound;
  }
  Arb v, der;
  for (slong i = n; i >= 0; --i) {
    v = v * x + a[i];
    der = der * x + a[i] * (i + rho);
  }
  Arb factor = rho < 0 ? 1 / power(x, -rho) : power(x, rho);
  Arb r = x / R, err = upper(factor * M * power(r, n + 1) / (1 - r));
  Arb derr = upper(err * (m0 + r / (1 - r)) / x);
  return {inflate(factor * v, err), inflate(factor * der / x, derr), err, derr};
}
} // namespace grproof
