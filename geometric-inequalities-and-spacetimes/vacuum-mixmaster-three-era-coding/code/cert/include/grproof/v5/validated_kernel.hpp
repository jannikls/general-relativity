#pragma once

// Mathematical contracts and derivations are in engines_docs/V5_KERNEL.md.
#include <gmpxx.h>
#include <flint/acb_calc.h>
#include <grproof/arb_core.hpp>
#include <utility>

namespace grproof::v5::kernel {

inline void positive_point(const Arb &x, const char *why) {
  require(x > 0 && arb_is_exact(x.v), why);
}
inline Arb norm(const Acb &x) {
  require(x.finite(), "nonfinite complex input");
  return upper(abs(x));
}

// Dual complex numbers. Derivatives can be in parameter, initial data or both.
struct Jet {
  Acb value, tangent{};
  friend Jet operator+(const Jet &a, const Jet &b) {
    return {a.value + b.value, a.tangent + b.tangent};
  }
  friend Jet operator*(const Jet &a, const Jet &b) {
    return {a.value * b.value, a.tangent * b.value + a.value * b.tangent};
  }
  Arb bound() const { return norm(value) + norm(tangent); }
};

struct Term {
  size_t equation;
  Jet coefficient;
  unsigned time_power;
  std::vector<size_t> factors; // Empty, linear or quadratic.
};
struct Step {
  std::vector<Jet> end;
  Arb lipschitz, image, remainder;
};

// y'_i = sum c t^k product(y_j), on the disk centered at the current time.
// A polynomial vector field of higher degree can be quadratized first.
inline Step step(const std::vector<Jet> &initial, const std::vector<Term> &rhs,
                 Acb h, Arb disk, Arb tube, unsigned order) {
  positive_point(disk, "time disk");
  positive_point(tube, "state tube");
  require(!initial.empty() && initial.size() <= 1024 && order && order <= 4096,
          "step dimensions");
  Arb q = norm(h) / disk;
  require(q < 1, "step outside disk");
  std::vector<Arb> f(initial.size()), df(initial.size());
  for (const auto &t : rhs) {
    size_t i = t.equation;
    auto d = static_cast<unsigned>(t.factors.size());
    require(i < f.size() && t.time_power <= 4096 && t.factors.size() <= 2,
            "invalid monomial");
    for (auto k : t.factors)
      require(k < f.size(), "invalid factor");
    Arb c = t.coefficient.bound() * power(disk, t.time_power);
    f[i] = f[i] + c * power(tube, d);
    if (d)
      df[i] = df[i] + c * d * power(tube, d - 1);
  }
  Step out{initial, 0, 0, upper(tube * power(q, order + 1) / (1 - q))};
  std::vector<std::vector<Jet>> a(initial.size(), std::vector<Jet>(order + 1));
  for (size_t i = 0; i < initial.size(); ++i) {
    Arb image = upper(initial[i].bound() + disk * f[i]);
    Arb lip = upper(disk * df[i]);
    require(image < tube, "Picard image");
    require(lip < 1, "Picard contraction");
    out.image = std::max(out.image, image);
    out.lipschitz = std::max(out.lipschitz, lip);
    a[i][0] = initial[i];
  }
  for (unsigned n = 0; n < order; ++n) {
    for (const auto &t : rhs) {
      if (n < t.time_power)
        continue;
      unsigned j = n - t.time_power;
      const auto &v = t.factors;
      Jet s{};
      if (v.empty()) {
        if (j == 0)
          s.value = 1;
      } else if (v.size() == 1) {
        s = a[v[0]][j];
      } else {
        for (unsigned k = 0; k <= j; ++k)
          s = s + a[v[0]][k] * a[v[1]][j - k];
      }
      auto &b = a[t.equation][n + 1];
      b = b + t.coefficient * s;
    }
    for (auto &row : a)
      row[n + 1] = row[n + 1] * Jet{Acb(1) / Acb(n + 1)};
  }
  for (size_t i = 0; i < initial.size(); ++i) {
    Jet y = a[i].back();
    for (unsigned n = order; n > 0; --n)
      y = a[i][n - 1] + y * Jet{h};
    out.end[i] = {inflate(y.value, out.remainder), inflate(y.tangent, out.remainder)};
  }
  return out;
}

// Outgoing scalar Schwarzschild solution normalized to one at infinity.
// (r^2-2r) z'' + (2+2iw r^2) z' - (ell(ell+1)+2/r) z = 0.
// Coefficients are scaled by R^-n. The two uncancelled rows drive a
// Volterra contraction for the remainder on the entire real ray r >= R.
struct Outgoing {
  Acb value, derivative;
  Arb defect, margin, remainder;
};
inline Outgoing outgoing_scalar(int ell, Arb w, Arb R, int N) {
  require(ell >= 0 && ell <= 8192 && w > 0 && R > 2 && N >= 1 && N <= 4096,
          "outgoing data");
  Arb L = ell * (ell + 1), q = 1 - 2 / R;
  Arb margin = q * q * N * (N + 1) - (L + 2 / R);
  require(margin > 0, "Volterra contraction");
  Acb prev, a = 1, z = 1, dz;
  Arb defect = 0;
  for (int n = 0; n <= N + 1; ++n) {
    Acb row = Acb(n * (n + 1) - L) * a - Acb(2 * n * n / R) * prev;
    Acb next;
    if (n < N) {
      next = row / Acb(0, 2 * w * (n + 1) * R);
      z = z + next;
      dz = dz - Acb(Arb(n + 1) / R) * next;
    } else {
      defect = defect + norm(row);
    }
    prev = a;
    a = next;
  }
  Arb e = upper(defect / margin);
  return {inflate(z, e), inflate(dz, upper(N * e / R)), defect, margin, e};
}

// sup error on |z| <= radius, including discarded cross terms.
class TaylorModel {
  std::vector<Acb> c;
  Arb radius_, error_;
  void compatible(const TaylorModel &b) const {
    require(c.size() == b.c.size() && arb_equal(radius_.v, b.radius_.v),
            "different Taylor domains");
  }
  Arb majorant(size_t start) const {
    Arb m = 0;
    for (size_t i = c.size(); i > start; --i)
      m = m * radius_ + norm(c[i - 1]);
    return upper(m * power(radius_, static_cast<unsigned>(start)));
  }

public:
  TaylorModel(std::vector<Acb> p, Arb r, Arb e = 0)
      : c(std::move(p)), radius_(r), error_(e) {
    positive_point(r, "Taylor radius");
    require(!c.empty() && c.size() <= 4097 && e.finite() && arb_is_nonnegative(e.v),
            "Taylor model data");
    for (const auto &x : c)
      require(x.finite(), "Taylor coefficient");
    error_ = upper(e);
  }
  Arb remainder() const { return error_; }
  Acb eval(const Acb &z) const {
    require(arb_le(norm(z).v, radius_.v), "Taylor evaluation outside disk");
    Acb s = c.back();
    for (size_t i = c.size() - 1; i; --i)
      s = s * z + c[i - 1];
    return inflate(s, error_);
  }
  TaylorModel operator+(const TaylorModel &b) const {
    compatible(b);
    auto p = c;
    for (size_t i = 0; i < c.size(); ++i)
      p[i] = p[i] + b.c[i];
    return {p, radius_, error_ + b.error_};
  }
  TaylorModel operator*(const TaylorModel &b) const {
    compatible(b);
    AcbPoly a1, b1, prod;
    for (size_t i = 0; i < c.size(); ++i) {
      acb_poly_set_coeff_acb(a1.v, i, c[i].v);
      acb_poly_set_coeff_acb(b1.v, i, b.c[i].v);
    }
    acb_poly_mul(prod.v, a1.v, b1.v, precision);
    std::vector<Acb> p(c.size());
    Arb e = 0;
    for (size_t i = 2 * c.size() - 1; i > 0; --i) {
      Acb x;
      acb_poly_get_coeff_acb(x.v, prod.v, i - 1);
      e = e * radius_;
      if (i > c.size())
        e = e + norm(x);
      else
        p[i - 1] = x;
    }
    e = e + majorant(0) * b.error_ + error_ * (b.majorant(0) + b.error_);
    return {p, radius_, e};
  }
  TaylorModel reciprocal() const {
    Arb gap = abs(c.front()) - majorant(1) - error_;
    require(gap > 0, "Taylor reciprocal pole");
    std::vector<Acb> b(c.size());
    b[0] = 1 / c[0];
    for (size_t i = 1; i < c.size(); ++i) {
      Acb x;
      for (size_t k = 1; k <= i; ++k)
        x = x + c[k] * b[i - k];
      b[i] = -x / c[0];
    }
    auto residual = (*this) * TaylorModel(b, radius_);
    residual.c[0] = residual.c[0] - 1;
    return {b, radius_, (residual.majorant(0) + residual.error_) / gap};
  }
};

// Rational identities. No interval membership test can certify divisibility.
using Q = mpq_class;
using Polynomial = std::vector<Q>; // ascending powers
inline void normalize(Polynomial &p) {
  for (auto &q : p) {
    require(q.get_den() != 0, "zero rational denominator");
    q.canonicalize();
  }
}
inline void trim(Polynomial &p) {
  while (!p.empty() && p.back() == 0)
    p.pop_back();
}
inline Polynomial product(Polynomial a, Polynomial b) {
  normalize(a);
  normalize(b);
  if (a.empty() || b.empty())
    return {};
  Polynomial out(a.size() + b.size() - 1);
  for (size_t i = 0; i < a.size(); ++i)
    for (size_t j = 0; j < b.size(); ++j)
      out[i + j] += a[i] * b[j];
  trim(out);
  return out;
}
inline Polynomial exact_quotient(Polynomial a, Polynomial b) {
  normalize(a);
  normalize(b);
  trim(a);
  trim(b);
  require(!b.empty(), "zero polynomial divisor");
  Polynomial q(a.size() < b.size() ? 0 : a.size() - b.size() + 1);
  while (a.size() >= b.size()) {
    size_t k = a.size() - b.size();
    q[k] = a.back() / b.back();
    for (size_t j = 0; j < b.size(); ++j)
      a[k + j] -= q[k] * b[j];
    trim(a);
  }
  require(a.empty(), "nonzero rational remainder");
  return q;
}

// A closed expression language makes the analytic obligation enforceable.
// For order=1, every subexpression must be analytic on the entire input box.
// For order=0 the same stronger contract is used, including branch exclusion.
class Analytic {
public:
  enum class Op { input, constant, add, multiply, quotient, exp, log, sqrt, sin, cos };

private:
  struct Node {
    Op op;
    Acb value;
    size_t a, b;
  };
  std::vector<Node> nodes{{Op::input, {}, 0, 0}};

public:
  size_t constant(Acb x) {
    require(x.finite(), "analytic constant");
    nodes.push_back({Op::constant, x, 0, 0});
    return nodes.size() - 1;
  }
  size_t append(Op op, size_t a, size_t b = 0) {
    require(a < nodes.size() && b < nodes.size() && op >= Op::add &&
                op <= Op::cos, "analytic DAG edge");
    nodes.push_back({op, {}, a, b});
    return nodes.size() - 1;
  }
  std::optional<Acb> enclose(const Acb &z, slong order) const {
    require(order == 0 || order == 1, "analytic order");
    std::vector<Acb> v(nodes.size());
    for (size_t i = 0; i < nodes.size(); ++i) {
      const auto &n = nodes[i];
      Acb &y = v[i];
      const Acb &a = v[n.a], &b = v[n.b];
      switch (n.op) {
      case Op::input: y = z; break;
      case Op::constant: y = n.value; break;
      case Op::add: y = a + b; break;
      case Op::multiply: y = a * b; break;
      case Op::quotient:
        if (!b.disjoint_from_zero())
          return {};
        y = a / b;
        break;
      case Op::exp: acb_exp(y.v, a.v, precision); break;
      case Op::log:
      case Op::sqrt:
        if (!(a.re() > 0 || a.im().disjoint_from_zero()))
          return {};
        if (n.op == Op::log)
          acb_log(y.v, a.v, precision);
        else
          acb_sqrt(y.v, a.v, precision);
        break;
      case Op::sin: acb_sin(y.v, a.v, precision); break;
      case Op::cos: acb_cos(y.v, a.v, precision); break;
      }
      if (!y.finite())
        return {};
    }
    return v.back();
  }
};

// Chebyshev interpolation at the N roots of T_N. A single analytic box
// covers the closed Bernstein ellipse, including its interior. Aliasing
// T_k at these nodes has uniform norm at most one on the real interval.
struct Interpolation {
  Acb value;
  Arb sup_bound, error;
};
inline Interpolation interpolate(const Analytic &f, Arb x, Arb rho, int n) {
  require(rho > 1 && n >= 1 && n <= 8192 && x.finite() &&
              arb_le(abs(x).v, Arb(1).v), "interpolation data");
  Arb a = (rho + 1 / rho) / 2, b = (rho - 1 / rho) / 2;
  auto enclosure = f.enclose(Acb(hull(-a, a), hull(-b, b)), 1);
  require(enclosure.has_value(), "Bernstein analyticity");
  Arb M = norm(*enclosure), tail = upper(4 * M / ((rho - 1) * power(rho, n - 1)));
  // Evaluate (T_n(x)-T_n(t))/(x-t) by a nonsingular recurrence that
  // also covers x exactly equal to a node t. Here t is a root, so
  // the quotient divided by T_n'(t) is the corresponding cardinal.
  Acb sum;
  for (int j = 0; j < n; ++j) {
    Arb t, s, theta = Arb(2 * j + 1) / (2 * n);
    arb_sin_cos_pi(s.v, t.v, theta.v, precision);
    auto y = f.enclose(Acb(t), 1);
    require(y.has_value(), "interpolation node");
    Arb d0 = 0, d1 = 1, t0 = 1, t1 = t;
    for (int k = 1; k < n; ++k) {
      Arb d2 = 2 * (x * d1 + t1) - d0, t2 = 2 * t * t1 - t0;
      d0 = d1;
      d1 = d2;
      t0 = t1;
      t1 = t2;
    }
    sum = sum + *y * Acb((j % 2 ? -s : s) * d1 / n);
  }
  return {inflate(sum, tail), M, tail};
}

namespace detail {
struct Integrand {
  const Analytic &expression;
  std::exception_ptr error;
  size_t disks = 0;
  static int callback(acb_ptr out, const acb_t in, void *ctx, slong order,
                      slong bits) noexcept {
    auto &state = *static_cast<Integrand *>(ctx);
    try {
      Precision p(bits);
      Acb z;
      acb_set(z.v, in);
      if (auto y = state.expression.enclose(z, order)) {
        acb_set(out, y->v);
        state.disks += order == 1;
        return 0;
      }
    } catch (...) {
      state.error = std::current_exception();
    }
    acb_indeterminate(out);
    return 0;
  }
};
} // namespace detail

struct Integral {
  Acb value;
  size_t analytic_boxes;
};
inline Integral integrate(const Analytic &f, Acb a, Acb b, slong goal) {
  require(goal >= 8 && goal < precision && a.finite() && b.finite(),
          "integration goal");
  require(f.enclose(a, 1) && f.enclose(b, 1), "nonanalytic endpoint");
  detail::Integrand ctx{f, {}};
  acb_calc_integrate_opt_t opt;
  acb_calc_integrate_opt_init(opt);
  opt->eval_limit = 200000;
  mag_t tol;
  mag_init(tol);
  mag_set_ui_2exp_si(tol, 1, -goal);
  Acb result;
  int status = acb_calc_integrate(result.v, detail::Integrand::callback, &ctx,
                                  a.v, b.v, goal, tol, opt, precision);
  mag_clear(tol);
  if (ctx.error)
    std::rethrow_exception(ctx.error);
  require(status == 0 && result.finite() && ctx.disks, "uncertified integral");
  return {result, ctx.disks};
}

// Store the actual interior and boundary covers as part of the proof object.
struct ZeroCount {
  struct Edge {
    Acb start, end, image;
    Arb angle;
  };
  slong zeros = 0;
  Arb turns;
  std::vector<Acb> interior;
  std::vector<Edge> boundary;
};

inline ZeroCount count_zeros(const Analytic &f, Acb lo, Acb hi,
                             size_t budget = 8192) {
  require(acb_is_exact(lo.v) && acb_is_exact(hi.v) && lo.re() < hi.re() &&
              lo.im() < hi.im(), "zero-count rectangle");
  ZeroCount out;
  auto visit = [&](auto &self, Acb a, Acb b, unsigned depth) -> void {
    require(budget > 0 && depth <= 32, "pole-free cover");
    --budget;
    Acb box = hull(a, b);
    if (f.enclose(box, 1)) {
      out.interior.push_back(box);
      return;
    }
    Acb c = mid((a + b) / 2);
    require(c.re() > a.re() && c.re() < b.re() && c.im() > a.im() &&
                c.im() < b.im(), "interior subdivision");
    self(self, a, c, depth + 1);
    self(self, Acb(c.re(), a.im()), Acb(b.re(), c.im()), depth + 1);
    self(self, c, b, depth + 1);
    self(self, Acb(a.re(), c.im()), Acb(c.re(), b.im()), depth + 1);
  };
  visit(visit, lo, hi, 0);
  auto edge = [&](auto &self, Acb a, Acb b, unsigned depth) -> void {
    require(budget > 0 && depth <= 32, "boundary separation");
    --budget;
    auto tube = f.enclose(hull(a, b), 1);
    if (tube && tube->disjoint_from_zero()) {
      auto l = f.enclose(a, 1), r = f.enclose(b, 1);
      if (l && l->disjoint_from_zero() && r && r->disjoint_from_zero()) {
        Acb ratio = *r / *l;
        if (ratio.re() > 0 || ratio.im().disjoint_from_zero()) {
          Arb angle;
          acb_arg(angle.v, ratio.v, precision);
          out.turns = out.turns + angle;
          out.boundary.push_back({a, b, *tube, angle});
          return;
        }
      }
    }
    // Preserve the fixed coordinate exactly on horizontal/vertical edges.
    Acb m(arb_equal(a.re().v, b.re().v) ? a.re() : mid((a.re() + b.re()) / 2),
          arb_equal(a.im().v, b.im().v) ? a.im() : mid((a.im() + b.im()) / 2));
    self(self, a, m, depth + 1);
    self(self, m, b, depth + 1);
  };
  Acb se(hi.re(), lo.im()), nw(lo.re(), hi.im());
  edge(edge, lo, se, 0);
  edge(edge, se, hi, 0);
  edge(edge, hi, nw, 0);
  edge(edge, nw, lo, 0);
  out.turns = out.turns / (2 * pi());
  Integer winding;
  require(out.turns.finite() && arb_get_unique_fmpz(winding.v, out.turns.v) &&
              fmpz_fits_si(winding.v) && fmpz_sgn(winding.v) >= 0,
          "uncertified winding");
  out.zeros = fmpz_get_si(winding.v);
  return out;
}

// Real self-adjoint half-line band with compact resolvent.
// D_j=j(j+1), j>=max(2,m). V=offset + linear*U + quadratic*U^2
// plus optional symmetric Toeplitz off-diagonals. U is multiplication
// by cos(theta) in the spin -2 basis. Only the row bound ||U||<=3
// (each of its three entries has modulus <=1) is needed here.
struct Eigenpair {
  Arb eigenvalue, schur_bound, residual, separation;
  std::vector<Arb> trial;
  Arb error, graph_error; // l2 error, l2 norm of D times the error.
  Arb component(size_t i) const {
    return inflate(i < trial.size() ? trial[i] : Arb(0), error);
  }
};

class Band {
  int n, width, base;
  Arb perturbation, coupling_sq;
  std::vector<std::vector<Arb>> diagonals;
  Arb entry(int i, int j) const {
    if (i < j)
      std::swap(i, j);
    return i - j > width ? Arb(0) : diagonals[i][i - j];
  }

  // Inertia of the finite section minus x and a terminal rank-width shift.
  int inertia(Arb x, Arb shift) const {
    auto a = diagonals;
    int negative = 0;
    for (int i = n - 1; i >= 0; --i) {
      Arb p = a[i][0] - x;
      if (i >= n - width)
        p = p - shift;
      require(p.disjoint_from_zero(), "band pivot");
      negative += p < 0;
      int first = std::max(0, i - width);
      for (int j = first; j < i; ++j) {
        Arb t = a[i][i - j] / p;
        for (int k = first; k <= j; ++k)
          a[j][j - k] = a[j][j - k] - t * a[i][i - k];
      }
    }
    return negative;
  }

public:
  Band(int size, int m, Arb offset, Arb linear, Arb quadratic,
       const std::vector<Arb> &toeplitz = {})
      : n(size), base(std::max(2, m)) {
    require(m >= 0 && m <= 8192 && n >= 2 && n <= 1024 &&
                toeplitz.size() <= 16 && toeplitz.size() < static_cast<size_t>(n),
            "band dimensions");
    width = std::max(arb_is_zero(quadratic.v) ? 1 : 2,
                     static_cast<int>(toeplitz.size()));
    perturbation = abs(offset) + 3 * abs(linear) + 9 * abs(quadratic);
    for (const Arb &t : toeplitz)
      perturbation = perturbation + 2 * abs(t);
    require(perturbation.finite(), "band coefficients");
    auto u = [m](int j) {
      Arb s = j * j;
      return sqrt((s - 4) * (s - m * m) / (s * (4 * s - 1)));
    };
    auto v = [m](int j) { return Arb(2 * m) / (j * (j + 1)); };
    for (int i = 0; i < n + width; ++i) {
      int j = base + i;
      Arb a = u(j), b = u(j + 1), w = v(j);
      std::vector<Arb> row(width + 1);
      row[0] = j * (j + 1) + offset + linear * w +
               quadratic * (w * w + a * a + b * b);
      if (i >= 1)
        row[1] = a * (linear + quadratic * (v(j - 1) + w));
      if (i >= 2 && width >= 2)
        row[2] = quadratic * a * u(j - 1);
      for (size_t k = 0; k < toeplitz.size(); ++k)
        row[k + 1] = row[k + 1] + toeplitz[k];
      diagonals.push_back(row);
    }
    for (int i = n; i < n + width; ++i)
      for (int j = i - width; j < n; ++j)
        coupling_sq = coupling_sq + power(upper(abs(entry(i, j))), 2);
  }

  Arb schur(Arb x) const {
    Arb gap = (base + n) * (base + n + 1) - perturbation - x;
    require(gap > 0, "tail gap");
    return upper(coupling_sq / gap);
  }

  Arb bracket(int index, Arb lo, Arb hi, Arb cutoff) const {
    require(index >= 0 && index < n && lo < hi && hi < cutoff, "bracket data");
    Arb tau = schur(cutoff);
    require(inertia(lo, tau) == index && inertia(hi, 0) == index + 1,
            "infinite Schur bracket");
    return tau;
  }

  // outer_lo and outer_hi isolate index (zero based), including a verified
  // gap to the complement. The midpoint of the finite bisection only
  // predicts the eigenpair. Both infinite endpoint inequalities are checked.
  Eigenpair eigen(int index, Arb outer_lo, Arb outer_hi, unsigned bits) const {
    require(index >= 0 && index < n && outer_lo < outer_hi &&
                arb_is_exact(outer_lo.v) && arb_is_exact(outer_hi.v) &&
                bits >= 8 && bits + 16UL < static_cast<unsigned long>(precision),
            "eigen search");
    Arb tau = schur(outer_hi);
    for (const auto &s : {Arb(0), tau})
      require(inertia(outer_lo, s) == index && inertia(outer_hi, s) == index + 1,
              "spectral isolation");
    Arb lo = outer_lo, hi = outer_hi;
    for (unsigned j = 0; j < bits; ++j) {
      Arb z = mid((lo + hi) / 2);
      require(lo < z && z < hi, "spectral resolution");
      if (inertia(z, 0) <= index)
        lo = z;
      else
        hi = z;
    }
    require(inertia(lo, tau) == index && inertia(hi, 0) == index + 1,
            "infinite Schur bracket");
    Arb x = mid((lo + hi) / 2), enclosure = hull(lo, hi);
    Arb sep = std::min(lower(x - outer_lo), lower(outer_hi - x));
    require(sep > 0, "spectral gap");

    // Force the trial coordinate at index to 1. Its residual, including
    // every omitted row that meets the support, certifies the result.
    ArbMat a(n, n), b(n, 1), y(n, 1);
    for (int i = 0; i < n; ++i) {
      b.set(i, 0, i == index ? Arb(1) : -entry(i, index));
      for (int j = std::max(0, i - width); j <= std::min(n - 1, i + width); ++j) {
        Arb t = entry(i, j) - (i == j ? x : Arb(0));
        if (i == index || j == index)
          t = i == j ? 1 : 0;
        a.set(i, j, t);
      }
    }
    require(arb_mat_solve(y.v, a.v, b.v, precision), "pinned solve");
    std::vector<Arb> c(n);
    Arb norm_sq = 0;
    for (int i = 0; i < n; ++i) {
      c[i] = mid(y(i, 0));
      norm_sq = norm_sq + c[i] * c[i];
    }
    Arb scale = sqrt(norm_sq);
    for (auto &t : c)
      t = t / scale;
    Arb residual_sq = 0;
    for (int i = 0; i < n + width; ++i) {
      Arb r = i < n ? -x * c[i] : Arb(0);
      for (int j = std::max(0, i - width); j <= std::min(n - 1, i + width); ++j)
        r = r + entry(i, j) * c[j];
      residual_sq = residual_sq + power(upper(abs(r)), 2);
    }
    Arb residual = upper(sqrt(residual_sq));
    Arb e = upper(sqrt(Arb(2)) * residual / sep);
    require(e < 1 && c[index] > e, "eigenvector sign");
    Arb graph = upper(residual + abs(enclosure - x) + (abs(x) + perturbation) * e);
    return {enclosure, tau, residual, sep, c, e, graph};
  }
};

} // namespace grproof::v5::kernel
