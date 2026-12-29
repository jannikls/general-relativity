#pragma once
#include "arb_core.hpp"

namespace grproof {
// alpha = (n+1)(n+B), diagonal = V-2n²-n(1+B+E+S), G=n²+nE+F.
struct Leaver {
  Acb B, V, E, F, S;
  // Invariant disks about 1-s/sqrt(n), radius K/n. See “Two implementations of the analytic test” in the paper.
  std::pair<Acb, Arb> tail(slong N) const {
    require(N >= 2 && S.re() > 0, "tail branch");
    Acb A = B + 1, s = sqrt(S), L = E + S, J = -V - B;
    Arb X = 1 / sqrt(Arb(N)), f = abs(A) + abs(B) * X * X,
        g = abs(E) + abs(F) * X * X, m = 1 + f * X * X;
    Arb y = s.re() - abs(s) * abs(s) * X / 2;
    Arb z = s.re() - X * (abs(L) + abs(A * s) * X + abs(J) * X * X +
                          abs(B * s) * X * X * X + m * abs(s) * X / 2);
    Arb eta = abs(s * (L - A)) +
              X * (abs(F - J + A * s * s) +
                   X * (abs(s * (J - B)) + X * abs(B * s * s))) +
              m * abs(s) / 2;
    Arb K = upper(2 * eta / (z + y)), h = z - K * X * m;
    require(y > 0 && z > 0 && h > 0 && K > 0 && K * (h + y - f * X) > eta &&
                2 * h > X * (f + g + f * g * X * X),
            "unproved Leaver tail");
    return {1 - s * X, upper(K * X * X)};
  }
  Acb determinant(slong N) const {
    auto [t, r] = tail(N);
    r = upper(r + radius(t));
    t = mid(t);
    Acb U = 1 + B + E + S;
    for (slong i = N - 1; i > 0; --i) {
      Acb n(i), alpha = (n + 1) * (n + B),
                d = 2 * n * n + n * U - V - alpha * t;
      Arb q = abs(alpha) * r, gap = abs(d) - q;
      require(gap > 0, "Leaver pole");
      Acb next = (n * n + n * E + F) / d;
      r = upper(radius(next) + abs(next) * q / gap);
      t = mid(next);
    }
    return V + B * inflate(t, r);
  }
};
// Uniform contraction for other three-term recurrences. The callback at
// [0,1/N] must enclose all normalized triples at x=1/n, n>=N.
struct FractionRow {
  Acb numerator, diagonal, coupling;
};
template <class Rows> Acb backward_fraction(Rows rows, slong N, Acb disk_box) {
  require(N > 0, "fraction depth");
  auto [a, b, c] = rows(hull(0, Arb(1) / N));
  Acb d = b - c * disk_box;
  require(disk_box.strictly_contains(a / d) && abs(a * c / (d * d)) < 1,
          "noncontracting fraction");
  for (slong i = N - 1; i > 0; --i) {
    auto row = rows(Arb(1) / i);
    disk_box = row.numerator / (row.diagonal - row.coupling * disk_box);
  }
  return disk_box;
}
inline Acb dipole_angular(Acb e, int depth = 16) {
  require(abs(e) < Arb(1) / 2 && depth >= 2 && depth <= 10000,
          "angular domain");
  auto g = [](slong j) {
    return Arb((j + 1) * (j + 1) - 1) / ((2 * j + 1) * (2 * j + 3));
  };
  Acb lambda = inflate(Acb(2), Arb(1) / 2);
  const slong J = 1 + 2 * depth;
  for (int k = 0; k < depth; ++k) {
    Acb f = inflate(Acb(), Arb(1) / (J * (J + 1) - 3));
    for (slong j = J - 2; j >= 1; j -= 2) {
      Acb v = Acb(j * (j + 1)) + e * (g(j) + g(j - 1)) -
              e * e * (g(j) * g(j + 1)) * f;
      if (j == 1)
        lambda = v;
      else
        f = 1 / (v - lambda);
    }
  }
  return lambda;
}
inline Leaver kerr_dipole(Arb a, Arb mu, Acb w) {
  require(abs(a) < 1 && mu > 0, "subextremal Kerr");
  Acb b = sqrt(1 - a * a), p = 1 + b, k2 = (Acb(mu) - w) * (Acb(mu) + w);
  require(k2.re() > 0, "recessive branch");
  Acb k = sqrt(k2), h = k - w * w / k, t = 2 * k * b,
      P = (2 * p * w - a) / (2 * b), Q = P - 2 * w;
  Acb beta = Acb(0, -1) * P, B = 1 + 2 * beta;
  require(B.re() > 0, "horizon divisor");
  Acb V = 4 * P * p * w - Acb(mu * mu) * p * p - dipole_angular(a * a * k2) -
          a * a * w * w + 2 * a * w - B * (1 + h + t);
  return {B, V, 2 * (beta + h), (beta + h) * (beta + h) + Q * Q, 2 * t};
}
// Cauchy enclosure for an analytic interval extension f on the outer square.
// The secant and the affine model each pay their own geometric remainder.
struct LocalModel {
  Acb center, value, slope;
  Arb R, M;
  Arb remainder(Arb r) const {
    require(r < R, "outside analytic disk");
    return upper(M * r * r / (R * (R - r)));
  }
  Acb operator()(Acb z) const {
    Acb d = z - center;
    return inflate(value + slope * d, remainder(upper(abs(d))));
  }
  template <class Fn> static LocalModel build(Fn f, Acb c, Arb outer, Arb h) {
    require(acb_is_exact(c.v) && outer > 0 && h > 0 && h < outer,
            "Cauchy data");
    LocalModel m{c, f(c), {}, lower(outer), upper(abs(f(inflate(c, outer))))};
    require(m.M.finite(), "unbounded model");
    m.slope = inflate((f(c + h) - m.value) / h, upper(m.remainder(h) / h));
    return m;
  }
};
struct Winding {
  slong number;
  std::vector<Arb> margins;
};
// If |g-f| <= error everywhere on this same contour, g inherits
// the winding of f. Both maps must be holomorphic for a zero count.
inline slong rouche(const Winding &f, Arb error) {
  require(error.finite() && arb_is_nonnegative(error.v) && !f.margins.empty(),
          "Rouche data");
  for (auto &gap : f.margins)
    require(error < gap, "Rouche margin");
  return f.number;
}
// Each accepted image lies in a convex rectangle missing zero. Thus its
// argument increment is the principal argument of the endpoint quotient.
template <class F, class Path>
Winding winding_path(F f, Path path, size_t edges, unsigned depth = 24) {
  require(edges > 0 && depth <= 60, "path input");
  Winding result{};
  Arb total;
  auto visit = [&](auto &&self, size_t i, Arb a, Arb b, unsigned left) -> void {
    Acb range = f(path(i, hull(a, b)));
    if (range.disjoint_from_zero()) {
      Arb gap = lower(abs(range));
      Acb u = f(path(i, a)), v = f(path(i, b));
      if (gap > 0 && u.disjoint_from_zero() && v.disjoint_from_zero()) {
        Acb q = v / u;
        if (q.re() > 0) {
          Arb arg;
          acb_arg(arg.v, q.v, precision);
          total = total + arg;
          result.margins.push_back(gap);
          return;
        }
      }
    }
    require(left != 0, "unresolved contour");
    Arb m = (a + b) / 2;
    self(self, i, a, m, left - 1);
    self(self, i, m, b, left - 1);
  };
  for (size_t i = 0; i < edges; ++i)
    visit(visit, i, 0, 1, depth);
  Integer count;
  auto turns = total / (2 * pi());
  require(arb_get_unique_fmpz(count.v, turns.v) && fmpz_fits_si(count.v),
          "ambiguous winding");
  result.number = fmpz_get_si(count.v);
  return result;
}
template <class F>
Winding winding(F f, const std::vector<Acb> &vertices, unsigned depth = 24) {
  require(vertices.size() >= 3, "polygon size");
  return winding_path(
      f,
      [&](size_t i, Arb t) {
        return vertices[i] +
               t * (vertices[(i + 1) % vertices.size()] - vertices[i]);
      },
      vertices.size(), depth);
}
template <class F>
Winding circle_winding(F f, Acb center, Arb r, unsigned depth = 24) {
  require(r > 0, "circle radius");
  return winding_path(
      f,
      [&](size_t i, Arb t) {
        Arb s, c, angle = (t + Arb(static_cast<slong>(i))) / 2;
        arb_sin_cos_pi(s.v, c.v, angle.v, precision);
        return center + Acb(c, s) * r;
      },
      4, depth);
}
template <class F, class D> Acb simple_root(F f, D df, Acb box) {
  Acb c = mid(box), a = mid(1 / df(c)), q = 1 - a * df(box);
  Acb image = c - a * f(c) + q * (box - c);
  require(abs(q) < 1 && box.strictly_contains(image), "complex Krawczyk");
  return image;
}
// Exact simultaneous zero is mandatory. Ball overlap alone proves nothing.
inline void ep2(Acb f, Acb dz, Acb dzz, Acb parameter_derivative) {
  require(acb_is_zero(f.v) && acb_is_zero(dz.v) && dzz.disjoint_from_zero() &&
              parameter_derivative.disjoint_from_zero(),
          "not a transverse EP2");
}
// Solve (F,F_z)=0 in two complex variables (z,p) with one
// preconditioned Krawczyk map. A transverse double root is isolated.
struct ExceptionalJet {
  Acb f, z, p, zz, zp;
};
template <class JetFn> std::array<Acb, 2> isolate_ep2(JetFn jet, Acb z, Acb p) {
  Acb z0 = mid(z), p0 = mid(p);
  auto c = jet(z0, p0), b = jet(z, p);
  require(b.p.disjoint_from_zero() && b.zz.disjoint_from_zero(),
          "degenerate EP2");
  Acb det = c.z * c.zp - c.p * c.zz;
  Acb u = mid(c.zp / det), v = mid(-c.p / det), w = mid(-c.zz / det),
      x = mid(c.z / det);
  Acb q00 = 1 - u * b.z - v * b.zz, q01 = -u * b.p - v * b.zp;
  Acb q10 = -w * b.z - x * b.zz, q11 = 1 - w * b.p - x * b.zp;
  Acb iz = z0 - u * c.f - v * c.z + q00 * (z - z0) + q01 * (p - p0);
  Acb ip = p0 - w * c.f - x * c.z + q10 * (z - z0) + q11 * (p - p0);
  require(abs(q00) + abs(q01) < 1 && abs(q10) + abs(q11) < 1 &&
              z.strictly_contains(iz) && p.strictly_contains(ip),
          "EP2 Krawczyk");
  return {iz, ip};
}
using Sheets = std::array<Acb, 2>;
template <class F, class D>
void monodromy_swap(F f, D df, const std::vector<Acb> &loop,
                    const std::vector<Sheets> &tubes) {
  require(loop.size() >= 3 && tubes.size() == loop.size(), "tube count");
  for (size_t i = 0; i < loop.size(); ++i) {
    size_t j = (i + 1) % loop.size();
    auto p = hull(loop[i], loop[j]);
    require(!acb_overlaps(tubes[i][0].v, tubes[i][1].v), "overlapping sheets");
    for (size_t k = 0; k < 2; ++k) {
      auto root = [&](Acb t) {
        return simple_root([&](Acb z) { return f(z, t); },
                           [&](Acb z) { return df(z, t); }, tubes[i][k]);
      };
      root(p);
      require(tubes[j][k ^ (j == 0)].strictly_contains(root(loop[j])),
              "unproved sheet transition");
    }
  }
}
} // namespace grproof
