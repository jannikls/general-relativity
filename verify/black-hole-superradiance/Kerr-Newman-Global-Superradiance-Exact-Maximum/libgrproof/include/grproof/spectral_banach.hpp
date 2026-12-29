#pragma once
#include "arb_core.hpp"
#include <flint/acb_elliptic.h>

namespace grproof {
// Hypothesis on the omitted HS shells: ||E_j||_HS <= first*ratio^j.
// Orthogonal shells have disjoint matrix support.
struct Shells {
  Arb first, ratio;
  Arb bound() const {
    require(first.finite() && arb_is_nonnegative(first.v) &&
                arb_is_nonnegative(ratio.v) && ratio < 1,
            "invalid geometric shells");
    return upper(first / sqrt(1 - ratio * ratio));
  }
};
struct NormBound {
  Arb frobenius, one, infinity, tail, op;
  bool excludes(Arb coupling = 1) const { return abs(coupling) * op < 1; }
};
template <class Matrix>
NormBound birman_schwinger(const Matrix &a, Shells shells) {
  Arb sq, row, col;
  std::vector<Arb> sums(a.cols());
  for (slong i = 0; i < a.rows(); ++i) {
    Arb sum;
    for (slong j = 0; j < a.cols(); ++j) {
      Arb x = upper(abs(a(i, j)));
      require(x.finite(), "nonfinite kernel");
      sq = sq + x * x;
      sum = sum + x;
      sums[j] = sums[j] + x;
    }
    if (upper(sum) > row)
      row = upper(sum);
  }
  for (auto &x : sums)
    if (upper(x) > col)
      col = upper(x);
  // Round nonnegative sums upward before the square root.
  Arb f = upper(sqrt(upper(sq))), s = upper(sqrt(upper(row * col))),
      tail = shells.bound();
  return {f, col, row, tail, upper((f < s ? f : s) + tail)};
}
// Step-kernel approximation on L²([0,1]). Every omitted matrix element
// is covered by the L² error of the kernel on the full product partition.
template <class Kernel> NormBound kernel_bound(slong n, Kernel kernel) {
  require(n >= 1 && n <= 10000, "kernel grid");
  AcbMat matrix(n, n);
  Arb error;
  auto cell = [&](slong i) { return hull(Arb(i) / n, Arb(i + 1) / n); };
  for (slong i = 0; i < n; ++i)
    for (slong j = 0; j < n; ++j) {
      Acb range = kernel(cell(i), cell(j));
      require(range.finite(), "unbounded kernel cell");
      matrix.set(i, j, mid(range) / n);
      Arb e = radius(range) / n;
      error = error + e * e;
    }
  return birman_schwinger(matrix, {upper(sqrt(upper(error))), 0});
}
template <size_t D> struct Block {
  static_assert(D == 2 || D == 3);
  std::array<Arb, D> lo, hi;
  std::array<Arb, D> box() const {
    std::array<Arb, D> x;
    for (size_t i = 0; i < D; ++i) {
      require(arb_is_exact(lo[i].v) && arb_is_exact(hi[i].v) && lo[i] < hi[i],
              "invalid block");
      x[i] = hull(lo[i], hi[i]);
    }
    return x;
  }
};
// One exit coordinate. Straight-line homotopy to an expanding affine map
// preserves the exit and entry inequalities, with degree +/-1.
template <size_t D, class Map>
int covering(Map map, const Block<D> &from, const Block<D> &to) {
  auto x = from.box();
  to.box();
  auto image = map(x);
  for (size_t i = 1; i < D; ++i)
    require(to.lo[i] < image[i] && image[i] < to.hi[i], "entry face");
  x[0] = from.lo[0];
  auto a = map(x)[0];
  x[0] = from.hi[0];
  auto b = map(x)[0];
  if (a < to.lo[0] && b > to.hi[0])
    return 1;
  require(b < to.lo[0] && a > to.hi[0], "exit face");
  return -1;
}
struct Shift {
  std::vector<std::vector<int>> degree;
  Arb rho_lower, entropy_lower;
};
template <size_t D, class Map>
Shift horseshoe(Map map, const std::vector<Block<D>> &blocks,
                const std::vector<std::vector<bool>> &edges,
                std::vector<Arb> weights = {}) {
  size_t n = blocks.size();
  require(n && edges.size() == n, "adjacency size");
  if (weights.empty())
    weights.assign(n, 1);
  require(weights.size() == n, "weight size");
  for (auto &w : weights)
    require(w > 0, "positive weights");
  Shift s{std::vector<std::vector<int>>(n, std::vector<int>(n)), {}, {}};
  for (size_t i = 0; i < n; ++i) {
    require(edges[i].size() == n, "adjacency row");
    blocks[i].box();
    for (size_t j = 0; j < i; ++j) {
      bool separate = false;
      for (size_t k = 0; k < D; ++k)
        separate |= blocks[i].hi[k] < blocks[j].lo[k] ||
                    blocks[j].hi[k] < blocks[i].lo[k];
      require(separate, "overlapping blocks");
    }
    Arb sum;
    for (size_t j = 0; j < n; ++j)
      if (edges[i][j]) {
        s.degree[i][j] = covering(map, blocks[i], blocks[j]);
        sum = sum + weights[j];
      }
    Arb r = lower(sum / weights[i]);
    require(r > 0, "empty transition");
    if (!i || r < s.rho_lower)
      s.rho_lower = r;
  }
  Arb entropy;
  arb_log(entropy.v, s.rho_lower.v, precision);
  s.entropy_lower = lower(entropy);
  return s;
}
inline Acb RF(Acb x, Acb y, Acb z) {
  Acb r;
  acb_elliptic_rf(r.v, x.v, y.v, z.v, 0, precision);
  require(r.finite(), "RF domain");
  return r;
}
inline Acb RJ(Acb x, Acb y, Acb z, Acb p) {
  Acb r;
  acb_elliptic_rj(r.v, x.v, y.v, z.v, p.v, 0, precision);
  require(r.finite(), "RJ domain");
  return r;
}
inline Acb RC(Acb x, Acb y) { return RF(x, y, y); }
inline Acb RD(Acb x, Acb y, Acb z) { return RJ(x, y, z, z); }
inline size_t multiplicity(const std::vector<Arb> &jet) {
  for (size_t i = 0; i < jet.size(); ++i) {
    if (jet[i].disjoint_from_zero())
      return i;
    require(arb_is_zero(jet[i].v), "uncertain vanishing order");
  }
  throw std::domain_error("insufficient jet");
}
inline void fold(Arb f, Arb dx, Arb dxx, Arb parameter) {
  require(multiplicity({f, dx, dxx}) == 2 && parameter.disjoint_from_zero(),
          "degenerate fold");
}
} // namespace grproof
