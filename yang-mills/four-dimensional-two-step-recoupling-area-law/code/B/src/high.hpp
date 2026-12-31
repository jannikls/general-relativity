#include "base.hpp"
#include <flint/arb_hypgeom.h>
// Independent upper bounds for the SU(2) high-high Hilbert-Schmidt block.
// Each column of a pattern counts incident odd links at one black site.
using Pattern = array<int, 4>;
map<Pattern, long> countParity[4][4];
void patterns(int d) {
  int n = 1 << d;
  vector<int> freeEdges;
  int tree[8]{}, site[8]{}, next = 0;
  for (int i = 0; i < n; i++) {
    if (popcount(unsigned(i)) % 2 == 0)
      site[i] = next++;
    for (int j = 0; j < d; j++) {
      if (i && (i ^ (1 << j)) == (i & (i - 1)))
        tree[i] = j;
      else
        freeEdges.push_back(i + j * n);
    }
  }
  require(next == n / 2 && freeEdges.size() == unsigned(n * (d - 1) + 1),
          "tree");
  for (unsigned m = 0; m < (1u << freeEdges.size()); m++) {
    int z = 0, flux = 0;
    Pattern row{};
    auto put = [&](int i, int j) {
      int k = i ^ (1 << j);
      z ^= (1 << i) | (1 << k);
      if (i > k)
        flux ^= 1 << j;
      row[site[popcount(unsigned(i)) % 2 ? k : i]]++;
    };
    for (int k = 0; k < int(freeEdges.size()); k++)
      if (m >> k & 1)
        put(freeEdges[k] % n, freeEdges[k] / n);
    for (int i = n - 1; i > 0; i--)
      if (z >> i & 1)
        put(i, tree[i]);
    require(z == 0, "parity");
    for (int x : row)
      require(!(x % 2), "odd degree");
    sort(row.begin(), row.begin() + n / 2);
    ++countParity[d][popcount(unsigned(flux))][row];
  }
}
R bess(int n, R x) {
  R a;
  arb_hypgeom_bessel_i(a.v, R(n).v, x.v, precision);
  return a;
}
struct SU2 {
  R c, u[9], rest;
  SU2(R x) {
    c = 2 * bess(1, x) / x;
    R f = 1;
    for (int j = 0; j <= 8; j++) {
      u[j] = bess(j + 1, x) / bess(1, x);
      if (j)
        f = f * (x / 2) / j;
    }
    // d_n u_n <= (x/2)^n / n!, x <= 3.76.
    require(x < 4, "coupling");
    rest = hi(sq(f) / (1 - sq(x / 18)));
  }
  R nonconstant() {
    R a = sq(rest);
    for (int j = 1; j < 8; j++)
      inc(a, p4(u[j]));
    return hi(a);
  }
  R tail(int d, int cut, int sector) {
    int sites = 1 << (d - 1), edges = 2 * d * sites;
    R dimSum = rest;
    for (int i = 0; i < 8; i++)
      inc(dimSum, sq((i + 1) * u[i]));
    R omitted = edges * rest * power(dimSum, edges - 1);
    // Keep the vertex polynomial at one and all coefficients below the cut.
    R poly[7][13]{};
    for (int odds = 0; odds <= 2 * d; odds += 2) {
      R dp[43][43]{};
      dp[0][0] = 1;
      for (int e = 0; e < 2 * d; e++) {
        R a[43][43]{};
        for (int h = 0; h <= e * 7; h++)
          for (int l = 0; l <= h; l++)
            if (!arb_is_zero(dp[h][l].v))
              for (int j = int(e < odds); j < 8; j += 2) {
                R w = dp[h][l] * (j + 1) * sq(u[j]);
                for (int r = abs(l - j); r <= l + j; r += 2)
                  inc(a[h + j][r], w);
              }
        for (int h = 0; h <= 7 * (e + 1); h++)
          for (int l = 0; l <= h; l++)
            dp[h][l] = a[h][l];
      }
      for (int h = 0; h <= 14 * d; h++)
        inc(poly[odds][min(h, cut)], dp[h][0]);
    }
    R val = 0;
    for (int k = 0; k <= d; k++)
      if (sector < 0 || sector == k) {
        for (auto &[key, num] : countParity[d][k]) {
          V z(cut + 1);
          z[0] = 1;
          for (int i = 0; i < sites; i++) {
            V a(cut + 1);
            for (int j = 0; j <= cut; j++)
              for (int t = 0; t <= cut; t++)
                mac(a[min(j + t, cut)], z[j], poly[key[i]][t]);
            swap(a, z);
          }
          inc(val, num * z[cut]);
        }
      }
    if (d == 3 && (sector == 1 || sector == 2))
      val = val / 3;
    return hi(val + omitted);
  }
};
