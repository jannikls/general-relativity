// Adapted from layer construction cert/lift.cpp. Extended horizon, new cap and area initialization.
#include "base.hpp"
#include <flint/arb_hypgeom.h>
// Defect radii. All stored bounds are exact upper dyadics, 1 means missing.
R lp(R x) {
  R y;
  arb_log1p(y.v, x.v, precision);
  require(y.finite(), "log1p");
  return y;
}
R em(R x) {
  R y;
  arb_expm1(y.v, x.v, precision);
  require(y.finite(), "expm1");
  return y;
}
R inv(R y) {
  if (!(y > 0 && y < R(".39")))
    return 1;
  R s = em(y), z = hi(s / (1 + sqrt(1 - sq(s))));
  return z < q(1, 4) ? z : R(1);
}
R side(R r, R p) { return inv(2 * p * lp(r) - lp(ex(2 * p * ln(r)))); }
using Box = array<int, 3>;
struct Row {
  R x = 1, D = 0, L = 0;
  void set(R r) {
    x = r;
    L = hi(lp(r));
    D = hi(2 * lp(r) - lp(sq(r)));
  }
};
struct Schedule {
  map<Box, Row> tab[20];
  int d, T;
  vector<R> window;
  R r, m = 100;
  Row &get(int t, Box a) {
    sort(a.begin(), a.end());
    return tab[t][a];
  }
  Schedule(int dim, int end, R seed) : d(dim), T(end) {
    Box home = {d == 3 ? 0 : 4, 4, 4};
    get(2, home).set(inv(seed));
    for (int pass = 0; pass < 12; pass++) {
      int changes = 0;
      for (int t = 2; t <= T; t++)
        for (int i = home[0]; i <= (d == 3 ? 0 : 2 * T); i++)
          for (int j = max(i, 4); j <= 2 * T; j++)
            for (int k = j; k <= 2 * T; k++) {
              Box v = {i, j, k};
              Row &out = tab[t][v];
              R best = out.x;
              if (t > 2) {
                R s = tab[t - 1][v].x;
                if (s < 1)
                  best = small(best, ex(q(t, t - 1) * ln(s)));
              }
              R candidate = 1;
              for (int l = 4 - d; l < 3; l++) {
                int w = v[l];
                if (l && v[l - 1] == w)
                  continue;
                for (int a = 4; a < w; a++) {
                  Box b = v;
                  b[l] = a;
                  auto &p = get(t, b);
                  if (!(p.x < 1))
                    continue;
                  R cost = q(w, a) * p.D;
                  if (!(cost < candidate))
                    continue;
                  if (a == 2 * t) {
                    candidate = small(candidate, q(w, t) * p.L -
                                                     lp(ex(q(w, t) * ln(p.x))));
                  }
                  {
                    b[l] = 2 * t;
                    auto &s = get(min(a, T), b);
                    if (!(s.x < 1))
                      continue;
                    R ell = a <= T ? s.L : lp(ex(q(a, T) * ln(s.x)));
                    candidate = small(candidate, cost + q(w, a) * ell);
                  }
                }
              }
              if (candidate < 1)
                best = small(best, inv(candidate));
              if (best < out.x) {
                out.set(best);
                changes++;
              }
            }
      if (!changes)
        break;
    }
  }
  bool close() {
    int n = 2;
    window.resize(2);
    for (; n <= T; n++) {
      r = 0;
      for (auto &[v, a] : tab[n])
        if (v[2] <= 2 * n)
          r = peak(r, a.x);
      if (!(r < 1))
        return false;
      window.push_back(r);
      m = -peak(-m, ln(r) / n);
    }
    n = T;
    while (n < 500 && r > R("1e-40")) {
      R p = q(n + 1, n);
      for (int j = 1; j < d; j++) {
        r = side(r, p);
        if (!(r < 1))
          return false;
      }
      r = hi(ex(p * ln(r)));
      ++n;
      window.push_back(r);
      m = -peak(-m, ln(r) / n);
    }
    R c = 0, u = r;
    for (int j = 1; j < d; j++) {
      c = hi(c + (1 + u) / (1 - u) * (1 + sq(u) - u * ln(u)));
      u = hi(r * ex(c / n));
      if (!(u < q(1, 4)))
        return false;
    }
    m = -peak(-m, ln(r) / n + c / (n - 1));
    return m > 0;
  }
};
// Bound xi for b long sides of length h. Truncate the geometric sum
// after j=0,1,2. The remainder is at most 4/3 times the j=3 bound.
vector<R> radii;
R ell(R n, R m) {
  long t = arf_get_si(arb_midref(n.v), ARF_RND_NEAR);
  R e = ex(-m * n);
  return t < long(radii.size()) ? small(e, radii[t]) : hi(e);
}
R wide(int b, R n, R h, R m) {
  R e = ell(n, m);
  if (!b || !(h > 2 * n))
    return hi(e);
  R sum = 0;
  for (int j = 0; j <= 3; j++) {
    int t = 1 << j;
    inc(sum, (j == 3 ? q(4, 3) * power(1 + 2 * h / (3 * t * n), b - 1) *
                           ex(-m * t * n)
                     : wide(b - 1, t * n, h, m)) /
                 (t * t));
  }
  return hi(h / (2 * n) * sum + ell(h, m));
}
long area(int d, int N, int n0, int h0, R m) {
  R n = n0, h = h0, k = q(N - 1, N), z = -em(-wide(d - 2, n, h, m)),
    c = q(1, N - 1);
  require(h0 % 2 == 0 && h0 >= 2 * n0, "height");
  for (int j = 0; j < 7; j++) {
    if (!(z < k))
      return 0;
    R F = -lp(-z / k);
    F = 7 * F + 6 * ell(h / 2, m) + ell(4 * h, m);
    if (d == 4)
      F = 7 * F + 6 * wide(1, h / 2, 4 * h, m) + ell(4 * h, m);
    R X = wide(d - 2, n, 4 * h, m);
    z = hi(power(c, 3) * p4(k * em(-F)) * ex(6 * X));
    n = 2 * n;
    h = 4 * h;
  }
  // 1000 z <= exp(-S n^2), 100000 exp(-m h/2) <= exp(-S n^2).
  if (!(z < R(".001") && sq(1 + 8 * h / (3 * n)) * ex(-m * n) < q(1, 100) &&
        n * m > 4))
    return 0;
  R S = -peak(ln(1000 * z), ln(R(100000)) - m * h / 2) / sq(n);
  return max(0L, -ceil12(-S));
}
void row(int d, int N, int T, long seed, int n, int h, bool expected = true) {
  Schedule s(d, T, dec(seed));
  bool ok = s.close();
  cout << "lift " << d << " " << N << " " << T << " " << seed << " ";
  if (!ok) {
    cout << "reject" << endl;
    require(!expected, "seed failed");
    return;
  }
  radii = s.window;
  long M = -ceil12(-s.m), S = area(d, N, n, h, dec(M));
  cout << M << " " << n << " " << h << " " << S;
  for (int j = 2; j <= T; j++)
    cout << " " << ceil12(s.window[j]);
  cout << endl;
  require(expected && S > 0, "unexpected propagation");
}
int main(int argc,char**argv){
 Precision bits(stoi(argv[1]));
 cout<<"bits "<<precision<<" "<<flint_version<<endl;
 Schedule s(4,13,dec(54300000000L));
 require(s.close(),"schedule");
 radii=s.window;
 long M=-ceil12(-s.m);
 require(M>=6000000000L,"mass");
 for(int n=2;n<=13;n++)cout<<"radius "<<n<<" "<<ceil12(radii[n])<<endl;
 for(int g:{2,3}){
  long S=area(4,g,1024,2400,dec(6000000000L));
  require(S>0,"tension");
  cout<<"rate "<<g<<" "<<M<<" "<<S<<endl;
 }
 cout<<"success"<<endl;
}
