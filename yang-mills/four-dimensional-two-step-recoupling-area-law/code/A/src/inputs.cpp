#include "base.hpp"
#include <gmpxx.h>
#include <sstream>
R bound(istream &f) {
  string s;
  f >> s;
  require(bool(f), "decimal");
  return R(s);
}
void check(R a, R b) {
  if (!(a < b || (arb_is_exact(a.v) && arb_equal(a.v, b.v)))) {
    cerr << a.str(34) << " vs " << b.str(34) << endl;
    require(false, "upper endpoint");
  }
}
using Rows = array<vector<int>, 3>;
Rows labels(int p) {
  Rows g;
  for (int n = 0; n <= p; n++)
    for (int x = 0; x <= n; x++) {
      auto i = id(x, n - x);
      int t = lab[i].t;
      if (t != 2)
        g[t].push_back(i);
      if (t == 1)
        g[2].push_back(lab[i].c);
    }
  return g;
}
void productsAt(int p, string which) {
  ifstream f(which + to_string(p));
  auto L = labels(p);
  int z, n, a, b, i, j, k, m;
  for (auto i : L[0]) {
    f >> z;
    require(L[0].at(z) == lab[i].c, "dual");
  }
  map<array<int, 5>, int> t;
  for (f >> n; n; n--) {
    f >> a >> b >> i >> j >> k >> m;
    require(bool(f) && m > 0, "LR");
    t[{a, b, i, j, k}] = m;
  }
  f >> n;
  require(n == countR(p) * countR(p), "LR count");
  for (a = 0; a < 3; a++)
    for (i = 0; i < int(L[a].size()); i++)
      for (b = 0; b < 3; b++)
        for (j = 0; j < int(L[b].size()); j++) {
          int u, v, w, x;
          f >> u >> v >> w >> x;
          require(u == a && v == b && w == i && x == j, "pair order");
          auto &C = L[(a + b) % 3];
          mpq_class h, lost;
          for (auto [r, y] : mul(L[a][i], L[b][j])) {
            mpq_class z(y, lab[r].d);
            z.canonicalize();
            h += z;
            auto it = find(C.begin(), C.end(), r);
            if (it == C.end()) {
              if (which == "max")
                lost = max(lost, z);
              else
                lost += z;
            } else {
              array<int, 5> key{a, b, i, j, int(it - C.begin())};
              require(t.at(key) == y, "LR mismatch");
              t.erase(key);
            }
          }
          for (auto &u0 : {h, lost})
            check(R(u0.get_num().get_str()) / R(u0.get_den().get_str()),
                  bound(f));
        }
  require(t.empty(), "extra outputs");
}
void node(int beta) {
  string path = "";
  R b = q(beta, 1000);
  V a = raw(b, countR(20));
  R c0 = a[0], tail = ex(b) / c0, eps = 0, z = 1;
  for (int k = 1; k <= 110; k++) {
    z = z * b / k;
    if (k >= 21)
      inc(eps, z * dim(k / 2, k - k / 2));
  }
  eps = (eps + z * dim(55, 55)) / c0;
  for (int i = 0; i < int(a.size()); i++) {
    a[i] = a[i] / (lab[i].d * c0);
    if (!i)
      a[i] = 1;
    tail = tail - sq(R(lab[i].d)) * a[i];
  }
  require(tail > 0, "positive remainder");
  for (int p : {5, 7, 9}) {
    auto l = labels(p);
    ifstream f(path + "r" + to_string(p));
    int n, v, m;
    f >> n >> v >> m;
    require(n == 3 && v == p && m == 3, "header");
    for (auto &g : l) {
      f >> n;
      require(n == int(g.size()), "length");
      for (int i : g) {
        string s;
        f >> s;
        require(s == to_string(lab[i].a) + "_" + to_string(lab[i].b), "order");
      }
      for (int i : g) {
        f >> n;
        require(n == lab[i].d, "dimension");
      }
      for (int i : g)
        check(a[i], bound(f));
    }
    for (int t = 0; t < 3; t++) {
      R y = tail / (253 * 253 * 253), I = eps;
      for (int i = 0; i < int(a.size()); i++)
        if (lab[i].t == t) {
          R d = lab[i].d;
          if (i >= countR(p))
            inc(y, a[i] / d);
          inc(I, a[i] * power(d, 3));
        }
      check(y, bound(f));
      check(I, bound(f));
    }
  }
  ifstream f(path + "crude.txt");
  for (int t : {1, 0}) {
    R x, l;
    for (int i = 1; i < int(a.size()); i++)
      if (lab[i].t == t) {
        x = peak(x, sq(a[i]));
        inc(l, sq(a[i] * lab[i].d));
      }
    check(x + tail, bound(f));
    check(l + tail, bound(f));
  }
}
void rec(int n, int expected) {
  ifstream a("s" + to_string(n) + ".rat"), b("s" + to_string(n));
  string s, t;
  for (int k = 0; k < expected; k++) {
    for (int j = 0; j < n; j++) {
      a >> s;
      b >> t;
      require(s == t, "recoupling tuple");
    }
    a >> s;
    mpq_class x(s);
    require(x >= 0, "sign");
    // Convert numerator and denominator separately, without binary64.
    check(R(x.get_num().get_str()) / R(x.get_den().get_str()), bound(b));
  }
  require(!(a >> s) && !(b >> t), "extra recoupling entries");
}
int main(int argc, char **argv) {
  try {
    Precision bits(stoi(argv[1]));
    init();
    for(int p: {5,7})productsAt(p,"max");
    rec(6,9916);node(2430);
    cout<<"checked "<<precision<<" beta 2430 exact-to-upper 9916 LR 5 7"<<endl;
  } catch (const exception &e) {
    cerr << "REJECT " << e.what() << endl;
    return 1;
  }
}
