#pragma once
#include "base.hpp"
#include <cctype>
#include <set>
#include <sstream>
using Table = map<string, R>;
using Wide = __int128;
const long unit = 1000000000000000L;
R scaled(Wide z) {
  require(z >= 0, "sign");
  return (R(long(z >> 60)) * (1L << 60) + long(z % ((Wide)1 << 60))) /
         sq(R(unit));
}
// Parse decimal scientific notation by integers. Two final units cover
// even a nearest-mode formatting of the positive binary upper endpoint.
long read15(istream &f) {
  string s;
  f >> s;
  require(f.good() && s.size() >= 23 && s[1] == '.' && s[19] == 'e', "format");
  long n = 0;
  for (int i = 0; i < 19; i++)
    if (i != 1) {
      require(isdigit(s[i]), "digit");
      n = n * 10 + (s[i] - '0');
    }
  int p = stoi(s.substr(20));
  require(p <= 0, "entry range");
  if (!n)
    return 0;
  for (int i = 0; i < 2 - p && n; i++)
    n /= 10;
  return n + 2;
}
string name(int b) { return to_string(b); }
struct Matrix {
  int n;
  vector<long> a;
  vector<Wide> b;
  vector<int> label, w;
  Matrix(istream &f, int d, int j) {
    int g = -1;
    if (d == 3) {
      f >> g;
      require(j == g, "sector order");
    }
    f >> n;
    require(f.good() &&
                n == (d == 3 ? array{334, 254, 193} : array{84, 4, 20})[j],
            "matrix size");
    a.resize(n * n);
    b.resize(n * n);
    label.resize(n);
    w.resize(n);
    for (int i = 0; i < n; i++) {
      if (d == 3)
        f >> label[i];
      f >> w[i];
      for (int k = 0; k < n; k++) {
        long x = read15(f);
        if (k < i && !(d == 3 && j == 0 && k == 0))
          require(x == a[k * n + i], "symmetry");
        if (d == 3 && j == 0 && (i == 0 || k == 0))
          x = 0;
        a[i * n + k] = x;
      }
    }
    for (int i = 0; i < n; i++)
      for (int k = 0; k <= i; k++) {
        Wide v = 0;
        for (int l = 0; l < n; l++)
          v += Wide(a[i * n + l]) * a[k * n + l];
        b[i * n + k] = b[k * n + i] = v;
      }
  }
  R fourth() {
    R t;
    for (int i = 0; i < n; i++)
      for (int j = 0; j <= i; j++)
        if (b[i * n + j]) {
          R x = scaled(b[i * n + j]);
          mac(t, x, i == j ? x : 2 * x);
        }
    return hi(t);
  }
};
int coarse(string s) {
  int k = 0;
  require(s.size() == 8, "digits");
  for (char c : s) {
    require('0' <= c && c <= '6', "column digit");
    k = 4 * k + ("0121233"[c - '0'] - '0');
  }
  return k;
}
Table read3(int beta) {
  Table t;
  ifstream f(name(beta) + ".M"), r(name(beta) + ".col");
  require(f && r, "matrix files");
  Matrix g(f, 3, 0);
  t["G"] = hi(g.fourth() + 4 * Matrix(f, 3, 1).fourth() +
              4 * Matrix(f, 3, 2).fourth());
  int n = g.n;
  map<int, int> ix;
  for (int i = 0; i < n; i++)
    ix[g.label[i]] = i;
  require(ix.size() == 334 && ix.at(0) == 0, "vacuum first");
  map<string, int> special;
  for (int i = 0; i < 4; i++)
    for (int j = 1; j <= 2; j++) {
      string s(8, '0');
      s[2 * i] = s[2 * (i ^ 1) + 1] = '0' + j;
      s[2 * (i ^ 2)] = s[2 * i + 1] = '3' - j;
      special[s] = 1;
    }
  for (string s : {"20201010", "10102020", "02010201", "01020102"})
    special[s] = 2;
  vector<int> kind(n);
  V gen(n);
  string s;
  set<string> seen;
  while (r >> s) {
    long u = read15(r);
    require(seen.insert(s).second, "column repetition");
    int i = ix.at(coarse(s));
    require(i > 0, "excitation");
    if (special.count(s)) {
      require(!kind[i], "special repetition");
      kind[i] = special.at(s);
    } else
      inc(gen[i], scaled(Wide(u) * u));
  }
  require(seen.size() == 26416, "column completeness");
  V x(n);
  int total[3] = {};
  for (int i = 1; i < n; i++) {
    int c = kind[i];
    total[c]++;
    if (c == 0) {
      x[i] = sqrt(gen[i]);
      inc(t["B0"], gen[i]);
    } else {
      x[i] = 1;
      auto &z = t["B" + to_string(c)];
      z = peak(z, gen[i]);
    }
  }
  require(total[1] == 8 && total[2] == 4, "special rows");
  // The three columns have disjoint support. Store compressed G and G^2.
  for (int i = 1; i < n; i++)
    for (int j = 1; j <= i; j++) {
      int l = min(kind[i], kind[j]), h = max(kind[i], kind[j]);
      string key = to_string(l) + to_string(h);
      R p = x[i] * x[j] * (i == j ? 1 : 2);
      mac(t["D" + key], p, q(g.a[i * n + j], unit));
      mac(t["E" + key], p, scaled(g.b[i * n + j]));
    }
  for (auto &[k, a] : t)
    a = hi(a);
  return t;
}
R endpoint(string s) {
  require(arb_is_nonnegative(R(s).v), "negative input");
  return hi(R(s) * R("1.00000000000001"));
}
Table read4(int beta) {
  string p = name(beta) + "-";
  Table t;
  for (auto file : {"sums2.txt", "zsum.txt", "c4.txt"}) {
    if(beta==2430 && file[0]=='z')continue;
    ifstream f(p + file);
    require(bool(f), "node input");
    string line;
    while (getline(f, line)) {
      istringstream r(line);
      string k, s;
      r >> k;
      if (k == "Zn" || k == "TCL" || k == "G0" || k == "V0" || k == "V6") {
        r >> s;
        t[(file[0] == 'z' ? "Z" : "") + k] = endpoint(s);
      } else if (k == "DT") {
        int i, j;
        string y;
        r >> i >> j >> s >> y;
        t["D" + to_string(i) + "_" + to_string(j)] = endpoint(s);
        t["K" + to_string(i) + "_" + to_string(j)] = endpoint(y);
      } else if (k == "C4") {
        int j, m, w;
        r >> j >> m >> w >> s;
        require(w == 4, "column support");
        if (m != 48)
          inc(t["Vo"], m * endpoint(s));
        else
          for (string z : {"np", "pl", "gg", "fa"}) {
            string a;
            r >> a >> s;
            t[z] = endpoint(s);
          }
      }
    }
  }
  for (int i = 0; i < 4; i++)
    for (int j = 0; j <= 24; j++) {
      bool needed = j >= array{6, 4, 4, 6}[i] ||
                    (i == 0 && (j == 0 || j == 4)) || (i == 1 && j == 2);
      require(t.count("D" + to_string(i) + "_" + to_string(j)) ==
                  size_t(needed),
              "missing triality shell");
    }
  for (int i = 0; i < 3; i++) {
    ifstream f(p + "O" + to_string(i) + ".txt");
    require(bool(f), "near block");
    Matrix g(f, 4, i);
    t["N" + to_string(i)] = hi(root(g.fourth(), 4));
    if (!i)
      for (int j = 0; j < g.n; j++)
        if (g.w[j] == 4) {
          R v = 0;
          for (int k = 0; k < g.n; k++)
            if (g.w[k] == 4)
              inc(v, q(g.a[g.n * j + k], unit));
          t["row"] = peak(t["row"], v);
        }
  }
  return t;
}
