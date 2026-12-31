// vfk.hpp : rigorous upper bound of the vertex sum  Psi(q) = sum_{R in classes
// q} prod_e d_e u_e S(R)^2  for a graph with <=8 nodes. Psi is an integral over
// H^n, H=GxG, of class functions with non-negative coefficients. Rules used:
//  (1) node of degree 0/1/2 : exact;  (2) parallel edges : exact tensor
//  product, unlisted output handled by contraction (rule 4) with a coarse
//  bound; (3) core edge e=f0*1+F' : Psi <= f0 Psi(G\e) + X (Psi(G/e)-Psi(G\e)),
//  X=sum_{!=1} f/(d d');   (4) any part F~ of an edge : <= (sum f~/(d d'))
//  Psi(G/e).
#pragma once
#include "rnd.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mpfr.h>
#include <string>
#include <unordered_map>
#include <vector>
using std::max;
using std::min;
using std::string;
using std::vector;
#ifndef MKV
#define MKV 7
#endif
const int MK = MKV, MN = 8;
struct Tab {
  int N, P, K;
  int n[3];
  double d[3][MK], u[3][MK], y[4], I[4];
  int cj[MK];
  double alt[MK];
  bool hasalt = false;
  struct T {
    short a, b, s;
    double m;
  };
  vector<T> t[3][3];
  double h[3][3][MK][MK], lost[3][3][MK][MK];
  void load(const char *fr, const char *fl) {
    FILE *f = fopen(fr, "r");
    if (!f) {
      perror(fr);
      exit(1);
    }
    if (read_up(f, "%d %d %d", &N, &P, &K) != 3)
      exit(1);
    char s[64];
    for (int c = 0; c < K; c++) {
      if (read_up(f, "%d", &n[c]) != 1 || n[c] > MK)
        exit(1);
      for (int i = 0; i < n[c]; i++)
        if (read_up(f, "%s", s) != 1)
          exit(1);
      for (int i = 0; i < n[c]; i++)
        if (read_up(f, "%lf", &d[c][i]) != 1)
          exit(1);
      for (int i = 0; i < n[c]; i++)
        if (read_up(f, "%lf", &u[c][i]) != 1)
          exit(1);
    }
    for (int c = 0; c < K; c++)
      if (read_up(f, "%lf %lf", &y[c], &I[c]) != 2)
        exit(1);
    fclose(f);
    u[0][0] = 1;
    f = fopen(fl, "r");
    if (!f) {
      perror(fl);
      exit(1);
    }
    for (int i = 0; i < n[0]; i++)
      if (read_up(f, "%d", &cj[i]) != 1)
        exit(1);
    int k, a, b, i, j, q;
    double m, lostval;
    if (read_up(f, "%d", &k) != 1)
      exit(1);
    while (k--) {
      if (read_up(f, "%d %d %d %d %d %lf", &a, &b, &i, &j, &q, &m) != 6)
        exit(1);
      t[a][b].push_back({(short)i, (short)j, (short)q, m});
    }
    if (read_up(f, "%d", &k) != 1)
      exit(1);
    while (k--) {
      if (read_up(f, "%d %d %d %d %lf %lf", &a, &b, &i, &j, &m, &lostval) != 6)
        exit(1);
      h[a][b][i][j] = m;
      lost[a][b][i][j] = lostval;
    }
    fclose(f);
  }
  int np = 0;
  int pp[16];
  double nm[16][3];
  void loadalt(const char *fn) {
    FILE *f = fopen(fn, "r");
    if (!f)
      exit(1);
    for (int i = 0; i < n[0]; i++)
      if (read_up(f, "%lf", &alt[i]) != 1)
        exit(1);
    if (read_up(f, "%lf %lf", &y[3], &I[3]) != 2)
      exit(1);
    for (int i = 0; i < np; i++)
      if (read_up(f, "%lf", &nm[i][2]) != 1)
        exit(1);
    fclose(f);
    hasalt = true;
  }
  void loadn(const char *fn) {
    FILE *f = fopen(fn, "r");
    if (!f || read_up(f, "%d", &np) != 1)
      exit(1);
    for (int i = 0; i < np; i++)
      if (read_up(f, "%d %lf %lf", &pp[i], &nm[i][0], &nm[i][1]) != 3)
        exit(1);
    fclose(f);
  }
  double lnorm(int c, double p) const {
    int q = c == 3 ? 2 : c ? 1 : 0;
    if (p <= pp[0])
      return log(nm[0][q]);
    for (int i = 0; i + 1 < np; i++)
      if (p <= pp[i + 1]) {
        double a = pp[i] * log(nm[i][q]), b = pp[i + 1] * log(nm[i + 1][q]),
               t = (p - pp[i]) / (pp[i + 1] - pp[i]);
        return ((1 - t) * a + t * b) / p;
      }
    double a = pp[np - 1] * log(nm[np - 1][q]);
    return (a + (p - pp[np - 1]) * log(I[c])) / p;
  }
} T_;
// edge kinds: -2 absent, -1 neutral without 1, 0/1/2 full N-ality class, 3
// alternative neutral function, 4 {3}, 5 {3bar}, 6 class 1 without 3, 7 class 2
// without 3bar, 8 {8}, 9 neutral without {1,8}
static inline int ci(int k) {
  static const int t[11] = {0, 0, 1, 2, 3, 1, 2, 1, 2, 0, 0};
  return t[k + 1];
} // class whose L^p norm / identity value bounds the kind
static inline double yk(int k) {
  return k == 4 || k == 5 || k == 8 ? 0 : T_.y[ci(k)];
} // unlisted part
struct Fn {
  int c;
  double m[MK][MK];
}; // function on H, oriented from the smaller to the larger node index
struct Sc {
  double f0, X, I;
}; // f0 = trivial coefficient, X = sum_{!=1} f/(dd'), I = value at identity
static inline Sc scal(const Fn &F) {
  int n = T_.n[F.c];
  const double *d = T_.d[F.c];
  double X = 0, I = 0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      double v = F.m[i][j];
      if (v != 0) {
        I += v * d[i] * d[j];
        if (F.c || i || j)
          X = max(X, v / (d[i] * d[j]));
      }
    }
  double f0 = F.c == 0 ? F.m[0][0] : 0;
  return {f0, X, I};
}
static inline Fn rev(const Fn &F) {
  int K = T_.K;
  Fn G{};
  G.c = (K - F.c) % K;
  int n = T_.n[F.c];
  if (F.c == 0) {
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        G.m[T_.cj[i]][T_.cj[j]] = F.m[i][j];
  } else
    memcpy(G.m, F.m, sizeof F.m);
  return G;
}
static inline Fn series(const Fn &F, const Fn &G) {
  Fn H{};
  H.c = F.c;
  int n = T_.n[F.c];
  const double *d = T_.d[F.c];
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      H.m[i][j] = F.m[i][j] * G.m[i][j] / (d[i] * d[j]);
  return H;
}
static Fn
para(const Fn &F, const Fn &G,
     double &r2) { // product; r2 = sum over unlisted outputs of c/(dd')
  int K = T_.K, a = F.c, b = G.c, c = (a + b) % K, na = T_.n[a], nb = T_.n[b],
      nc = T_.n[c];
  static thread_local double A[MK][MK][MK];
  memset(A, 0, sizeof A);
  auto &L = T_.t[a][b];
  for (auto &t : L)
    for (int i = 0; i < na; i++) {
      double f = F.m[t.a][i] * t.m;
      if (f == 0)
        continue;
      for (int j = 0; j < nb; j++)
        A[t.s][i][j] += f * G.m[t.b][j];
    }
  Fn H{};
  H.c = c;
  memset(H.m, 0, sizeof H.m);
  for (auto &t : L)
    for (int s = 0; s < nc; s++)
      H.m[s][t.s] += t.m * A[s][t.a][t.b];
  // The two factors of G x G are symmetric. Bound a specified
  // unlisted output in the first factor, then maximize over the second.
  double U[MK][MK] = {}, V[MK] = {};
  for (int i = 0; i < na; i++)
    for (int j = 0; j < nb; j++) {
      double w = T_.lost[a][b][i][j];
      if (!w)
        continue;
      for (int k = 0; k < na; k++)
        if (F.m[i][k])
          for (int l = 0; l < nb; l++)
            U[k][l] += w * F.m[i][k] * G.m[j][l];
    }
  r2 = 0;
  for (int i = 0; i < na; i++)
    for (int j = 0; j < nb; j++)
      r2 += U[i][j] * T_.lost[a][b][i][j];
  for (auto &t : L)
    V[t.s] += t.m * U[t.a][t.b];
  for (int i = 0; i < nc; i++)
    r2 = max(r2, V[i] / T_.d[c][i]);
  return H;
}
// exact tetrahedral recoupling table  S(R12,R13,R14,R23,R24,R34)=int prod
// chi(h_i h_j^-1) for the first nl representations of each class (file of
// s6.py)
struct S6 {
  int nl = 0;
  vector<double> t[729];
  vector<int> pw;
  bool on = false;
  void load(const char *fn, const char *rfile) {
    FILE *f = fopen(rfile, "r");
    int N, P, K;
    if (!f || read_up(f, "%d %d %d", &N, &P, &K) != 3)
      exit(1);
    std::map<std::array<int, 2>, std::array<int, 2>> id;
    std::map<std::array<int, 2>, int> nn;
    char s[64];
    for (int c = 0; c < K; c++) {
      int n;
      if (read_up(f, "%d", &n) != 1)
        exit(1);
      for (int i = 0; i < n; i++) {
        if (read_up(f, "%s", s) != 1)
          exit(1);
        std::array<int, 2> r;
        sscanf(s, "%d_%d", &r[0], &r[1]);
        if (!id.count(r))
          id[r] = {c, i};
      }
      double x;
      for (int i = 0; i < 2 * n; i++)
        if (read_up(f, "%lf", &x) != 1)
          exit(1);
    }
    fclose(f);
    f = fopen(fn, "r");
    if (!f) {
      perror(fn);
      exit(1);
    }
    static const int E[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    int ei[4][4];
    for (int e = 0; e < 6; e++)
      ei[E[e][0]][E[e][1]] = ei[E[e][1]][E[e][0]] = e;
    vector<std::array<std::array<int, 2>, 6>> L;
    vector<double> V;
    int mx = 0;
    for (;;) {
      std::array<std::array<int, 2>, 6> r;
      bool ok = true;
      for (int e = 0; e < 6; e++)
        if (read_up(f, "%s", s) != 1) {
          ok = false;
          break;
        } else
          sscanf(s, "%d_%d", &r[e][0], &r[e][1]);
      if (!ok)
        break;
      double x;
      if (read_up(f, "%lf", &x) != 1)
        exit(1);
      L.push_back(r);
      V.push_back(x);
      for (auto &y : r)
        mx = max(mx, id[y][1]);
    }
    fclose(f);
    nl = mx + 1;
    if (getenv("NL"))
      nl = atoi(getenv("NL"));
    assert(nl == 4 || nl == 5 || nl == 7);
    int sz = 1;
    for (int i = 0; i < 6; i++)
      sz *= nl;
    for (size_t k = 0; k < L.size(); k++) {
      int p[4] = {0, 1, 2, 3};
      do
        for (int cj = 0; cj < 2; cj++) {
          int code = 0, ix = 0;
          int c[6], q[6];
          for (int e = 0; e < 6; e++) {
            int a = p[E[e][0]], b = p[E[e][1]];
            auto r = L[k][e];
            bool fl = (a > b) != (cj == 1);
            if (fl)
              std::swap(r[0], r[1]);
            auto z = id[r];
            c[ei[a][b]] = z[0];
            q[ei[a][b]] = z[1];
          }
          bool ok = true;
          for (int e = 0; e < 6; e++) {
            if (q[e] >= nl)
              ok = false;
            code = code * 3 + c[e];
            ix = ix * nl + q[e];
          }
          if (!ok)
            continue;
          if (t[code].empty())
            t[code].assign(sz, 0);
          t[code][ix] = V[k];
        }
      while (std::next_permutation(p, p + 4));
    }
    on = true;
    fprintf(stderr, "S6 table: %zu canonical entries, %d reps per class\n",
            L.size(), nl);
  }
  double eval(const Fn *f[6]) const {
    int code = 0;
    for (int e = 0; e < 6; e++)
      code = code * 3 + f[e]->c;
    if (t[code].empty())
      return 0;
    const vector<double> &S = t[code];
    static thread_local vector<double> w, z;
    w = S;
    int sz = S.size();
    int st = sz;
    for (int e = 0; e < 6; e++) {
      st /= nl;
      bool dg = true;
      for (int i = 0; i < nl; i++)
        for (int j = 0; j < nl; j++)
          if (i != j && f[e]->m[i][j] != 0)
            dg = false;
      int bl = st * nl;
      if (dg) {
        for (int b = 0; b < sz; b += bl)
          for (int i = 0; i < nl; i++) {
            double x = f[e]->m[i][i];
            double *p = &w[b + i * st];
            for (int k = 0; k < st; k++)
              p[k] *= x;
          }
      } else {
        z.assign(sz, 0);
        for (int b = 0; b < sz; b += bl)
          for (int i = 0; i < nl; i++)
            for (int j = 0; j < nl; j++) {
              double x = f[e]->m[i][j];
              if (x == 0)
                continue;
              const double *p = &w[b + i * st];
              double *q = &z[b + j * st];
              for (int k = 0; k < st; k++)
                q[k] += x * p[k];
            }
        w.swap(z);
      }
    }
    double r = 0;
    for (int k = 0; k < sz; k++)
      r += w[k] * S[k];
    return r * (1 + 1e-11);
  }
} S6_;
// exact octahedral recoupling (file of s8.py): all 12 edges charged; edge order
// of s8.ED: 4 spatial edges, then (i,4),(i,5)
struct S8 {
  bool on = false;
  int hv[3][5];
  std::map<int, double>
      mainq; // hv[c][k]: list position of {3,6b,15,15',24} resp. conjugates;
             // mainq[code]=sum_{table} prod d u * S^2
  void load(const char *fn, const char *rfile) {
    FILE *f = fopen(rfile, "r");
    int N, P, K;
    if (!f || read_up(f, "%d %d %d", &N, &P, &K) != 3)
      exit(1);
    std::map<std::array<int, 2>, std::array<int, 2>> id;
    char s[64];
    for (int c = 0; c < K; c++) {
      int n;
      if (read_up(f, "%d", &n) != 1)
        exit(1);
      for (int i = 0; i < n; i++) {
        if (read_up(f, "%s", s) != 1)
          exit(1);
        std::array<int, 2> r;
        sscanf(s, "%d_%d", &r[0], &r[1]);
        id[r] = {c, i};
      }
      double x;
      for (int i = 0; i < 2 * n; i++)
        if (read_up(f, "%lf", &x) != 1)
          exit(1);
    }
    fclose(f);
    static const int L5[5][2] = {{1, 0}, {0, 2}, {2, 1}, {4, 0}, {1, 3}};
    for (int k = 0; k < 5; k++) {
      hv[1][k] = id[{L5[k][0], L5[k][1]}][1];
      hv[2][k] = id[{L5[k][1], L5[k][0]}][1];
    }
    static const int ED[12][2] = {{2, 0}, {1, 2}, {3, 1}, {0, 3},
                                  {0, 4}, {1, 4}, {2, 4}, {3, 4},
                                  {0, 5}, {1, 5}, {2, 5}, {3, 5}};
    int ei[6][6], sg[6][6];
    for (int e = 0; e < 12; e++) {
      ei[ED[e][0]][ED[e][1]] = ei[ED[e][1]][ED[e][0]] = e;
      sg[ED[e][0]][ED[e][1]] = 0;
      sg[ED[e][1]][ED[e][0]] = 1;
    }
    vector<std::array<std::array<int, 2>, 12>> au;
    int p[3] = {0, 1, 2};
    do
      for (int z = 0; z < 8; z++) {
        int g[6];
        for (int i = 0; i < 6; i++)
          g[i] = 2 * p[i / 2] + ((i & 1) ^ (z >> (i / 2) & 1));
        std::array<std::array<int, 2>, 12> m;
        for (int e = 0; e < 12; e++) {
          int a = g[ED[e][0]], b = g[ED[e][1]];
          m[e] = {ei[a][b], sg[a][b]};
        }
        au.push_back(m);
      }
    while (std::next_permutation(p, p + 3));
    f = fopen(fn, "r");
    if (!f) {
      perror(fn);
      exit(1);
    }
    long ne = 0;
    std::map<int, vector<double>> parts;
    for (;;) {
      std::array<std::array<int, 2>, 12> r;
      bool ok = true;
      for (int e = 0; e < 12; e++)
        if (read_up(f, "%s", s) != 1) {
          ok = false;
          break;
        } else
          sscanf(s, "%d_%d", &r[e][0], &r[e][1]);
      if (!ok)
        break;
      double x;
      if (read_up(f, "%lf", &x) != 1)
        exit(1);
      ne++;
      std::array<std::array<int, 2>, 12> z;
      double w = x * x;
      for (int e = 0; e < 12; e++) {
        z[e] = id[r[e]];
        w *= T_.d[z[e][0]][z[e][1]] * T_.u[z[e][0]][z[e][1]];
      }
      if (w == 0)
        continue;
      vector<std::array<int, 24>> im;
      for (auto &m : au)
        for (int cj = 0; cj < 2; cj++) {
          std::array<int, 24> y;
          for (int e = 0; e < 12; e++) {
            bool fl = (m[e][1] != 0) != (cj != 0);
            y[m[e][0]] = fl ? 3 - z[e][0] : z[e][0];
            y[12 + m[e][0]] = z[e][1];
          }
          im.push_back(y);
        }
      std::sort(im.begin(), im.end());
      im.erase(std::unique(im.begin(), im.end()), im.end());
      for (auto &y : im) {
        int c = 0;
        for (int e = 0; e < 12; e++)
          c = c * 3 + y[e];
        mainq[c] += w;
      }
    }
    fclose(f);
    on = true;
    fprintf(stderr, "S8 table: %ld canonical entries, %zu class patterns\n", ne,
            mainq.size());
  }
} S8_;
// original edges are tracked by bit masks; remainders are bounded by the
// Hoelder/Brascamp-Lieb inequality  Psi <= prod_e ||F_e||_{p},  1/p = min_W
// (|W|-1)/|E(W)|
struct Gr {
  int n;
  bool on[MN][MN];
  Fn f[MN][MN];
  unsigned ms[MN][MN];
  unsigned nd[MN];
  Gr() {
    memset(on, 0, sizeof on);
    n = 0;
  }
}; // nd = block of original nodes
struct OE {
  int a, b, kind;
  double lam;
};
struct Mj {
  double t, tau;
};
static Mj mjc(int k, double tf) {
  int c = ci(k);
  double n2 = 0, I = 0;
  for (int i = 0; i < T_.n[c]; i++) {
    double f = T_.d[c][i] * T_.u[c][i];
    bool in = k == -1            ? i > 0
              : k == 4 || k == 5 ? i == 0
              : k == 6 || k == 7 ? i > 0
              : k == 8           ? i == 1
              : k == 9           ? i > 1
                                 : true;
    I += f * T_.d[c][i] * T_.d[c][i];
    if (in)
      n2 += f * f;
  }
  (void)I;
  return {tf * sqrt(n2), 0};
} // the majorant is applied to the listed part only
static Fn base(int k) {
  Fn F;
  memset(F.m, 0, sizeof F.m);
  if (k == 3) {
    F.c = 0;
    for (int i = 0; i < T_.n[0]; i++)
      F.m[i][i] = T_.d[0][i] * T_.alt[i];
    return F;
  }
  int c = ci(k);
  F.c = c;
  for (int i = 0; i < T_.n[c]; i++) {
    bool in = k == -1            ? i > 0
              : k == 4 || k == 5 ? i == 0
              : k == 6 || k == 7 ? i > 0
              : k == 8           ? i == 1
              : k == 9           ? i > 1
                                 : true;
    if (in)
      F.m[i][i] = T_.d[c][i] * T_.u[c][i];
  }
  return F;
}
static Fn mkfn(const OE &o) {
  Fn F = base(o.kind);
  int c = F.c;
  if (o.lam != 1)
    for (int i = 0; i < T_.n[c]; i++)
      if (!(c == 0 && i == 0))
        F.m[i][i] *= o.lam;
  return F;
}
struct Eng {
  double tf = 1, bb = 0;
  bool lo = false;
  double lI(int k) {
    if (k < 100)
      return log(T_.I[ci(k)]);
    Mj m = mjc(k - 101, tf);
    double x = T_.I[ci(k - 101)];
    return log(m.tau + (m.t + x * x / m.t) / 2);
  }
  double lN(int k, double p) {
    if (k < 100)
      return T_.lnorm(ci(k), p);
    Mj m = mjc(k - 101, tf);
    return log(m.tau + (m.t + exp(2 * T_.lnorm(ci(k - 101), 2 * p)) / m.t) / 2);
  }
  double err = 0, tol = 0;
  long leaves = 0;
  vector<OE> E;
  int N0;
  unsigned pend = 0; // edges waiting to be merged during a contraction (their
                     // endpoints are already in the blocks of g)
  double BL(const Gr &g, int a,
            int b) { // bound of Psi(g with nodes a,b identified (a<0: none));
                     // all present edges
    int id[MN];
    for (int i = 0; i < N0; i++)
      id[i] = -1;
    int k = 0;
    for (int i = 0; i < g.n; i++) {
      int l = (i == b && a >= 0) ? -1 : k++;
      if (l < 0)
        continue;
      for (int v = 0; v < N0; v++)
        if (g.nd[i] >> v & 1)
          id[v] = l;
    }
    if (a >= 0) {
      int l = id[__builtin_ctz(g.nd[a])];
      for (int v = 0; v < N0; v++)
        if (g.nd[b] >> v & 1)
          id[v] = l;
    }
    unsigned M = pend;
    for (int i = 0; i < g.n; i++)
      for (int j = i + 1; j < g.n; j++)
        if (g.on[i][j])
          M |= g.ms[i][j];
    int A[MN][MN] = {{0}};
    double bound = 1;
    int cnt[3] = {};
    for (size_t e = 0; e < E.size(); e++)
      if (M >> e & 1) {
        int x = E[e].a, y = E[e].b;
        if (id[x] < 0)
          id[x] = k++;
        if (id[y] < 0)
          id[y] = k++;
        x = id[x];
        y = id[y];
        int c = ci(E[e].kind);
        assert(c < 3 && E[e].lam == 1);
        if (x == y)
          bound *= T_.I[c];
        else {
          A[x][y]++;
          A[y][x]++;
          cnt[c]++;
        }
      }
    int num = 2, den = 1;
    for (int W = 1; W < (1 << k); W++) {
      int r = __builtin_popcount(W) - 1;
      if (r < 1)
        continue;
      int m = 0;
      for (int i = 0; i < k; i++)
        if (W >> i & 1)
          for (int j = i + 1; j < k; j++)
            if (W >> j & 1)
              m += A[i][j];
      if (m * den > num * r) {
        num = m;
        den = r;
      }
    }
    static thread_local double cache[25][9][3] = {};
    for (int c = 0; c < 3; c++)
      if (cnt[c]) {
        double &u = cache[num][den][c];
        if (!u) {
          int idx = min(T_.np - 1, num / (2 * den) - 1);
          int p = T_.pp[idx], r = idx == T_.np - 1 ? 0 : T_.pp[idx + 1];
          // Interpolate at num/den. Exponents before taking a 2*num-th root.
          int e = r ? p * (r * den - num) : 2 * p * den;
          assert(e >= 0 && e <= 2 * num);
          mpfr_t z;
          mpfr_init2(z, 100);
          mpfr_set_ui(z, 1, MPFR_RNDU);
          for (int j = 0; j < 2 * num; j++)
            mpfr_mul_d(z, z,
                       j < e ? T_.nm[idx][!!c]
                       : r   ? T_.nm[idx + 1][!!c]
                             : T_.I[c],
                       MPFR_RNDU);
          mpfr_rootn_ui(z, z, 2 * num, MPFR_RNDU);
          u = mpfr_get_d(z, MPFR_RNDU);
          mpfr_clear(z);
        }
        for (int j = 0; j < cnt[c]; j++)
          bound *= u;
      }
    return bound;
  }
  static void del(Gr &g, int v) {
    int l = g.n - 1;
    if (v != l) {
      for (int i = 0; i < l; i++)
        if (i != v) {
          int a = min(i, l), b = max(i, l);
          if (g.on[a][b]) {
            int p = min(i, v), q = max(i, v);
            g.on[p][q] = true;
            g.ms[p][q] = g.ms[a][b];
            g.f[p][q] = (i < v) ? g.f[a][b] : rev(g.f[a][b]);
            g.on[a][b] = false;
          }
        }
      g.nd[v] = g.nd[l];
    }
    g.n--;
  }
  // a dropped part of edge (i,j): r2*mult*Psi(rest/(ij)).  Hoelder bound if
  // tiny, otherwise one more application of the engine to the contracted graph
  // (all other edges listed)
  struct Pd {
    int x, y;
    Fn f;
    unsigned m;
  };
  vector<Pd> pq;
  double rtol = 0;
  long subs = 0;
  void drop(const Gr &g, int i, int j, double w) {
    double z = w * BL(g, i, j);
    bool repeated = false;
    for (auto &p : pq)
      if (min(p.x, p.y) == i && max(p.x, p.y) == j)
        repeated = true;
    if (z <= rtol || rtol == 0 || (repeated && getenv("COARSE"))) {
      err += z;
      return;
    }
    subs++;
    Gr c = g;
    vector<Pd> keep;
    keep.swap(pq);
    unsigned p0 = pend;
    pend = 0; // pending edges are put into the copy
    vector<Pd> all;
    for (int k = 0; k < c.n; k++)
      if (k != i && k != j && c.on[min(k, j)][max(k, j)]) {
        all.push_back({k, i, k < j ? c.f[k][j] : rev(c.f[j][k]),
                       c.ms[min(k, j)][max(k, j)]});
        c.on[min(k, j)][max(k, j)] = false;
      }
    for (auto &p : keep) {
      Pd q = p;
      if (q.x == j)
        q.x = i;
      if (q.y == j)
        q.y = i;
      if (q.x == q.y)
        w *= scal(q.f).I;
      else
        all.push_back(q);
    }
    c.nd[i] |= c.nd[j];
    int l = c.n - 1;
    auto mp = [&](int k) { return k == l && j != l ? j : k; };
    for (auto &p : all) {
      p.x = mp(p.x);
      p.y = mp(p.y);
    }
    del(c, j);
    putall(c, all, w);
    double x = run(c, w);
    err += w * x;
    pq.swap(keep);
    pend = p0;
  }
  void putall(Gr &g, vector<Pd> &L,
              double m) { // put the edges of L one after the other; the later
                          // ones are pending
    unsigned p0 = pend;
    vector<Pd> q0 = pq;
    for (size_t k = 0; k < L.size(); k++) {
      pq = q0;
      unsigned pm = p0;
      for (size_t l = k + 1; l < L.size(); l++) {
        pq.push_back(L[l]);
        pm |= L[l].m;
      }
      pend = pm;
      put(g, L[k].x, L[k].y, L[k].f, L[k].m, m);
    }
    pq = q0;
    pend = p0;
  }
  void put(Gr &g, int a, int b, const Fn &F, unsigned ms, double mult) {
    int i = min(a, b), j = max(a, b);
    Fn H = a < b ? F : rev(F);
    if (!g.on[i][j]) {
      g.on[i][j] = true;
      g.f[i][j] = H;
      g.ms[i][j] = ms;
      return;
    }
    double r2;
    Fn P = para(g.f[i][j], H, r2);
    assert(i != j);
    bool later = false;
    for (auto &p : pq)
      if (min(p.x, p.y) == i && max(p.x, p.y) == j)
        later = true;
    if (r2 * mult > 0 &&
        (g.n > 3 ||
         later)) { /* n<=3: an unlisted label on (i,j) would have to run through
                      a listed edge of the only other path: exact zero */
      g.on[i][j] = false;
      drop(g, i, j, r2 * mult);
      g.on[i][j] = true;
    }
    g.f[i][j] = P;
    g.ms[i][j] |= ms;
  }
  void contract(Gr &g, int a, int b, double m2) {
    vector<Pd> mv;
    for (int i = 0; i < g.n; i++)
      if (i != a && i != b && g.on[min(i, b)][max(i, b)]) {
        mv.push_back({i, a, i < b ? g.f[i][b] : rev(g.f[b][i]),
                      g.ms[min(i, b)][max(i, b)]});
        g.on[min(i, b)][max(i, b)] = false;
      }
    g.nd[a] |= g.nd[b];
    int l = g.n - 1;
    auto mp = [&](int k) { return k == l && b != l ? b : k; };
    for (auto &p : mv) {
      p.x = mp(p.x);
      p.y = mp(p.y);
    }
    del(g, b);
    putall(g, mv, m2);
  }
  double run(Gr g, double mult) {
    double sc = 1;
    for (;;) {
      bool ch = false;
      for (int v = 0; v < g.n; v++) {
        int nb[MN], k = 0;
        for (int i = 0; i < g.n; i++)
          if (i != v && g.on[min(i, v)][max(i, v)])
            nb[k++] = i;
        if (k == 0) {
          if (g.n == 1) {
            leaves++;
            return sc;
          }
          del(g, v);
          ch = true;
          break;
        }
        if (k == 1) {
          int a = min(v, nb[0]), b = max(v, nb[0]);
          const Fn &F = g.f[a][b];
          if (F.c != 0)
            return 0;
          sc *= F.m[0][0];
          g.on[a][b] = false;
          if (sc == 0)
            return 0;
          del(g, v);
          ch = true;
          break;
        }
        if (k == 2) {
          int a = nb[0], b = nb[1];
          Fn F = a < v ? g.f[a][v] : rev(g.f[v][a]);
          Fn G = v < b ? g.f[v][b] : rev(g.f[b][v]);
          if (F.c != G.c)
            return 0;
          Fn H = series(F, G);
          unsigned m = g.ms[min(a, v)][max(a, v)] | g.ms[min(b, v)][max(b, v)];
          g.on[min(a, v)][max(a, v)] = false;
          g.on[min(b, v)][max(b, v)] = false;
          del(g, v);
          int l = g.n;
          if (a == l)
            a = v;
          if (b == l)
            b = v;
          put(g, a, b, H, m, mult * sc);
          ch = true;
          break;
        }
      }
      if (ch)
        continue;
      break;
    }
    if (tol > 0) {
      double z = mult * sc * BL(g, -1, -1);
      if (z <= tol) {
        err += z;
        leaves++;
        return 0;
      }
    }
    if (S6_.on &&
        g.n == 4) { // complete graph on 4 nodes: exact value on the tabulated
                    // representations; anything outside by rule (4)
      const Fn *f[6] = {&g.f[0][1], &g.f[0][2], &g.f[0][3],
                        &g.f[1][2], &g.f[1][3], &g.f[2][3]};
      double r = S6_.eval(f);
      static const int E4[6][2] = {{0, 1}, {0, 2}, {0, 3},
                                   {1, 2}, {1, 3}, {2, 3}};
      int nl = S6_.nl;
      for (int e = 0; e < 6; e++) {
        int c = f[e]->c, n = T_.n[c];
        double x = 0;
        for (int i = 0; i < n; i++)
          for (int j = 0; j < n; j++)
            if ((i >= nl || j >= nl) && f[e]->m[i][j] != 0)
              x = max(x, f[e]->m[i][j] / (T_.d[c][i] * T_.d[c][j]));
        if (x > 0) {
          Gr h = g;
          h.on[E4[e][0]][E4[e][1]] = false;
          contract(h, E4[e][0], E4[e][1], mult * sc * x);
          r += x * run(h, mult * sc * x);
        }
      }
      leaves++;
      return sc * r;
    }
    // core edges ordered by a heuristic weight; the best of the first `cand[n]`
    // choices is kept (each choice is a valid bound)
    struct C {
      double w;
      int i, j;
    };
    C cs[28];
    int nc = 0;
    for (int i = 0; i < g.n; i++)
      for (int j = i + 1; j < g.n; j++)
        if (g.on[i][j]) {
          Sc s = scal(g.f[i][j]);
          cs[nc++] = {s.X + (s.f0 > 0 ? 0 : 1e3) +
                          (s.f0 > 0 && s.f0 < s.X ? 10 : 0),
                      i, j};
        }
    std::sort(cs, cs + nc, [](const C &x, const C &y) {
      if (x.w != y.w)
        return x.w < y.w;
      return x.i == y.i ? x.j < y.j : x.i < y.i;
    });
    int m = min(nc, cand[g.n]);
    double br = 0, be = 0, bt = -1, e0 = err;
    vector<Pd> pq0 = pq;
    unsigned pe0 = pend;
    for (int k = 0; k < m; k++) {
      err = e0;
      pq = pq0;
      pend = pe0;
      Gr h = g;
      int ba = cs[k].i, bb = cs[k].j;
      Sc s = scal(h.f[ba][bb]);
      h.on[ba][bb] = false;
      double r = 0;
      double w0 = s.f0 > s.X ? s.f0 - s.X : 0;
      if (w0 > 0)
        r += w0 * run(h, mult * sc * w0);
      double m2 = mult * sc * s.X;
      if (m2 > 0) {
        contract(h, ba, bb, m2);
        r += s.X * run(h, m2);
      }
      double tot = mult * sc * r + (err - e0);
      if (bt < 0 || tot < bt) {
        bt = tot;
        br = r;
        be = err;
      }
    }
    err = be;
    pq = pq0;
    pend = pe0;
    return sc * br;
  }
  int cand[MN + 1] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
  // full bound, all representations included
  double psi(int n, const vector<std::array<int, 2>> &ed,
             const vector<int> &kind, double rt, const double *lam = nullptr,
             double *mainv = nullptr) {
    rup();
    rtol = rt;
    pq.clear();
    pend = 0;
    subs = 0;
    E.clear();
    N0 = n;
    err = 0;
    tol = 0;
    leaves = 0;
    Gr g;
    g.n = n;
    for (int i = 0; i < n; i++)
      g.nd[i] = 1u << i;
    for (size_t e = 0; e < ed.size(); e++)
      if (kind[e] != -2)
        E.push_back({ed[e][0], ed[e][1], kind[e], lam ? lam[e] : 1.});
    double b = 0;
    Gr full = g;
    vector<std::array<double, 2>> xr;
    for (size_t e = 0; e < E.size(); e++) {
      int i = min(E[e].a, E[e].b), j = max(E[e].a, E[e].b);
      if (full.on[i][j]) {
        fprintf(stderr, "multi-edge\n");
        exit(1);
      }
      Fn F;
      if (E[e].kind < 100)
        F = mkfn(E[e]);
      else {
        Mj m = mjc(E[e].kind - 101, tf);
        Fn B = base(E[e].kind - 101);
        double r2;
        F = para(B, rev(B), r2);
        for (int x = 0; x < MK; x++)
          for (int y = 0; y < MK; y++)
            if (x < T_.n[0] && y < T_.n[0])
              F.m[x][y] /= 2 * m.t;
        F.m[0][0] += m.t / 2 + m.tau;
        xr.push_back({(double)e, r2 / (2 * m.t)});
      }
      full.on[i][j] = true;
      full.ms[i][j] = 1u << e;
      full.f[i][j] = E[e].a < E[e].b ? F : rev(F);
    }
    for (size_t e = 0; e < E.size(); e++) {
      int i = min(E[e].a, E[e].b), j = max(E[e].a, E[e].b);
      full.on[i][j] = false;
      if (E[e].kind < 100 && !lo)
        b += yk(E[e].kind) * E[e].lam * BL(full, i, j);
      full.on[i][j] = true;
    }
    for (auto &x : xr) {
      int e = (int)x[0], i = min(E[e].a, E[e].b), j = max(E[e].a, E[e].b);
      full.on[i][j] = false;
      if (x[1] > 0)
        drop(full, i, j, x[1]);
      full.on[i][j] = true;
    }
    bb = b;
    double r = run(full, 1.);
    if (mainv)
      *mainv = r;
    return (r + err + b) * (1 + 1e-10);
  }
  // all-charged octahedron: exact table + everything outside it by rule (4)
  // applied to one or two edges
  double psi8(const vector<std::array<int, 2>> &ed, const vector<int> &kind,
              double rt, double *parts = nullptr) {
    int code = 0;
    for (int e = 0; e < 12; e++)
      code = code * 3 + kind[e];
    rup();
    double r = S8_.mainq.at(code);
    rtol = rt;
    pq.clear();
    pend = 0;
    subs = 0;
    E.clear();
    N0 = 6;
    err = 0;
    tol = 0;
    leaves = 0;
    Gr full;
    full.n = 6;
    for (int i = 0; i < 6; i++)
      full.nd[i] = 1u << i;
    double b = 0;
    for (int e = 0; e < 12; e++)
      E.push_back({ed[e][0], ed[e][1], kind[e], 1.});
    for (int e = 0; e < 12; e++) {
      int i = min(E[e].a, E[e].b), j = max(E[e].a, E[e].b);
      Fn F = mkfn(E[e]);
      full.on[i][j] = true;
      full.ms[i][j] = 1u << e;
      full.f[i][j] = E[e].a < E[e].b ? F : rev(F);
    }
    for (int e = 0; e < 12; e++) {
      int i = min(E[e].a, E[e].b), j = max(E[e].a, E[e].b);
      full.on[i][j] = false;
      b += yk(E[e].kind) * BL(full, i, j);
      full.on[i][j] = true;
    }
    auto sel = [&](int e, double w0, double w1, double wh, double wo) {
      int c = kind[e];
      Fn F;
      F.c = c;
      memset(F.m, 0, sizeof F.m);
      for (int i = 0; i < T_.n[c]; i++) {
        double w = wo;
        for (int k = 0; k < 5; k++)
          if (S8_.hv[c][k] == i)
            w = k < 2 ? w0 : k == 2 ? w1 : wh;
        F.m[i][i] = w * T_.d[c][i] * T_.u[c][i];
      }
      return F;
    }; // weights for {3,6b}, 15, {15',24}, others
    auto X = [&](const Fn &F) {
      double x = 0;
      for (int i = 0; i < T_.n[F.c]; i++)
        x += F.m[i][i] / (T_.d[F.c][i] * T_.d[F.c][i]);
      return x;
    };
    double r1 = 0, r2 = 0, r3 = 0;
    for (int e = 0; e < 12; e++) {
      int i = min(E[e].a, E[e].b), j = max(E[e].a, E[e].b);
      double x = X(sel(e, 0, 0, 0, 1));
      Gr h = full;
      h.on[i][j] = false;
      if (x > 0) {
        contract(h, i, j, x);
        r1 += x * run(h, x);
      }
      for (int f = e + 1; f < 12; f++)
        for (int z = 0; z < 2; z++) {
          Fn Fe = z ? sel(e, 0, 1, 0, 0) : sel(e, 0, 0, 1, 0),
             Ff =
                 z ? sel(f, 0, 1. / 3 * (1 + 1e-15), 1, 0) : sel(f, 0, 1, 1, 0);
          double best = -1, bs = 0,
                 e0 = err; // rule (4) on e or on f; the better bound
          for (int w = 0; w < 2; w++) {
            int a = w ? f : e, b2 = w ? e : f;
            const Fn &A = w ? Ff : Fe, &B = w ? Fe : Ff;
            double y = X(A);
            int i1 = min(E[a].a, E[a].b), j1 = max(E[a].a, E[a].b),
                k = min(E[b2].a, E[b2].b), l = max(E[b2].a, E[b2].b);
            Gr q = full;
            q.f[k][l] = E[b2].a < E[b2].b ? B : rev(B);
            q.on[i1][j1] = false;
            err = e0;
            contract(q, i1, j1, y);
            double v = y * run(q, y);
            if (best < 0 || v + err - e0 < best + bs) {
              best = v;
              bs = err - e0;
            }
          }
          err = e0 + bs;
          r2 += best;
          if (z)
            r3 += best;
        }
    }
    if (parts) {
      parts[5] = r3;
      parts[0] = r;
      parts[1] = r1;
      parts[2] = r2;
      parts[3] = err;
      parts[4] = b;
    }
    return (r + r1 + r2 + err + b) * (1 + 1e-10);
  }
  double half(int n, const vector<std::array<int, 2>> &ed,
              const vector<int> &kind, double rt, int a,
              int b) { // Psi of the graph with b removed, a doubled (copy in
                       // b's place), inner edges majorised
    vector<std::array<int, 2>> e2;
    vector<int> k2;
    for (size_t e = 0; e < ed.size(); e++) {
      if (kind[e] == -2)
        continue;
      int x = ed[e][0], y = ed[e][1];
      if (x == b || y == b)
        continue;
      if (x == a || y == a) {
        e2.push_back({x, y});
        k2.push_back(kind[e]);
        int k = kind[e];
        int kc = k;
        if (T_.N == 3) {
          if (k == 1 || k == 4 || k == 6)
            kc = k + 1;
          else if (k == 2 || k == 5 || k == 7)
            kc = k - 1;
        } // conjugate function on the copy
        e2.push_back({x == a ? b : x, y == a ? b : y});
        k2.push_back(kc);
      } else {
        e2.push_back({x, y});
        k2.push_back(101 + kind[e]);
      }
    }
    return psi(n, e2, k2, rt);
  }
  // Psi <= sqrt(Psi_a Psi_b) for the listed functions + unlisted parts (rule 4)
  // of the original graph
  double cs(int n, const vector<std::array<int, 2>> &ed,
            const vector<int> &kind, double rt, int a, int b, bool sym,
            double b0) {
    double best = -1;
    lo = true;
    for (double f : {1., 1.6}) {
      tf = f;
      double x = half(n, ed, kind, rt, a, b),
             y = sym ? x : half(n, ed, kind, rt, b, a);
      double z = (sqrt(x * y) + b0) * (1 + 1e-10);
      if (best < 0 || z < best)
        best = z;
    }
    lo = false;
    tf = 1;
    return best;
  }
};
