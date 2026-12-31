// sums N dir : all lattice sums on the 2^3 torus from the vertex tables
// T0,T1,T2,TN,TL,TB,TW in dir
#include "col.hpp"
#include "rnd.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
using std::max;
using std::string;
using std::vector;
int main(int c, char **v) {
  rup_all();
  int N = atoi(v[1]);
  string dir = v[2];
  bool doG = c > 3 ? atoi(v[3]) : true;
  Pat P(N, 3);
  int tot = P.pw[12], T6 = P.pw[6];
  auto t0 = std::chrono::steady_clock::now();
  auto el = [&] {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
        .count();
  };
  const double INF =
      1 + 4e-13; // covers the rounding of at most 10^3 successive operations
                 // per term and the 4th roots
  auto rd = [&](const char *n) {
    vector<std::array<double, 3>> r;
    FILE *f = fopen((dir + "/" + n).c_str(), "r");
    if (!f) {
      perror(n);
      exit(1);
    }
    double a, b, x;
    while (read_up(f, "%lf %lf %lf", &a, &b, &x) == 3)
      r.push_back({a, b, x});
    fclose(f);
    return r;
  };
  auto rt = [&](double x) { return sqrt(sqrt(x)) * (1 + 1e-14); };
  auto expand = [&](const char *n) {
    vector<double> T(tot, -1);
    for (auto &r : rd(n))
      for (size_t s = 0; s < P.sym.size(); s++)
        for (int j = 0; j < 2; j++)
          T[P.apply((int)r[0], s, j)] = rt(r[2]);
    return T;
  };
  Lat L(N);
  int di = L.piv.size(), dc = L.cyc.size();
  long nT = 1, nC = 1;
  for (int i = 0; i < di; i++)
    nT *= N;
  for (int i = 0; i < dc; i++)
    nC *= N;
  int H = T6;
  vector<uint16_t> add(H * H);
  for (int a = 0; a < H; a++)
    for (int b = 0; b < H; b++) {
      int x = a, y = b, r = 0;
      for (int i = 0; i < 6; i++) {
        r += ((x % N + y % N) % N) * P.pw[i];
        x /= N;
        y /= N;
      }
      add[a * H + b] = r;
    }
  auto code = [&](const int *q, int w, int &lo, int &hi) {
    lo = hi = 0;
    for (int i = 0; i < 6; i++) {
      lo += q[L.vp[w][i]] * P.pw[i];
      hi += q[L.vp[w][6 + i]] * P.pw[i];
    }
  };
  vector<uint16_t> cl(nC * 16);
  vector<int> cw(nC * 3), cn(nC);
  for (long k = 0; k < nC; k++) {
    int q[24] = {0};
    long x = k;
    for (int i = 0; i < dc; i++) {
      int a = x % N;
      x /= N;
      if (a)
        for (int l = 0; l < 24; l++)
          q[l] = (q[l] + a * L.cyc[i][l]) % N;
    }
    int tt[24];
    L.bd(q, tt);
    for (int l = 0; l < 24; l++)
      if (tt[l])
        exit(9);
    for (int w = 0; w < 8; w++) {
      int lo, hi;
      code(q, w, lo, hi);
      cl[16 * k + 2 * w] = lo;
      cl[16 * k + 2 * w + 1] = hi;
    }
    // homology class: intersection with the lines normal to each plane:  xy
    // plaquettes at (x,y)=(0,0), z=0,1 etc.
    cw[3 * k] = (q[L.pl(0, 0)] + q[L.pl(0, 4)]) % N;
    cw[3 * k + 1] = (q[L.pl(1, 0)] + q[L.pl(1, 2)]) % N;
    cw[3 * k + 2] = (q[L.pl(2, 0)] + q[L.pl(2, 1)]) % N;
    int n = 0;
    for (int l = 0; l < 24; l++)
      n += q[l] != 0;
    cn[k] = n;
  }
  auto closed = [&](const vector<double> &T, const int *lo, const int *hi,
                    double *mx = nullptr) {
    double s = 0;
    for (long k = 0; k < nC; k++) {
      double a = 1;
      for (int w = 0; w < 8; w++)
        a *= T[add[cl[16 * k + 2 * w] * H + lo[w]] +
               H * add[cl[16 * k + 2 * w + 1] * H + hi[w]]];
      s += a;
    }
    return s * INF;
  };
  int z8[8] = {0};
  // (a) t = W_00
  auto T0 = expand("T0.txt");
  double Zn = 0;
  {
    vector<double> F(4096, -1);
    for (auto &r : rd("TN.txt"))
      for (auto &g : P.sym) {
        int k = (int)r[0], m = 0;
        for (int e = 0; e < 12; e++)
          if (k >> e & 1)
            m |= 1 << g[e][0];
        F[m] = rt(r[2]);
      }
    double s = 0;
    for (int S = 1; S < (1 << 24); S++) {
      double a = 1;
      for (int w = 0; w < 8 && a > 0; w++) {
        int m = 0;
        for (int i = 0; i < 12; i++)
          m |= (S >> L.vp[w][i] & 1) << i;
        a *= F[m];
      }
      s += a;
    }
    Zn = s * (1 + 4e-9);
  } // 2^24 additions
  double wcl[8] = {0};
  double plane = 0;
  int npl = 0;
  for (long k = 1; k < nC; k++) {
    double a = 1;
    for (int w = 0; w < 8; w++)
      a *= T0[cl[16 * k + 2 * w] + H * cl[16 * k + 2 * w + 1]];
    int h =
        (cw[3 * k] != 0) + 2 * (cw[3 * k + 1] != 0) + 4 * (cw[3 * k + 2] != 0);
    wcl[h] += a;
    if (cn[k] == 4) {
      plane += a;
      npl++;
    }
  }
  double tcl = 0;
  for (double x : wcl)
    tcl += x * INF;
  printf("Zn %.17e\nTCL %.17e planes %.10e count %d nullhom %.6e\n", Zn, tcl,
         plane, npl, wcl[0]);
  if (c > 3 && v[3][0] == 'z')
    return 0;
  // (b) vacuum column
  auto T1 = expand("T1.txt");
  auto S = L.syms();
  struct Orb {
    long i;
    int n, w;
  };
  auto tv = [&](long k, int *t, int *q) {
    for (int l = 0; l < 24; l++)
      t[l] = q[l] = 0;
    for (int i = 0; i < di; i++) {
      int a = k % N;
      k /= N;
      if (a)
        for (int l = 0; l < 24; l++) {
          t[l] = (t[l] + a * L.imb[i][l]) % N;
          q[l] = (q[l] + a * L.q0[i][l]) % N;
        }
    }
  };
  auto act = [&](const Lat::Sy &s, int j, const int *t, int *y) {
    for (int l = 0; l < 24; l++) {
      int x = t[l];
      if ((s.s[l] < 0) != (j == 1))
        x = (N - x) % N;
      y[s.l[l]] = x;
    }
  };
  {
    vector<uint8_t> seen(nT, 0);
    vector<Orb> orb;
    for (long k = 0; k < nT; k++)
      if (!seen[k]) {
        int t[24], q[24], w = 0, n = 0;
        tv(k, t, q);
        for (int l = 0; l < 24; l++)
          w += t[l] != 0;
        for (auto &s : S)
          for (int j = 0; j < 2; j++) {
            int y[24];
            act(s, j, t, y);
            long m = L.tindex(y);
            if (!seen[m]) {
              seen[m] = 1;
              n++;
            }
          }
        orb.push_back({k, n, w});
      }
    vector<double> A(orb.size());
    long nsum = 0;
    for (auto &o : orb)
      nsum += o.n;
    if (nsum != nT)
      exit(8);
    for (size_t o = 0; o < orb.size(); o++) {
      int t[24], q[24], lo[8], hi[8];
      tv(orb[o].i, t, q);
      for (int w = 0; w < 8; w++)
        code(q, w, lo[w], hi[w]);
      A[o] = closed(T1, lo, hi);
    }
    double V = 0, V4 = 0, VR = 0;
    for (size_t o = 0; o < orb.size(); o++)
      if (orb[o].w) {
        V += orb[o].n * A[o] * A[o];
        if (orb[o].w != 4)
          VR += orb[o].n * A[o] * A[o];
        if (orb[o].w == 4)
          V4 += orb[o].n * A[o] * A[o];
        if (orb[o].w == 4)
          printf("  |t|=4 orbit n=%d amp %.8e\n", orb[o].n, A[o]);
      }
    printf("V6 %.17e\n", VR * INF);
    printf("V2 %.17e part4 %.8e orbits %zu\n", V * INF, V4, orb.size());
  }
  // (c) states with t=0 : a neutral, non-trivial exactly on a link set S (all
  // 2^24 sets, up to symmetry)
  vector<int> qix(tot, -1);
  int nq = 0;
  for (int k = 0; k < tot; k++) {
    int q[12], t[6];
    P.digits(k, q);
    P.need(q, t);
    bool z = true;
    for (int i = 0; i < 6; i++)
      z &= t[i] == 0;
    if (z)
      qix[k] = nq++;
  }
  vector<int> cix(nC * 8);
  for (long k = 0; k < nC; k++)
    for (int w = 0; w < 8; w++)
      cix[8 * k + w] = qix[cl[16 * k + 2 * w] + H * cl[16 * k + 2 * w + 1]];
  {
    auto mapm = [&](int m, int g) {
      int r = 0;
      for (int i = 0; i < 6; i++)
        if (m >> i & 1)
          r |= 1 << P.node[g][i];
      return r;
    };
    vector<double> M1((long)nq * 64, 0), M2((long)nq * 64, 0);
    vector<const char *> mn = {"M1.txt", "M2.txt"};
    if (FILE *f = fopen((dir + "/M2b.txt").c_str(), "r")) {
      fclose(f);
      mn.push_back("M2b.txt");
    }
    for (size_t two = 0; two < mn.size(); two++) {
      auto &M = two ? M2 : M1;
      for (auto &r : rd(mn[two]))
        for (size_t s = 0; s < P.sym.size(); s++)
          for (int j = 0; j < 2; j++) {
            double &x = M[(long)qix[P.apply((int)r[0], s, j)] * 64 +
                          mapm((int)r[1], s)];
            double y = rt(r[2]);
            if (two < 2 || y < x)
              x = y;
          }
      for (int k = 0; k < tot; k++)
        if (qix[k] >= 0)
          M[(long)qix[k] * 64] = T0[k];
    }
    auto S = L.syms();
    vector<std::array<int, 2>> so;
    {
      vector<uint8_t> seen(1 << 24, 0);
      for (int s = 1; s < (1 << 24); s++)
        if (!seen[s]) {
          bool ok = true;
          for (int w = 0; w < 8 && ok; w++) {
            int d = 0;
            for (int m = 0; m < 3; m++)
              d += (s >> L.link(w, m) & 1) + (s >> L.link(L.sh(w, m), m) & 1);
            if (d == 1)
              ok = false;
          }
          if (!ok)
            continue;
          int n = 0;
          for (auto &g : S) {
            int r = 0;
            for (int l = 0; l < 24; l++)
              if (s >> l & 1)
                r |= 1 << g.l[l];
            if (!seen[r]) {
              seen[r] = 1;
              n++;
            }
          }
          so.push_back({s, n});
        }
    }
    double v0 = 0, g0 = 0, vv[25] = {0};
    for (size_t o = 0; o < so.size(); o++) {
      int s = so[o][0];
      vector<double> c1[8], c2[8];
      for (int w = 0; w < 8; w++) {
        int m = 0;
        for (int d = 0; d < 3; d++)
          m |= (s >> L.link(w, d) & 1) << (2 * d) |
               (s >> L.link(L.sh(w, d), d) & 1) << (2 * d + 1);
        c1[w].resize(nq);
        c2[w].resize(nq);
        for (int i = 0; i < nq; i++) {
          c1[w][i] = M1[(long)i * 64 + m];
          c2[w][i] = M2[(long)i * 64 + m];
        }
      }
      double a = 0, b = 0;
      for (long k = 0; k < nC; k++) {
        const int *x = &cix[8 * k];
        double p = 1, r = 1;
        for (int w = 0; w < 8; w++) {
          p *= c1[w][x[w]];
          r *= c2[w][x[w]];
        }
        a += p;
        b += r;
      }
      v0 += so[o][1] * a * a * (1 + 1e-12);
      g0 += so[o][1] * b * (1 + 1e-12);
      vv[__builtin_popcount(s)] += so[o][1] * a * a;
    }
    printf("V0 %.17e\nG0 %.17e  neutral supports %zu orbits;  by size:",
           v0 * INF, g0 * INF, so.size());
    for (int i = 0; i < 25; i++)
      if (vv[i] > 0)
        printf(" %d:%.2e", i, vv[i]);
    puts("");
  }
  fprintf(stderr, "column done %.1fs\n", el());
  if (!doG)
    return 0;
  // (d) diagonal blocks ||P_t M P_t|| summed over t in each flux class
  vector<double> T2(tot * 1L, -1);
  T2.assign((long)nq * T6,
            -1); /* all tables are upper bounds: take the minimum */
  auto tap = [&](int t, int g, int cj) {
    int r = 0;
    for (int i = 0; i < 6; i++) {
      int x = t % N;
      t /= N;
      if (cj)
        x = (N - x) % N;
      r += x * P.pw[P.node[g][i]];
    }
    return r;
  };
  vector<const char *> t2n;
  for (auto z : {"T2.txt", "T2f.txt", "T2g.txt"})
    if (FILE *f = fopen((dir + "/" + z).c_str(), "r")) {
      fclose(f);
      t2n.push_back(z);
    }
  for (auto nm : t2n)
    for (auto &r : rd(nm))
      for (size_t s = 0; s < P.sym.size(); s++)
        for (int j = 0; j < 2; j++)
          for (int f = 0; f < 2; f++) {
            double &x = T2[(long)qix[P.apply((int)r[0], s, j)] * T6 +
                           tap((int)r[1], s, j ^ f)];
            double y = rt(r[2]);
            if (x < 0 || y < x)
              x = y;
          }
  // L2 bound  k_t^{1/2} ||B_q||_2 : constants and dressing table
  double X1, L1, X0, L0, n1, n0;
  bool cr = true;
  {
    FILE *f = fopen((dir + "/crude.txt").c_str(), "r");
    if (!f) {
      cr = false;
      f = fopen("/dev/null", "r");
    } else if (read_up(f, "%lf %lf %lf %lf %lf %lf", &X1, &L1, &X0, &L0, &n1,
                      &n0) != 6)
      exit(5);
    fclose(f);
  }
  vector<double> bq(nC, 1e300);
  if (cr && getenv("TPB")) {
    vector<double> F(4096, -1);
    for (auto &r : rd("TP.txt"))
      for (auto &g : P.sym) {
        int k = (int)r[0], m = 0;
        for (int e = 0; e < 12; e++)
          if (k >> e & 1)
            m |= 1 << g[e][0];
        F[m] = sqrt(sqrt(sqrt(r[2]))) * (1 + 1e-14);
      }
    for (long k = 0; k < nC; k++) {
      double a = 1;
      for (int w = 0; w < 8; w++) {
        int cd = cl[16 * k + 2 * w] + H * cl[16 * k + 2 * w + 1], m = 0;
        for (int e = 0; e < 12; e++) {
          if (cd % N)
            m |= 1 << e;
          cd /= N;
        }
        a *= F[m];
      }
      bq[k] = a * pow(n1, cn[k]) * pow(n0, 24 - cn[k]) * (1 + 1e-12);
    }
    double s = 0, sd = 0;
    for (long k = 0; k < nC; k++) {
      s += bq[k];
      if (cn[k] >= 8)
        sd += bq[k];
    }
    printf("CRUDE sum_q ||B_q|| %.4f  (|q|>=8: %.4f)\n", s, sd);
  }
  auto ksq = [&](const int *t) {
    if (!cr)
      return 1.;
    int lab[8];
    for (int i = 0; i < 8; i++)
      lab[i] = i;
    double k = 1;
    auto join = [&](int a, int b) {
      int x = lab[a], y = lab[b];
      for (int &z : lab)
        if (z == y)
          z = x;
    };
    for (int l = 0; l < 24; l++)
      if (t[l]) {
        int a = l / 3, b = L.sh(a, l % 3);
        if (lab[a] == lab[b])
          k *= L1;
        else {
          k *= X1;
          join(a, b);
        }
      } // neutral links: loops <=1+L0; the others by deletion/contraction on
        // set partitions
    typedef std::array<int8_t, 8> Pt;
    std::vector<std::pair<Pt, double>> cur, nx;
    Pt p;
    for (int i = 0; i < 8; i++)
      p[i] = lab[i];
    auto canon = [&](Pt q) {
      int8_t m[8];
      for (auto &x : m)
        x = -1;
      int n = 0;
      for (auto &x : q) {
        if (m[x] < 0)
          m[x] = n++;
        x = m[x];
      }
      return q;
    };
    cur.push_back({canon(p), k});
    for (int l = 0; l < 24; l++)
      if (!t[l]) {
        int a = l / 3, b = L.sh(a, l % 3);
        nx.clear();
        for (auto &c : cur) {
          if (c.first[a] == c.first[b])
            nx.push_back({c.first, c.second * (1 + L0)});
          else {
            nx.push_back({c.first, c.second * (1 - X0)});
            Pt q = c.first;
            int8_t y = q[b];
            for (auto &z : q)
              if (z == y)
                z = q[a];
            nx.push_back({canon(q), c.second * X0});
          }
        }
        std::sort(nx.begin(), nx.end(),
                  [](auto &x, auto &y) { return x.first < y.first; });
        cur.clear();
        for (auto &c : nx) {
          if (!cur.empty() && cur.back().first == c.first)
            cur.back().second += c.second;
          else
            cur.push_back(c);
        }
      }
    double s = 0;
    for (auto &c : cur)
      s += c.second;
    return sqrt(s) * (1 + 1e-12);
  };
  // orbits of all link cycles, by flux class type; winding generators
  vector<std::array<int, 3>> types = {
      {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {1, 1, 1}};
  if (N == 3) {
    types.push_back({1, 2, 0});
    types.push_back({1, 1, 2});
  } // classes up to symmetry (reflections flip signs) -> only first four
    // needed; the others are checks
  for (size_t ty = 0; ty < 4; ty++) {
    auto e = types[ty];
    int wv[24] = {0};
    for (int m = 0; m < 3; m++) {
      wv[L.link(0, m)] += e[m];
      wv[L.link(L.sh(0, m), m)] += e[m];
    }
    vector<Lat::Sy> St;
    vector<int> Sj; // stabiliser of the class
    auto flux = [&](const int *t, int *f) {
      for (int m = 0; m < 3; m++) {
        int s = 0;
        for (int w = 0; w < 8; w++)
          if (!(w >> m & 1))
            s += t[L.link(w, m)];
        f[m] = s % N;
      }
    };
    int f0[3];
    flux(wv, f0);
    for (auto &s : S)
      for (int j = 0; j < 2; j++) {
        int y[24], f1[3];
        act(s, j, wv, y);
        flux(y, f1);
        if (f1[0] == f0[0] && f1[1] == f0[1] && f1[2] == f0[2]) {
          St.push_back(s);
          Sj.push_back(j);
        }
      }
    vector<uint8_t> seen(nT, 0);
    vector<Orb> orb;
    auto idx = [&](const int *t) {
      int y[24];
      for (int l = 0; l < 24; l++)
        y[l] = t[l];
      long r = 0;
      for (int i = di - 1; i >= 0; i--)
        r = r * N + (y[L.piv[i]] + N - wv[L.piv[i]]) % N;
      return r;
    };
    for (long k = 0; k < nT; k++)
      if (!seen[k]) {
        int t[24], q[24], w = 0, n = 0;
        tv(k, t, q);
        for (int l = 0; l < 24; l++) {
          t[l] = (t[l] + wv[l]) % N;
          w += t[l] != 0;
        }
        for (size_t s = 0; s < St.size(); s++) {
          int y[24];
          act(St[s], Sj[s], t, y);
          long m = idx(y);
          if (!seen[m]) {
            seen[m] = 1;
            n++;
          }
        }
        orb.push_back({k, n, w});
      }
    long nsum = 0;
    for (auto &o : orb)
      nsum += o.n;
    if (nsum != nT)
      exit(7);
    vector<double> A(orb.size()), KT(orb.size());
    static double TQ[25][25];
    for (auto &r : TQ)
      for (double &x : r)
        x = 0;
    for (size_t o = 0; o < orb.size(); o++) {
      int t[24], q[24];
      tv(orb[o].i, t, q);
      for (int l = 0; l < 24; l++)
        t[l] = (t[l] + wv[l]) % N;
      const double *R[8];
      vector<double> col[8];
      for (int w = 0; w < 8; w++) {
        int cd = 0;
        for (int m = 0; m < 3; m++) {
          cd += t[L.link(w, m)] * P.pw[2 * m];
          cd += (N - t[L.link(L.sh(w, m), m)]) % N * P.pw[2 * m + 1];
        }
        col[w].resize(nq);
        for (int i = 0; i < nq; i++)
          col[w][i] = T2[(long)i * T6 + cd];
        if (*min_element(col[w].begin(), col[w].end()) < 0)
          exit(6);
        R[w] = col[w].data();
      }
      double kt = ksq(t), s = 0;
      KT[o] = kt * kt * (1 + 1e-14);
      for (long k = 0; k < nC; k++) {
        const int *x = &cix[8 * k];
        s += (R[0][x[0]] * R[1][x[1]] * R[2][x[2]] * R[3][x[3]] * R[4][x[4]] *
              R[5][x[5]] * R[6][x[6]] * R[7][x[7]]);
      }
      A[o] = s * INF;
      if (getenv("DBG")) {
        double bz[25] = {0};
        for (long k = 0; k < nC; k++) {
          const int *x = &cix[8 * k];
          double p = 1;
          for (int w = 0; w < 8; w++)
            p *= R[w][x[w]];
          bz[cn[k]] += std::min(p, kt * bq[k]);
        }
        for (int i = 0; i < 25; i++)
          TQ[orb[o].w][i] += orb[o].n * bz[i];
      }
    }
    if (getenv("DBG"))
      for (int i = 0; i < 25; i++) {
        double z = 0;
        for (int j = 0; j < 25; j++)
          z += TQ[i][j];
        if (z > 0) {
          printf("TQ flux %zu |t|=%2d:", ty, i);
          double lo[6] = {0};
          for (int j = 0; j < 25; j++)
            lo[j == 0    ? 0
               : j <= 6  ? 1
               : j <= 9  ? 2
               : j <= 12 ? 3
               : j <= 16 ? 4
                         : 5] += TQ[i][j];
          for (double y : lo)
            printf(" %.2e", y);
          puts("");
        }
      }
    {
      double by[25] = {0};
      for (size_t o = 0; o < orb.size(); o++)
        by[orb[o].w] += orb[o].n * A[o];
      printf("  by|t|:");
      for (int i = 0; i < 25; i++)
        if (by[i] > 0)
          printf(" %d:%.3e", i, by[i]);
      puts("");
    }
    {
      double by[25] = {0}, bk[25] = {0};
      for (size_t o = 0; o < orb.size(); o++) {
        by[orb[o].w] += orb[o].n * A[o];
        bk[orb[o].w] += orb[o].n * KT[o];
      }
      for (int i = 0; i < 25; i++)
        if (by[i] > 0)
          printf("DT %zu %d %.17e %.17e\n", ty, i, by[i] * INF, bk[i] * INF);
    }
    double s1 = 0, s2 = 0, far = 0;
    int wm = 99;
    for (auto &o : orb)
      if (o.w)
        wm = std::min(wm, o.w);
    for (size_t o = 0; o < orb.size(); o++)
      if (orb[o].w) {
        s1 += orb[o].n * A[o];
        s2 += orb[o].n * A[o] * A[o];
        if (orb[o].w > wm)
          far += orb[o].n * A[o];
      }
    printf("FLUX%zu sum %.17e sumsq %.10e min|t| %d far %.17e orbits %zu\n", ty,
           s1 * INF, s2, wm, far * INF, orb.size());
    fflush(stdout);
    fprintf(stderr, "flux %zu %.1fs\n", ty, el());
  }
}
