// c4 r lr norms rt cand dir qmax : refined vacuum column of the 2^3 slice (4D
// theory) for the link-charge configurations with |t|=4 (and 6 with arg).
// ||P_t M 1||^2 = sum over groups g of ||P_g M 1||^2.  Groups partition the
// representations a with N-ality t:
//   charged links: {all fundamental}; or first link (in order) that is not
//   fundamental;  uncharged links: {all trivial} or first link that is
//   non-trivial (earlier trivial, later free).
// Plaquettes: |q|<=qmax are resolved as in the coarse table with refined
// temporal kinds; |q|>qmax use the coarse table T1.
#include "col.hpp"
#include "vfk3.hpp"
#include <chrono>
int main(int c, char **v) {
  rup_all();
  T_.load(v[1], v[2]);
  T_.loadn(v[3]);
  double rt = atof(v[4]);
  const char *cand = v[5];
  string dir = v[6];
  int qmax = atoi(v[7]);
  int wmax = c > 8 ? atoi(v[8]) : 4;
  int N = T_.N;
  Pat P(N, 3);
  Lat L(N);
  auto t0 = std::chrono::steady_clock::now();
  auto el = [&] {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
        .count();
  };
  int tot = P.pw[12];
  vector<double> T1(tot, -1);
  {
    FILE *f = fopen((dir + "/T1.txt").c_str(), "r");
    double a, b, x;
    while (read_up(f, "%lf %lf %lf", &a, &b, &x) == 3)
      for (size_t s = 0; s < P.sym.size(); s++)
        for (int j = 0; j < 2; j++)
          T1[P.apply((int)a, s, j)] = sqrt(sqrt(x)) * (1 + 1e-14);
    fclose(f);
  }
  // temporal digits: 0 absent(trivial), 1,2 class full, 3 neutral non-trivial,
  // 4 neutral free, 5,6 {3},{3bar}, 7,8 rest of the class
  const int kd[9] = {-2, 1, 2, -1, 0, 4, 5, 6, 7};
  auto cj = [&](int x) {
    if (N == 2)
      return x;
    const int t[9] = {0, 2, 1, 3, 4, 6, 5, 8, 7};
    return t[x];
  };
  int di = L.piv.size(), dc = L.cyc.size();
  long nT = 1, nC = 1;
  for (int i = 0; i < di; i++)
    nT *= N;
  for (int i = 0; i < dc; i++)
    nC *= N;
  struct Q {
    uint8_t q[24];
  };
  vector<Q> cy(nC);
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
    for (int l = 0; l < 24; l++)
      cy[k].q[l] = q[l];
  }
  auto S = L.syms();
  struct O {
    long k;
    int n, w;
  };
  vector<O> orb;
  {
    vector<uint8_t> seen(nT, 0);
    for (long k = 0; k < nT; k++)
      if (!seen[k]) {
        int t[24] = {0};
        long x = k;
        for (int i = 0; i < di; i++) {
          int a = x % N;
          x /= N;
          if (a)
            for (int l = 0; l < 24; l++)
              t[l] = (t[l] + a * L.imb[i][l]) % N;
        }
        int w = 0, n = 0;
        for (int l = 0; l < 24; l++)
          w += t[l] != 0;
        for (auto &s : S)
          for (int j = 0; j < 2; j++) {
            int y[24];
            for (int l = 0; l < 24; l++) {
              int z = t[l];
              if ((s.s[l] < 0) != (j == 1))
                z = (N - z) % N;
              y[s.l[l]] = z;
            }
            long m = L.tindex(y);
            if (!seen[m]) {
              seen[m] = 1;
              n++;
            }
          }
        if (w > 0 && w <= wmax)
          orb.push_back({k, n, w});
      }
  }
  vector<std::array<int, 2>> ed = P.sp;
  for (int i = 0; i < 6; i++)
    ed.push_back({i, 6});
  struct G {
    int o;
    int s[24];
  };
  vector<G> gr;
  for (size_t o = 0; o < orb.size(); o++) {
    int t[24] = {0};
    long x = orb[o].k;
    for (int i = 0; i < di; i++) {
      int a = x % N;
      x /= N;
      if (a)
        for (int l = 0; l < 24; l++)
          t[l] = (t[l] + a * L.imb[i][l]) % N;
    }
    vector<int> ch, ne;
    for (int l = 0; l < 24; l++)
      (t[l] ? ch : ne).push_back(l);
    for (int a = -1; a < (int)ch.size(); a++)
      for (int b = -1; b < (int)ne.size(); b++) {
        G g;
        g.o = o;
        for (int i = 0; i < (int)ch.size(); i++) {
          int l = ch[i], k = t[l];
          g.s[l] = a < 0 || i < a ? 4 + k : i == a ? 6 + k : k;
        }
        for (int i = 0; i < (int)ne.size(); i++)
          g.s[ne[i]] = b < 0 || i < b ? 0 : i == b ? 3 : 4;
        if (a >= 0 && b >= 0)
          continue;
        if (a >= 0)
          for (int l : ne)
            g.s[l] = 4;
        gr.push_back(g);
      }
  } // groups: (all fund, all trivial), (all fund, first neutral b), (first
    // non-fund a, neutral free)
  std::unordered_map<uint64_t, int> id;
  vector<uint64_t> kl;
  std::unordered_map<uint64_t, int> raw;
  auto canon = [&](const int *p) {
    uint64_t b = ~0ull;
    for (size_t g = 0; g < P.sym.size(); g++)
      for (int j = 0; j < 2; j++) {
        int r[18];
        for (int e = 0; e < 12; e++) {
          int x = p[e];
          int s = P.sym[g][e][1] * (j ? -1 : 1);
          r[P.sym[g][e][0]] = x == 0 || x >= 3 ? x : s > 0 ? x : N - x;
        }
        for (int i = 0; i < 6; i++)
          r[12 + P.node[g][i]] = j ? cj(p[12 + i]) : p[12 + i];
        uint64_t k = 0;
        for (int i = 0; i < 12; i++)
          k = k * 5 + r[i];
        for (int i = 12; i < 18; i++)
          k = k * 9 + r[i];
        b = min(b, k);
      }
    return b;
  };
  auto enc = [&](const int *q, const int *s, int w, int *p) {
    for (int i = 0; i < 12; i++)
      p[i] = q[L.vp[w][i]];
    for (int m = 0; m < 3; m++) {
      p[12 + 2 * m] = s[L.link(w, m)];
      p[12 + 2 * m + 1] = cj(s[L.link(L.sh(w, m), m)]);
    }
    uint64_t r = 0;
    for (int i = 0; i < 12; i++)
      r = r * 5 + p[i];
    for (int i = 12; i < 18; i++)
      r = r * 9 + p[i];
    return r;
  };
  vector<std::array<int, 24>> q0(orb.size());
  for (size_t o = 0; o < orb.size(); o++) {
    for (int l = 0; l < 24; l++)
      q0[o][l] = 0;
    long x = orb[o].k;
    for (int i = 0; i < di; i++) {
      int a = x % N;
      x /= N;
      if (a)
        for (int l = 0; l < 24; l++)
          q0[o][l] = (q0[o][l] + a * L.q0[i][l]) % N;
    }
  }
  struct Tm {
    int g;
    int id[8];
  };
  struct Rs {
    int g;
    int q[24];
    vector<int> tab[8];
  };
  vector<Rs> rs;
  vector<Tm> tm;
  vector<double> far(orb.size(), 0);
  vector<double> amp(gr.size(), 0), pla(orb.size(), 0);
  vector<char> inpl;
  for (size_t o = 0; o < orb.size(); o++) {
    for (long k = 0; k < nC; k++) {
      int q[24], n = 0;
      for (int l = 0; l < 24; l++) {
        q[l] = (q0[o][l] + cy[k].q[l]) % N;
        n += q[l] != 0;
      }
      if (n > qmax) {
        double a = 1;
        for (int w = 0; w < 8; w++) {
          int cd = 0;
          for (int i = 0; i < 12; i++)
            cd += q[L.vp[w][i]] * P.pw[i];
          a *= T1[cd];
        }
        far[o] += a;
      } else
        for (size_t g = 0; g < gr.size(); g++)
          if (gr[g].o == (int)o) {
            if (n == 1 && orb[o].n == 24 * (N - 1)) {
              Rs z;
              z.g = g;
              for (int l = 0; l < 24; l++)
                z.q[l] = q[l];
              for (int w = 0; w < 8; w++) {
                z.tab[w].assign(4096, -1);
                for (int m = 0; m < 4096; m++) {
                  int p[18];
                  enc(q, gr[g].s, w, p);
                  bool ok = true;
                  for (int i = 0; i < 12; i++) {
                    if (p[i]) {
                      if (m >> i & 1)
                        ok = false;
                    } else
                      p[i] = m >> i & 1 ? 4 : 3;
                  }
                  if (!ok)
                    continue;
                  uint64_t cc = canon(p);
                  auto jt = id.find(cc);
                  int x;
                  if (jt == id.end()) {
                    x = kl.size();
                    id[cc] = x;
                    kl.push_back(cc);
                  } else
                    x = jt->second;
                  z.tab[w][m] = x;
                }
              }
              rs.push_back(z);
              continue;
            }
            Tm z;
            z.g = g;
            int p[18];
            for (int w = 0; w < 8; w++) {
              uint64_t r = enc(q, gr[g].s, w, p);
              auto it = raw.find(r);
              if (it == raw.end()) {
                uint64_t cc = canon(p);
                auto jt = id.find(cc);
                int x;
                if (jt == id.end()) {
                  x = kl.size();
                  id[cc] = x;
                  kl.push_back(cc);
                } else
                  x = jt->second;
                raw[r] = x;
                z.id[w] = x;
              } else
                z.id[w] = it->second;
            }
            tm.push_back(z);
            bool pp = false;
            if (orb[o].n == 24 * (N - 1) && (g == 0 || gr[g - 1].o != (int)o))
              for (int k = 0; k < 3 && !pp; k++)
                for (int h = 0; h < 2 && !pp; h++) { // plane k at height h
                  static const int nor[3] = {2, 1, 0};
                  bool in = true;
                  int cnt = 0;
                  for (int l = 0; l < 24; l++)
                    if (q[l]) {
                      int kk = l / 8, v = l % 8;
                      if (kk != k || (v >> nor[k] & 1) != h)
                        in = false;
                      cnt++;
                    }
                  if (in && cnt > 0) {
                    pp = true;
                  }
                }
            inpl.push_back(pp);
          }
    }
  }
  fprintf(stderr, "orbits %zu groups %zu terms %zu patterns %zu  %.1fs\n",
          orb.size(), gr.size(), tm.size(), kl.size(), el());
  vector<double> val(kl.size());
  for (size_t i = 0; i < kl.size(); i++) {
    vector<int> k(18);
    uint64_t x = kl[i];
    for (int j = 17; j >= 12; j--) {
      k[j] = kd[x % 9];
      x /= 9;
    }
    for (int j = 11; j >= 0; j--) {
      {
        int y = x % 5;
        k[j] = y == 3 ? -2 : y == 4 ? -1 : y;
      }
      x /= 5;
    }
    Eng e;
    for (int j = 0; cand[j]; j++)
      e.cand[4 + j] = cand[j] == 'x' ? 99 : cand[j] - '0';
    val[i] = sqrt(sqrt(e.psi(7, ed, k, rt))) * (1 + 1e-14);
  }
  {
    size_t ii = 0;
    for (auto &z : tm) {
      double a = 1;
      for (int w = 0; w < 8; w++)
        a *= val[z.id[w]];
      if (inpl[ii++])
        pla[gr[z.g].o] += a;
      else
        amp[z.g] += a;
    }
  }
  for (auto &z : rs) {
    vector<double> F[8];
    for (int w = 0; w < 8; w++) {
      F[w].assign(4096, 0);
      for (int m = 0; m < 4096; m++)
        if (z.tab[w][m] >= 0)
          F[w][m] = val[z.tab[w][m]];
    }
    int pc = 0;
    for (int l = 0; l < 24; l++)
      if (z.q[l])
        pc = l;
    double a = 0, a0 = 1;
    for (int w = 0; w < 8; w++)
      a0 *= F[w][0];
    for (int D = 1; D < (1 << 24); D++) {
      if (D >> pc & 1)
        continue;
      double x = 1;
      for (int w = 0; w < 8 && x > 0; w++) {
        int m = 0;
        for (int i = 0; i < 12; i++)
          m |= (D >> L.vp[w][i] & 1) << i;
        x *= F[w][m];
      }
      a += x;
    }
    if (z.g == 0 || gr[z.g - 1].o != gr[z.g].o)
      printf("resolved main term %.10e dressed %.3e\n", a0, a);
    amp[z.g] += a * (1 + 4e-9);
    if (z.g == 0 || gr[z.g - 1].o != gr[z.g].o)
      pla[gr[z.g].o] += a0;
    else
      amp[z.g] += a0;
  }
  double V = 0;
  for (size_t o = 0; o < orb.size(); o++) {
    double s = 0, s0 = -1;
    for (size_t g = 0; g < gr.size(); g++)
      if (gr[g].o == (int)o) {
        double a = amp[g] * (1 + 1e-12);
        if (s0 < 0)
          s0 = a;
        else
          s += a * a;
      }
    double r = sqrt(s + (s0 + pla[o]) * (s0 + pla[o])) + far[o] * (1 + 1e-12);
    r = r * r * (1 + 1e-13);
    printf("C4 %ld %d %d %.17e main_nonplanar %.17e planar %.17e groups2 %.17e "
           "far %.17e\n",
           orb[o].k, orb[o].n, orb[o].w, r, s0, pla[o], s, far[o]);
    V += orb[o].n * r;
  }
  printf("V4 %.17e   %.1fs\n", V * (1 + 1e-13), el());
}
