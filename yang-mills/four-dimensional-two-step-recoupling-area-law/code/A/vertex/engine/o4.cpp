// o4 r lr norms rt cand rtfar candfar qmax out type wmax : matrix m(t,t') >=
// ||P_t M P_t'||_HS for the link-charge configurations with |t|<=wmax in one
// flux class (2^3 slice) |q|<=qmax: fine engine setting; larger |q|: coarse
// setting. All sums over plaquette charges are complete.
#include "col.hpp"
#include "vfk3.hpp"
#include <chrono>
int main(int c, char **v) {
  rup_all();
  T_.load(v[1], v[2]);
  T_.loadn(v[3]);
  double rt = atof(v[4]), rf = atof(v[6]);
  const char *cd = v[5], *cf = v[7];
  int qmax = atoi(v[8]);
  int ty = atoi(v[10]), wmax = atoi(v[11]);
  int N = T_.N;
  Pat P(N, 3);
  Lat L(N);
  auto t0 = std::chrono::steady_clock::now();
  auto el = [&] {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
        .count();
  };
  int di = L.piv.size(), dc = L.cyc.size();
  long nT = 1, nC = 1;
  for (int i = 0; i < di; i++)
    nT *= N;
  for (int i = 0; i < dc; i++)
    nC *= N;
  vector<std::array<uint8_t, 24>> cy(nC);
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
      cy[k][l] = q[l];
  }
  int e3[4][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {1, 1, 1}};
  int wv[24] = {0};
  for (int m = 0; m < 3; m++) {
    wv[L.link(0, m)] += e3[ty][m];
    wv[L.link(L.sh(0, m), m)] += e3[ty][m];
  }
  vector<std::array<int, 24>> A, Q0;
  for (long k = 0; k < nT; k++) {
    std::array<int, 24> t, q;
    for (int l = 0; l < 24; l++) {
      t[l] = wv[l];
      q[l] = 0;
    }
    long x = k;
    for (int i = 0; i < di; i++) {
      int a = x % N;
      x /= N;
      if (a)
        for (int l = 0; l < 24; l++) {
          t[l] = (t[l] + a * L.imb[i][l]) % N;
          q[l] = (q[l] + a * L.q0[i][l]) % N;
        }
    }
    int w = 0;
    for (int l = 0; l < 24; l++)
      w += t[l] != 0;
    if (w > 0 && w <= wmax) {
      A.push_back(t);
      Q0.push_back(q);
    }
  }
  int n = A.size();
  auto S = L.syms();
  std::map<std::array<int, 24>, int> ix;
  for (int i = 0; i < n; i++)
    ix[A[i]] = i; // orbits of pairs under the symmetries that preserve the set
  vector<vector<int>> perm;
  for (auto &s : S)
    for (int j = 0; j < 2; j++) {
      vector<int> p(n);
      bool ok = true;
      for (int i = 0; i < n && ok; i++) {
        std::array<int, 24> y;
        for (int l = 0; l < 24; l++) {
          int x = A[i][l];
          if ((s.s[l] < 0) != (j == 1))
            x = (N - x) % N;
          y[s.l[l]] = x;
        }
        auto it = ix.find(y);
        if (it == ix.end())
          ok = false;
        else
          p[i] = it->second;
      }
      if (ok)
        perm.push_back(p);
    }
  vector<int> rep(n * n, -1);
  vector<std::array<int, 2>> pr;
  for (int a = 0; a < n; a++)
    for (int b = 0; b < n; b++)
      if (rep[a * n + b] < 0) {
        for (auto &p : perm)
          rep[p[a] * n + p[b]] = rep[p[b] * n + p[a]] = pr.size();
        pr.push_back({a, b});
      }
  auto canon = [&](const int *p) {
    uint64_t b = ~0ull;
    for (size_t g = 0; g < P.sym.size(); g++)
      for (int j = 0; j < 2; j++) {
        int r[24];
        for (int e = 0; e < 12; e++) {
          int x = p[e];
          int s = P.sym[g][e][1] * (j ? -1 : 1);
          r[P.sym[g][e][0]] = s > 0 ? x : (N - x) % N;
        }
        for (int f = 0; f < 2; f++) {
          for (int i = 0; i < 12; i++) {
            int x = p[12 + i];
            if (j)
              x = (N - x) % N;
            r[12 + 6 * ((i / 6) ^ f) + P.node[g][i % 6]] = x;
          }
          uint64_t k = 0;
          for (int i = 0; i < 24; i++)
            k = k * 3 + r[i];
          b = min(b, k);
        }
      }
    return b;
  };
  std::unordered_map<uint64_t, int> id, raw;
  vector<uint64_t> kl;
  vector<char> fine;
  auto key = [&](const int *q, const int *t, const int *t1, int w) {
    int p[24];
    for (int i = 0; i < 12; i++)
      p[i] = q[L.vp[w][i]];
    for (int m = 0; m < 3; m++) {
      int a = L.link(w, m), b = L.link(L.sh(w, m), m);
      p[12 + 2 * m] = t[a];
      p[13 + 2 * m] = (N - t[b]) % N;
      p[18 + 2 * m] = (N - t1[a]) % N;
      p[19 + 2 * m] = t1[b];
    }
    uint64_t r = 0;
    for (int i = 0; i < 24; i++)
      r = r * 3 + p[i];
    auto it = raw.find(r);
    if (it != raw.end())
      return it->second;
    uint64_t cc = canon(p);
    auto jt = id.find(cc);
    int x;
    if (jt == id.end()) {
      x = kl.size();
      id[cc] = x;
      kl.push_back(cc);
      fine.push_back(0);
    } else
      x = jt->second;
    raw[r] = x;
    return x;
  };
  vector<vector<std::array<int, 8>>> T(pr.size());
  for (size_t r = 0; r < pr.size(); r++) {
    int a = pr[r][0], b = pr[r][1];
    for (long k = 0; k < nC; k++) {
      int q[24], m = 0;
      for (int l = 0; l < 24; l++) {
        q[l] = (Q0[a][l] + N - Q0[b][l] + cy[k][l]) % N;
        m += q[l] != 0;
      }
      std::array<int, 8> z;
      for (int w = 0; w < 8; w++) {
        z[w] = key(q, A[a].data(), A[b].data(), w);
        if (m <= qmax)
          fine[z[w]] = 1;
      }
      T[r].push_back(z);
    }
  }
  fprintf(
      stderr,
      "states %d symmetries %zu pair orbits %zu patterns %zu fine %d %.1fs\n",
      n, perm.size(), pr.size(), kl.size(),
      (int)std::count(fine.begin(), fine.end(), 1), el());
  if (rt <= 0)
    return 0;
  vector<std::array<int, 2>> ed = P.sp;
  for (int u = 0; u < 2; u++)
    for (int i = 0; i < 6; i++)
      ed.push_back({i, 6 + u});
  vector<double> val(kl.size());
  for (size_t i = 0; i < kl.size(); i++) {
    vector<int> k(24);
    uint64_t x = kl[i];
    for (int j = 23; j >= 0; j--) {
      k[j] = x % 3;
      x /= 3;
    }
    Eng e;
    const char *cand = fine[i] ? cd : cf;
    for (int j = 0; cand[j]; j++)
      e.cand[4 + j] = cand[j] == 'x' ? 99 : cand[j] - '0';
    val[i] = sqrt(sqrt(e.psi(8, ed, k, fine[i] ? rt : rf))) * (1 + 1e-14);
  }
  vector<double> m(pr.size());
  for (size_t r = 0; r < pr.size(); r++) {
    double s = 0;
    for (auto &z : T[r]) {
      double a = 1;
      for (int w = 0; w < 8; w++)
        a *= val[z[w]];
      s += a;
    }
    m[r] = s * (1 + 1e-10);
  }
  FILE *f = fopen(v[9], "w");
  fprintf(f, "%d\n", n);
  double h = 0;
  for (int a = 0; a < n; a++) {
    int w = 0;
    for (int l = 0; l < 24; l++)
      w += A[a][l] != 0;
    fprintf(f, "%d", w);
    for (int b = 0; b < n; b++) {
      fprintf(f, " %.17e", m[rep[a * n + b]]);
      h += m[rep[a * n + b]] * m[rep[a * n + b]];
    }
    fputs("\n", f);
  }
  fclose(f);
  printf("type %d n %d HS %.5f diag %.5e  %.1fs\n", ty, n, sqrt(h), m[rep[0]],
         el());
}
