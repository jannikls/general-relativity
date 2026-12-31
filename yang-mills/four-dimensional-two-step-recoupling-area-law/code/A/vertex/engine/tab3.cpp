// tab R L kind rtol out [part nparts] : rigorous vertex tables.  kind 1:
// K_{1,2,2,2} (vacuum column), code = 12 spatial digits. kind 0: octahedron
// only (a=0), divergence-free codes.  kind 2: K_{2,2,2,2} diagonal blocks, code
// = spatial digits (divergence-free) + 4096.. temporal digits t (up = t, down =
// -t)
#include "pat.hpp"
#include "vfk3.hpp"
#include <chrono>
static vector<std::array<int, 2>> vg(int D, int up) {
  vector<std::array<int, 2>> ed;
  Pat P(2, D);
  ed = P.sp;
  for (int s = 0; s < up; s++)
    for (int i = 0; i < 2 * D; i++)
      ed.push_back({i, 2 * D + s});
  return ed;
}
int main(int c, char **v) {
  rup_all();
  T_.load(v[1], v[2]);
  T_.loadn(c > 8 ? v[8] : "norms.txt");
  if (const char *z = getenv("S6"))
    S6_.load(z, v[1]);
  int kind = atoi(v[3]);
  double rt = atof(v[4]);
  int part = c > 6 ? atoi(v[6]) : 0, np = c > 7 ? atoi(v[7]) : 1;
  int N = T_.N;
  Pat P(N, 3);
  auto ed = vg(3, kind);
  int tot = P.pw[12], T6 = P.pw[6];
  auto t0 = std::chrono::steady_clock::now();
  auto el = [&] {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
        .count();
  };
  struct J {
    int a, b;
  };
  vector<J> job;
  if (kind == 2) { // orbits of (q,t) under octahedral group, charge
                   // conjugation, up<->down (= t -> -t with q fixed)
    vector<int> tr;
    auto tapply = [&](int t, int g, int cj) {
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
    vector<char> cons(T6);
    for (int t = 0; t < T6; t++) {
      int s = 0, x = t;
      for (int i = 0; i < 6; i++) {
        s += x % N;
        x /= N;
      }
      cons[t] = s % N == 0;
    }
    for (int k = 0; k < tot; k++) {
      int q[12], t[6];
      P.digits(k, q);
      P.need(q, t);
      bool z = true;
      for (int i = 0; i < 6; i++)
        z &= t[i] == 0;
      if (!z)
        continue;
      bool mn = true;
      vector<std::array<int, 2>> st;
      for (size_t s = 0; s < P.sym.size() && mn; s++)
        for (int j = 0; j < 2; j++) {
          int m = P.apply(k, s, j);
          if (m < k) {
            mn = false;
            break;
          }
          if (m == k)
            st.push_back({(int)s, j});
        }
      if (!mn)
        continue;
      for (int t2 = 0; t2 < T6; t2++)
        if (cons[t2]) {
          bool ok = true;
          for (auto &s : st)
            for (int f = 0; f < 2; f++)
              if (tapply(t2, s[0], s[1] ^ f) < t2) {
                ok = false;
                break;
              }
          if (ok)
            job.push_back({k, t2});
        }
    }
  } else
    for (int k = 0; k < tot; k++) {
      int q[12], t[6];
      P.digits(k, q);
      P.need(q, t);
      bool z = true;
      for (int i = 0; i < 6; i++)
        z &= t[i] == 0;
      if (kind == 0 && !z)
        continue;
      bool mn = true;
      for (size_t s = 0; s < P.sym.size() && mn; s++)
        for (int j = 0; j < 2; j++)
          if (P.apply(k, s, j) < k) {
            mn = false;
            break;
          }
      if (mn)
        job.push_back({k, 0});
    }
  vector<double> val(job.size(), 0), tm(job.size(), 0), mainv(job.size(), 0);
  for (size_t r = 0; r < job.size(); r++) {
    if ((int)(r % np) != part)
      continue;
    int q[12], t[6];
    P.digits(job[r].a, q);
    P.need(q, t);
    vector<int> k(q, q + 12);
    if (kind == 1)
      k.insert(k.end(), t, t + 6);
    if (kind == 2) {
      int x = job[r].b, y[6];
      for (int i = 0; i < 6; i++) {
        y[i] = x % N;
        x /= N;
      }
      k.insert(k.end(), y, y + 6);
      for (int i = 0; i < 6; i++)
        k.push_back((N - y[i]) % N);
    }
    auto t1 = std::chrono::steady_clock::now();
    Eng st;
    if (c > 9)
      for (int i = 0; v[9][i]; i++)
        st.cand[4 + i] = v[9][i] == 'x' ? 99 : v[9][i] - '0';
    val[r] = st.psi(6 + kind, ed, k, rt, nullptr, &mainv[r]);
    tm[r] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1)
                .count();
  }
  FILE *f = fopen(v[5], "w");
  double tt = 0, tx = 0, rx = 0;
  int n = 0;
  for (size_t r = 0; r < job.size(); r++)
    if ((int)(r % np) == part) {
      fprintf(f, "%d %d %.17e\n", job[r].a, job[r].b, val[r]);
      tt += tm[r];
      tx = max(tx, tm[r]);
      rx = max(rx, val[r] / mainv[r]);
      n++;
    }
  fclose(f);
  printf("kind %d jobs %zu done %d cpu %.1f max %.2f  wall %.1f  max ratio to "
         "main %.4f  Psi(0)=%.8f\n",
         kind, job.size(), n, tt, tx, el(), rx, val[0]);
}
