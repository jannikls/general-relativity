// lattice 2^3: boundary map, orbits of link cycles, column sums  sum_{t}(
// sum_{q:dq=t} prod_v Psi_v^{1/4} )^2
#pragma once
#include "pat.hpp"
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
struct Lat {
  int N;
  int B[24][24];
  int V[8][3];
  int pbase[24][3];
  int vp[8][12]; // vp[v][digit]=plaquette
  std::vector<std::vector<int>> cyc, imb;
  std::vector<int> piv;
  std::vector<std::vector<int>>
      q0; // image basis (rref on links) with preimages
  static int id(int x, int y, int z) {
    return (x & 1) + 2 * (y & 1) + 4 * (z & 1);
  }
  int link(int v, int m) const { return 3 * v + m; }
  int sh(int v, int m) const { return v ^ (1 << m); }
  int pl(int k, int v) const { return 8 * k + v; }
  int inv(int a) const {
    for (int b = 1; b < N; b++)
      if (a * b % N == 1)
        return b;
    return 0;
  }
  Lat(int N_) : N(N_) {
    memset(B, 0, sizeof B);
    int k = 0;
    for (int m = 0; m < 3; m++)
      for (int n = m + 1; n < 3; n++, k++)
        for (int v = 0; v < 8; v++) {
          int p = pl(k, v);
          B[p][link(v, m)] += 1;
          B[p][link(sh(v, m), n)] += 1;
          B[p][link(sh(v, n), m)] -= 1;
          B[p][link(v, n)] -= 1;
          pbase[p][0] = m;
          pbase[p][1] = n;
          pbase[p][2] = v;
          vp[v][4 * k] = p;
          vp[sh(v, m)][4 * k + 1] = p;
          vp[sh(sh(v, m), n)][4 * k + 2] = p;
          vp[sh(v, n)][4 * k + 3] = p;
        }
    // elimination on [B | I]
    std::vector<std::vector<int>> M(24, std::vector<int>(48, 0));
    for (int p = 0; p < 24; p++) {
      for (int l = 0; l < 24; l++)
        M[p][l] = ((B[p][l] % N) + N) % N;
      M[p][24 + p] = 1;
    }
    int r = 0;
    for (int c = 0; c < 24 && r < 24; c++) {
      int p = r;
      while (p < 24 && !M[p][c])
        p++;
      if (p == 24)
        continue;
      std::swap(M[p], M[r]);
      int iv = inv(M[r][c]);
      for (int &x : M[r])
        x = x * iv % N;
      for (int i = 0; i < 24; i++)
        if (i != r && M[i][c]) {
          int f = M[i][c];
          for (int j = 0; j < 48; j++)
            M[i][j] = (M[i][j] + (N - f) * M[r][j]) % N;
        }
      piv.push_back(c);
      r++;
    }
    for (int i = 0; i < r; i++) {
      imb.push_back({M[i].begin(), M[i].begin() + 24});
      q0.push_back({M[i].begin() + 24, M[i].end()});
    }
    for (int i = r; i < 24; i++)
      cyc.push_back({M[i].begin() + 24, M[i].end()});
  }
  void bd(const int *q, int *t) const {
    for (int l = 0; l < 24; l++) {
      int s = 0;
      for (int p = 0; p < 24; p++)
        s += q[p] * B[p][l];
      t[l] = ((s % N) + N) % N;
    }
  }
  // symmetries on links: translation a, signed permutation p,s
  struct Sy {
    int l[24], s[24];
  };
  std::vector<Sy> syms() const {
    std::vector<Sy> R;
    int p[3] = {0, 1, 2};
    do
      for (int s = 0; s < 8; s++)
        for (int a = 0; a < 8; a++) {
          Sy S;
          for (int v = 0; v < 8; v++)
            for (int m = 0; m < 3; m++) {
              int x[3] = {v & 1, v >> 1 & 1, v >> 2 & 1}, y[3];
              for (int i = 0; i < 3; i++)
                y[p[i]] = x[i]; /* reflection x->-x keeps sites mod 2, reverses
                                   the link */
              int w = (y[0] + 2 * y[1] + 4 * y[2]) ^ a;
              int M = p[m];
              if (s >> m & 1) {
                S.l[link(v, m)] = link(sh(w, M), M);
                S.s[link(v, m)] = -1;
              } else {
                S.l[link(v, m)] = link(w, M);
                S.s[link(v, m)] = 1;
              }
            }
          R.push_back(S);
        }
    while (std::next_permutation(p, p + 3));
    return R;
  }
  long tindex(const int *t) const {
    long r = 0;
    for (int i = (int)piv.size() - 1; i >= 0; i--)
      r = r * N + t[piv[i]];
    return r;
  }
};
