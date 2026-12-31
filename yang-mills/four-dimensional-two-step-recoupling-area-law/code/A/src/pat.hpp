// charge patterns on the vertex graph and their symmetry orbits
#pragma once
#include <algorithm>
#include <array>
#include <cstring>
#include <vector>
struct Pat {
  int N, D, ns;
  std::vector<std::array<int, 2>> sp;
  std::vector<std::vector<std::array<int, 2>>> sym;
  int pw[13]; // sym[g][e]={image edge,sign}
  int eidx[8][8], esg[8][8];
  Pat(int N_, int D_) : N(N_), D(D_) {
    for (int m = 0; m < D; m++)
      for (int n = m + 1; n < D; n++) {
        int mp = 2 * m, mm = 2 * m + 1, np = 2 * n, nm = 2 * n + 1;
        sp.push_back({np, mp});
        sp.push_back({mm, np});
        sp.push_back({nm, mm});
        sp.push_back({mp, nm});
      }
    ns = sp.size();
    for (auto &r : eidx)
      for (int &x : r)
        x = -1;
    for (int e = 0; e < ns; e++) {
      eidx[sp[e][0]][sp[e][1]] = e;
      esg[sp[e][0]][sp[e][1]] = 1;
      eidx[sp[e][1]][sp[e][0]] = e;
      esg[sp[e][1]][sp[e][0]] = -1;
    }
    pw[0] = 1;
    for (int i = 1; i < 13; i++)
      pw[i] = pw[i - 1] * N;
    std::vector<int> p(D);
    for (int i = 0; i < D; i++)
      p[i] = i;
    do
      for (int s = 0; s < (1 << D); s++) {
        node.push_back({});
        auto &g = node.back();
        for (int m = 0; m < D; m++)
          for (int a = 0; a < 2; a++)
            g.push_back(2 * p[m] + (a ^ (s >> m & 1)));
        std::vector<std::array<int, 2>> im;
        for (int e = 0; e < ns; e++) {
          int a = g[sp[e][0]], b = g[sp[e][1]];
          im.push_back({eidx[a][b], esg[a][b]});
        }
        sym.push_back(im);
      }
    while (std::next_permutation(p.begin(), p.end()));
  }
  std::vector<std::vector<int>> node;
  int apply(int code, int g, int cj) const {
    int r = 0;
    for (int e = 0; e < ns; e++) {
      int c = code % N;
      code /= N;
      if (c) {
        int s = sym[g][e][1] * (cj ? -1 : 1);
        int d = s > 0 ? c : N - c;
        r += d * pw[sym[g][e][0]];
      }
    }
    return r;
  }
  void digits(int code, int *q) const {
    for (int e = 0; e < ns; e++) {
      q[e] = code % N;
      code /= N;
    }
  }
  // total charge that must flow OUT of node i through the temporal edges =
  // -(outflow through spatial edges)
  void need(const int *q, int *t) const {
    for (int i = 0; i < 2 * D; i++)
      t[i] = 0;
    for (int e = 0; e < ns; e++) {
      t[sp[e][0]] -= q[e];
      t[sp[e][1]] += q[e];
    }
    for (int i = 0; i < 2 * D; i++)
      t[i] = ((t[i] % N) + N) % N;
  }
};
