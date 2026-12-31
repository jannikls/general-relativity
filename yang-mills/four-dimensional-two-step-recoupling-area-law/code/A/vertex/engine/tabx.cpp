// tabx : auxiliary tables. engine chosen at compile time (-DHGRP : finite-group
// engine for SU(2); default: list engine for SU(3))
//  mode N : Phi(0,support) for the 2^12 supports of neutral non-trivial spatial
//  corners (octahedron, a=0) mode L lam : Psi^lam(q; up edges neutral with
//  non-trivial part scaled by lam), divergence-free q (octahedron + up) mode B
//  lam : same with up and down mode M1 / M2 : up-edges (and, with the same set,
//  down-edges) carry non-trivial neutral reps exactly on a mask of the 6
//  half-links ; q divergence-free ; jobs (q,mask) up to symmetry mode P : Phi
//  of the L2 bound, octahedron, corners in the support carry |b_1|^2/n_1^2, the
//  others |b_0|^2/n_0^2 (extra argument: file of the first function) mode W :
//  winding pair: up-edges (mu+),(mu-) for mu=x carry non-trivial neutral reps,
//  other up edges absent ; q divergence-free, ALL q (no symmetry reduction
//  beyond conj)
#ifdef HGRP
#include "vfh.hpp"
static double PSI(int n, const vector<std::array<int, 2>> &ed,
                  const vector<int> &k, const double *lam) {
  return psi(n, ed, k.data(), lam);
}
#else
#include "vfk3.hpp"
static double PSI(int n, const vector<std::array<int, 2>> &ed,
                  const vector<int> &k, const double *lam) {
  Eng e;
  if (getenv("EXH"))
    e.cand[4] = e.cand[5] = 99;
  return e.psi(n, ed, k, 1e-10, lam);
}
#endif
#include "pat.hpp"
#include <string>
int main(int c, char **v) {
  rup_all();
  int a = 1;
#ifdef HGRP
  T_.load(v[a++]);
#else
  T_.load(v[a], v[a + 1]);
  T_.loadn(v[a + 2]);
  a += 3;
#endif
  std::string mode = v[a++];
  double lam = c > a + 1 ? atof(v[a++]) : 1;
  FILE *f = fopen(v[a++], "w");
#ifndef HGRP
  if (mode == "P")
    T_.loadalt(v[a]);
#endif
  int N = T_.N;
  Pat P(N, 3);
  int up = (mode == "N" || mode == "P")    ? 0
           : (mode == "B" || mode == "M2") ? 2
                                           : 1;
  bool M = mode[0] == 'M';
  auto ed = P.sp;
  for (int s = 0; s < up; s++)
    for (int i = 0; i < 6; i++)
      ed.push_back({i, 6 + s});
  vector<int> job, jm;
  if (mode == "N" || mode == "P") {
    for (int k = 0; k < 4096; k++) {
      bool mn = true;
      for (auto &g : P.sym) {
        int r = 0;
        for (int e = 0; e < 12; e++)
          if (k >> e & 1)
            r |= 1 << g[e][0];
        if (r < k) {
          mn = false;
          break;
        }
      }
      if (mn)
        job.push_back(k);
    }
  } else
    for (int k = 0; k < P.pw[12]; k++) {
      int q[12], t[6];
      P.digits(k, q);
      P.need(q, t);
      bool z = true;
      for (int i = 0; i < 6; i++)
        z &= t[i] == 0;
      if (!z)
        continue;
      bool mn = true;
      if (mode != "W")
        for (size_t s = 0; s < P.sym.size() && mn; s++)
          for (int j = 0; j < 2; j++)
            if (P.apply(k, s, j) < k) {
              mn = false;
              break;
            }
      if (mn)
        job.push_back(k);
    }
  if (M) {
    vector<int> j0;
    j0.swap(job);
    for (int k : j0) {
      vector<int> st;
      for (size_t s = 0; s < P.sym.size(); s++)
        for (int j = 0; j < 2; j++)
          if (P.apply(k, s, j) == k) {
            st.push_back(s);
          }
      for (int m = 1; m < 64; m++) {
        if (__builtin_popcount(m) < 2)
          continue;
        bool ok = true;
        for (int s : st) {
          int r = 0;
          for (int i = 0; i < 6; i++)
            if (m >> i & 1)
              r |= 1 << P.node[s][i];
          if (r < m) {
            ok = false;
            break;
          }
        }
        if (ok) {
          job.push_back(k);
          jm.push_back(m);
        }
      }
    }
  }
  vector<double> val(job.size());
  for (size_t r = 0; r < job.size(); r++) {
    vector<int> k(ed.size(), -2);
    vector<double> L(ed.size(), 1.);
    if (mode == "N") {
      for (int e = 0; e < 12; e++)
        if (job[r] >> e & 1)
          k[e] = -1;
    } else if (mode == "P") {
      for (int e = 0; e < 12; e++)
        k[e] = job[r] >> e & 1 ? 3 : 0;
    } else {
      int q[12];
      P.digits(job[r], q);
      for (int e = 0; e < 12; e++)
        k[e] = q[e];
      if (M) {
        for (int s = 0; s < up; s++)
          for (int i = 0; i < 6; i++)
            if (jm[r] >> i & 1)
              k[12 + 6 * s + i] = -1;
      } else if (mode == "W")
        k[12] = k[13] = -1;
      else
        for (size_t e = 12; e < ed.size(); e++) {
          k[e] = 0;
          L[e] = lam;
        }
    }
    val[r] = job[r] == 0 && mode == "N" ? 1. : PSI(6 + up, ed, k, L.data());
  }
  for (size_t r = 0; r < job.size(); r++)
    fprintf(f, "%d %d %.17e\n", job[r], M ? jm[r] : 0, val[r]);
  fclose(f);
  fprintf(stderr, "mode %s jobs %zu val0 %.8f\n", mode.c_str(), job.size(),
          val[0]);
}
