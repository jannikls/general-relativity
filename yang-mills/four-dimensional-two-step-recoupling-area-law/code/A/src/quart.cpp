// Adapted from vertex construction engine/sums.cpp. Use the full spatial twist Fourier transform.
#include "col.hpp"
#include "base.hpp"
#include <atomic>
#include <cmath>
#include <thread>
#include <cassert>
int main(int argc,char **v) {
 Precision bits(stoi(v[1])); int workers=stoi(v[2]); int N=3;
 string file=string(v[3])+"-T2.txt";
  Pat P(N, 3);
  int tot = P.pw[12], T6 = P.pw[6];
  Lat L(N);
  int di = L.piv.size(), dc = L.cyc.size();
  assert(di==14 && dc==10);
  long nT=P.pw[12]*9,nC=P.pw[10];
  int H=T6;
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
  ifstream f(file); int x0,y0,lines=0;string value;
  while(f>>x0>>y0>>value){
    ++lines;
    auto b=hi(root(R(value)*R("1.0000000000001"),4));
    double z=arf_get_d(arb_midref(b.v),ARF_RND_CEIL);
    assert(z>1e-16 && z<2);
    for(size_t s=0;s<P.sym.size();s++)for(int j=0;j<2;j++)for(int h=0;h<2;h++){
      int i=qix[P.apply(x0,s,j)];assert(i>=0);
      auto &d=T2.at(i*T6+tap(y0,s,j^h));
      if(d<0||d>z)d=z;
    }
  }
  assert(lines==3432);
  vector<int> idh(nC);
  for(int k=0;k<nC;k++)idh[k]=cw[3*k]+3*cw[3*k+1]+9*cw[3*k+2];
  for(int x:cix)assert(x>=0);
  cout<<"precision "<<precision<<" beta "<<v[3]<<" rows "<<lines<<" workers "<<workers<<endl;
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
    atomic<int> work{0};
    // Group convolution for the exact fourth moment majorant.
    int plus[27][27]={};
    for(int i=0;i<27;i++)for(int j=0;j<27;j++)
      for(int w:{1,3,9})plus[i][j]+=w*((i/w+j/w)%3);
    struct Costs{double full=0,rms=0,quart=0,plain=0;};
    vector<Costs> res(orb.size());
    auto worker=[&]{
      while(true){
        int o=work.fetch_add(1);if(o>=int(orb.size()))break;
        if(orb[o].w<=array{4,2,4,0}[ty]) continue;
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
      double a[27]={};
      for(int k=0;k<nC;k++){
       auto *x=&cix[8*k];
       a[idh[k]]+=R[0][x[0]]*R[1][x[1]]*R[2][x[2]]*R[3][x[3]]*R[4][x[4]]*R[5][x[5]]*R[6][x[6]]*R[7][x[7]];
      }
      double d=0,e=0; for(double y:a){d+=y;e+=y*y;}
      double r=1;for(int j=0;j<8;j++)r*=R[j][0];
      // Rescale by a power of two. Lift tiny components to avoid
      // any underflow in the convolution and its squared norm.
      int exp;std::frexp(d,&exp);
      double z[27],u[27]={},h=0;
      for(int j=0;j<27;j++)z[j]=std::max(1e-50,std::ldexp(a[j],-exp));
      for(int i=0;i<27;i++)for(int j=0;j<27;j++)u[plus[i][j]]+=z[i]*z[j];
      for(double f:u)h+=f*f;
      res[o]={d,std::sqrt(e),std::ldexp(std::sqrt(std::sqrt(h)),exp),r};
     }
    };
    vector<thread> team;
    for(int j=0;j<workers;j++)team.emplace_back(worker);
    for(auto &t:team)t.join();
    for(int j=1;j<=24;j++){
      double a=0,b=0,c=0,d=0;
      for(size_t o=0;o<orb.size();o++)if(orb[o].w==j){
       int n=orb[o].n;
       a+=n*res[o].full;b+=n*res[o].rms;c+=n*res[o].quart;d+=n*res[o].plain;
      }
      auto up=[](double x){return long(ceil(1.00000001e14*x));};
      if(a)cout<<"F "<<ty<<" "<<j<<" "<<up(a)<<" "<<up(b)<<" "<<up(c)<<" "<<up(d)<<endl;
    }
  }
}
