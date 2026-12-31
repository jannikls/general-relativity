// Adapted from vertex construction. Uses a directional derivative and 1 x 2 trials.
#include "weights.hpp"
map<int, Table> A, B;
map<int, R> chords;
bool verbose = false;
R four(const W &x, const W &y, Table &t) {
  R P = x.u;
  R low = 4 * x.through(y) + 4 * ln(1 + 384 * p4(x.u) * sq(3 * P) + 768 * power(x.u,6) * sq(3*sq(P)));
  R c = power(y.c, 24) * (1 + t.at("ZZn") + t.at("ZTCL"));
  R g[4];
  for (int f = 0; f < 4; f++) {
    string a = to_string(f);
    int cut = array{4, 2, 4, 0}[f];
    R near = f < 3 ? t.at("N" + a) : R(0), best = 1000000000;
    for (int w = cut; w <= 24; w++) {
      R d, k;
      for (int j = cut + 1; j <= 24; j++) {
        string z = a + "_" + to_string(j);
        if (t.count("D" + z)) {
          if (j <= w)
            inc(d, t.at("D" + z));
          else
            inc(k, t.at("K" + z));
        }
      }
      best = small(best, d + sqrt(c * k));
    }
    g[f] = near + best;
  }
  inc(g[0], t.at("G0"));
  R v[2];
  for (int j = 0; j < 2; j++) {
    R rem = pos(t.at("np") + t.at("pl") - x.exact[0]);
    R a = small(y.amp(x, 0, j) + rem, t.at("np") + t.at("pl"));
    v[j] = sq(sqrt(sq(a) + t.at("gg")) + t.at("fa"));
  }
  R far = t.at("V6") + t.at("V0"), S[4];
  for (int k = 0; k < 4; k++) {
    R T = 1 + t.at("Zn") + t.at("TCL") - 6 * k * p4(x.u);
    R v4 = 16 * ((3 - k) * v[0] + k * v[1]) + t.at("Vo");
    R u = v4 + far, Q = sq(sqrt(v4 * t.at("row")) + sqrt(far * g[0]));
    S[k] = p4(T) + 4 * sq(T) * u + 2 * sq(u) + 4 * (T + g[0]) * Q + p4(g[0]) +
           6 * p4(g[1]) + 12 * p4(g[2]) + 8 * p4(g[3]);
  }
  R U;
  for (int k = 0; k < 2; k++)
    inc(U, (1 + k) * sq((sq(S[k]) + 4 * sq(S[k + 1]) + 4 * sq(S[k + 2])) / 9));
  R top = 2 * ln(U / 3);
  if (verbose) {
    cout << " g";
    for (auto h : g)
      cout << " " << ceil12(h);
    cout << " P " << ceil12(P) << " top " << ceil12(top) << " low "
         << ceil12(low);
  }
  return hi(top - low);
}
long cell(int d, int l, int r, int a, int b) {
  auto &x = weight(l);
  auto &y = weight(r);
  auto &m = (d == 3 ? A : B);
  auto t = (!a || r == b)
               ? m.at(b)
               : blend(m.at(a), m.at(b), weight(a).theta(weight(b), y));
  return ceil12(d == 3 ? box3(x, y, t) - x.through(y) : four(x, y, t));
}

int main(int argc,char**argv){
 Precision bits(stoi(argv[1]));init();
 cout<<"precision "<<precision<<endl;
 B[2370000]=read4(2370);B[2400000]=read4(2400);
 require(weight(2400000).u*weight(2400000).beta<1,"pressure guard");
 int l=2384100;
 for(int h:{100,10,1}){
  while(l+h<=2400000){
   long cap=cell(4,l,l+h,2370000,2400000);
   if(cap>54300000000L){cout<<"reject "<<l<<" "<<l+h<<" "<<cap<<endl;break;}
   cout<<"add "<<l<<" "<<l+h<<" "<<cap<<endl;l+=h;
  }
 }
 cout<<"end "<<l<<endl;
}
