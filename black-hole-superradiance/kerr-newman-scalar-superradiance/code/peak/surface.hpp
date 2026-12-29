#pragma once
#include "samples.hpp"
namespace atlas {
using V = vector<R>;
int index(int i, int j, int k) { return (i * ny + j) * nz + k; }
V dct(V x) {
  int step = 1;
  for (int k = 2; k >= 0; k--) {
    int n = lengths[k];
    V table(n * n), y(nn);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        table[i * n + j] = cosine(j, i, n) * (i ? 2 : 1) / n;
    for (int a = 0; a < nn; a++) {
      int i = a / step % n;
      for (int j = 0; j < n; j++)
        arb_addmul(y[a].v, x[a + (j - i) * step].v, table[i * n + j].v, precision);
    }
    x.swap(y);
    step *= n;
  }
  return x;
}
constexpr int D = 20;
using Net = array<array<R, D + 1>, D + 1>;
R choose(int n, int k) {
  if (k < 0 || k > n)
    return 0;
  R x = 1;
  for (int j = 0; j < k; j++)
    x = x * R(n - j) / R(j + 1);
  return x;
}
Net bernstein(const Net &c) {
  Net t, x, y;
  for (int i = 0; i <= D; i++)
    for (int k = 0; k <= D; k++) {
      R a;
      for (int j = 0; j <= k; j++)
        a = a + R((k - j) % 2 ? -1 : 1) * choose(2 * k, 2 * j) * choose(D - k, i - j);
      t[i][k] = a / choose(D, i);
    }
  for (int i = 0; i <= D; i++)
    for (int j = 0; j <= D; j++)
      for (int k = 0; k <= D; k++)
        x[i][j] = x[i][j] + t[i][k] * c[k][j];
  for (int i = 0; i <= D; i++)
    for (int j = 0; j <= D; j++)
      for (int k = 0; k <= D; k++)
        y[i][j] = y[i][j] + x[i][k] * t[j][k];
  return y;
}
pair<Net, Net> split(const Net &x, bool second) {
  Net a, b;
  for (int i = 0; i <= D; i++) {
    array<R, D + 1> t;
    for (int j = 0; j <= D; j++)
      t[j] = second ? x[i][j] : x[j][i];
    for (int k = 0; k <= D; k++) {
      (second ? a[i][k] : a[k][i]) = t[0];
      (second ? b[i][D - k] : b[D - k][i]) = t[D - k];
      for (int j = 0; j < D - k; j++)
        t[j] = (t[j] + t[j + 1]) / 2;
    }
  }
  return {a, b};
}
// Errors in a coefficient l1 norm weighted by 1, i^2, j^2, k^2.
array<R, 4> errors() {
  R noise = sqrt(R(8 * nn)) * R("2e-20");
  array<R, 4> ans;
  for (int j = -1; j < 3; j++) {
    R cost = noise * (j < 0 ? 1 : lengths[j] * lengths[j]);
    for (int i = 0; i < 3; i++) {
      R q = 16 * R0() / power(rho(i), lengths[i]);
      for (int k = 0; k < 3; k++)
        q = q * rho(k) / (rho(k) - 1);
      if (j >= 0) {
        R t = rho(j) - 1;
        q = q * (power((j == i ? lengths[j] : 0) + 1 / t, 2) + rho(j) / (t * t));
      }
      cost = cost + q;
    }
    ans[j + 1] = cost;
  }
  return ans;
}
struct Term {
  int i, j, k;
  R coef;
};
struct Basis {
  array<R, D + 1> f, g, h;
  Basis(R x) {
    f[0] = 1;
    f[1] = x;
    g[1] = 1;
    for (int i = 2; i <= D; i++) {
      f[i] = 2 * x * f[i - 1] - f[i - 2];
      g[i] = 2 * x * g[i - 1] + 2 * f[i - 1] - g[i - 2];
      h[i] = 2 * x * h[i - 1] + 4 * g[i - 1] - h[i - 2];
    }
  }
};
struct Proof {
  vector<Term> terms;
  array<R, 4> err = errors();
  int ext = 0, interior = 0, cells = 0;
  // Either exclude on the Kerr face or place inside the convex basin.
  void face(const Net &z, int i, int j, int n) {
    auto coord = [](int k, int i, int n) { return center(k) + scale(k) * (R(2 * i) / n - 1); };
    if (coord(0, i, n) > R(".0795") && coord(0, i + 1, n) < R(".0825") &&
        coord(1, j, n) > R(".44825") && coord(1, j + 1, n) < R(".44960")) {
      interior++;
      return;
    }
    R cap = R("1.72440400089e-7") - R("1e-13") - err[0];
    bool ok = true;
    for (auto &row : z)
      for (auto &x : row)
        if (!(x < cap))
          ok = false;
    if (ok) {
      ext++;
      return;
    }
    check(n < 512, "Kerr face");
    auto a = split(z, false);
    for (int t = 0; t < 2; t++) {
      auto b = split(t ? a.second : a.first, true);
      face(b.first, 2 * i + t, 2 * j, 2 * n);
      face(b.second, 2 * i + t, 2 * j + 1, 2 * n);
    }
  }
  struct Jet {
    R slope, aa, uu, au, det;
  };
  Jet model(R b, R u, R c) {
    R x = (b - center(0)) / scale(0), y = (u - center(1)) / scale(1),
      z = (c - center(2)) / scale(2);
    check(abs(x) < R(".92") && abs(y) < R(".25") && abs(z) < R("1.00001"), "peak domain");
    Basis X(x), Y(y), Z(z);
    R g, q, h, t, w;
    for (auto &r : terms) {
      auto &[i, j, k, a] = r;
      R f = a * Z.f[k];
      g = g + f * X.g[i] * Y.f[j];
      q = q + a * Z.g[k] * X.f[i] * Y.f[j];
      h = h + f * X.h[i] * Y.f[j];
      t = t + f * X.f[i] * Y.h[j];
      w = w + f * X.g[i] * Y.g[j];
    }
    R a2 = 1 - b * b - c;
    R B = scale(0), U = scale(1);
    g = inflate(g, err[1]) / B;
    q = inflate(q, err[3]) / scale(2);
    h = inflate(h, 25 * err[1]) / (B * B) - g * (1 / b + b / a2);
    t = inflate(t, 2 * err[2]) / (U * U);
    w = inflate(w, 2 * (err[1] + err[2])) / (U * B);
    return {q - g / (2 * b), h, t, w, h * t - w * w};
  }
  void basin(R b, R B, R u, R U, R c, R C, int n = 0) {
    auto r = model(hull(b, B), hull(u, U), hull(c, C));
    if (r.slope < R("-2e-8") && r.aa < 0 && r.det > R("1e-10") &&
        abs(r.aa) + abs(r.uu) < R(".001")) {
      cells++;
      return;
    }
    if (n >= 15) {
      cerr << b << " " << u << " " << c << " " << r.slope << " " << r.det << endl;
      check(false, "basin");
    }
    R v = (b + B) / 2, w = (u + U) / 2, x = (c + C) / 2;
    if (n % 4 == 0 || n % 4 == 2) {
      basin(b, v, u, U, c, C, n + 1);
      basin(v, B, u, U, c, C, n + 1);
    } else if (n % 4 == 1) {
      basin(b, B, u, w, c, C, n + 1);
      basin(b, B, w, U, c, C, n + 1);
    } else {
      basin(b, B, u, U, c, x, n + 1);
      basin(b, B, u, U, x, C, n + 1);
    }
  }
  string prove(V x) {
    V a = dct(std::move(x));
    Net K;
    R bound = a[index(0, 0, 1)];
    for (int i = 0; i < nx; i++)
      for (int j = 0; j < ny; j++)
        for (int k = 0; k < nz; k++) {
          R v = a[index(i, j, k)];
          if (i > D || j > D || abs(v) < R("1e-21")) {
            err[0] = err[0] + abs(v);
            err[1] = err[1] + abs(v) * i * i;
            err[2] = err[2] + abs(v) * j * j;
            err[3] = err[3] + abs(v) * k * k;
            continue;
          }
          if (i || j || k != 1)
            bound = bound + abs(v) * k * k;
          K[i][j] = K[i][j] + (k % 2 ? -v : v);
          terms.push_back({i, j, k, v});
        }
    check(bound + err[3] < R("-3e-7") * scale(2), "fixed b slope");
    check(err[0] < R("2e-16") && err[1] < R("2e-13") && err[2] < R("1e-13") && err[3] < R("1e-14"),
          "DCT errors");
    face(bernstein(K), 0, 0, 1);
    check(interior && ext, "partition");
    check(power(R(".0795"), 2) - R(".001") > power(R(".0729"), 2), "physical containment");
    basin(R(".0729"), R(".0825"), R(".44825"), R(".44960"), 0, R(".001"));
    auto corner = model(R(".083375"), R(".449625"), 0);
    check(corner.slope > R("8e-8"), "unshifted corner");
    ostringstream os;
    os << "surface " << nn << " retained " << terms.size()
       << " error < 2e-16 weighted < 2e-13 1e-13 1e-14\n"
       << "dc_fixed_b < -3e-7 | exterior " << ext << " interior " << interior << "\n"
       << "basin " << cells
       << " dc_fixed_a < -2e-8 hessian < -1e-7 I | unshifted corner dc_fixed_a > 8e-8";
    return os.str();
  }
};
} // namespace atlas
