#pragma once
namespace atlas {
// Independently evaluate the fourth-order derivative stencil in the KN tube.
C residual(R b, R u, C w) {
  auto p = coeff(C(b), C(u), C(0), w, 15, 15);
  return Leaver{p.B, p.V, p.E, p.F, p.S}.determinant(50000);
}
string stationary(istream &in) {
  Precision bits(320);
  array<R, 4> seed;
  for (auto &r : seed) {
    string s;
    check(bool(in >> s), "seed");
    r = R(s);
  }
  auto [x, y, a, u] = seed;
  R b = root(1 - a * a), h("1e-14"), r(".001");
  check(a > 0 && b > R(".0819") && b < R(".0821") && u > R(".4488") && u < R(".4490") && a / b < 13,
        "seed geometry");
  for (int j : {0, 1}) {
    R arc = scale(j) * (rho(j) - 1 / rho(j)) / 2;
    check(abs((j ? u : b) - center(j)) + r < arc, "Cauchy disk");
  }
  auto values = parallel_for_deterministic(9, 8, [&](size_t i) {
    constexpr int shift[] = {-2, -1, 1, 2};
    R z = i == 8 ? R(0) : h * shift[i % 4], B = i < 4 ? b + z : b, U = i < 4 ? u : u + z;
    C w(x, y);
    if (i != 8) {
      C prev = mid(w + R("1e-8"));
      C f = residual(B, U, prev);
      for (int k = 0; k < 4; k++) {
        C t = residual(B, U, w), next = mid(w - t * (w - prev) / (t - f));
        f = t;
        prev = w;
        w = next;
      }
    }
    check(abs(w - C(predict(U))) < R0(), "seed disk");
    R err = 2 * R0() * abs(residual(B, U, w)) / R(".015");
    check(err < R("1e-59"), "seed height residual");
    return inflate(w.im(), upper(err));
  });
  for (int j : {0, 4}) {
    R v = (values[j] - 8 * values[j + 1] + 8 * values[j + 2] - values[j + 3]) / (12 * h);
    check(abs(v) + 16 * R0() * power(h, 4) / power(r, 5) < R("1e-42"), "stationarity");
  }
  check(y - R("1e-56") > R("1.72440400090661477061063485269570695e-7") &&
            y + R("1e-56") < R("1.72440400090661477061063485269570696e-7"),
        "height");
  return "stationary 9 residual<1e-59 gradient<2e-41 "
         "height=(1.72440400090661477061063485269570695,1.72440400090661477061063485269570696)e-7";
}
} // namespace atlas
