#pragma once
#include "affine.hpp"
namespace ray {
constexpr int N = 8;
struct Ray : Data {
  using Data::Data;
  Z z;
  double er = 0, ei = 0;
  F logp, j0;
  double inc = 0;
  void start(double X) {
    F B = 2 * b, ap = 2 * p - c;
    Z K = 2 * p * w,
      f0 = Z(u * p * p + a * a * (x * x - g * g) - 2 * a * x, 2 * g * a * (a * x - 1)) + lam +
           rot(K);
    Z f1 = X * (Z(2 * p * u) + 2 * rot(w)), f2(u * F(X) * X);
    Z v(1), y(1), t, old, older;
    I err = 0, total = 0;
    constexpr int n = 12;
    for (int j = 0; j <= n + 2; j++) {
      Z r = (f0 + (2 * j) * rot(K) - Z(j * (j + 1))) * v +
            (f1 + (2 * (j - 1) * F(X)) * rot(w)) * old + f2 * older;
      older = old;
      old = v;
      if (j < n) {
        v = divz(X * r, (j + 1) * Z((j + 1) * B + 2 * ap * g, 2 * D));
        total = total + v.mag();
        y = y + v;
        t = t + (j + 1) * v;
      } else {
        err = err + r.mag();
        v = Z();
      }
    }
    I den = n * (n + 1) - (I(f0.mag()) + f1.mag() + f2.mag());
    if (den.l <= 0)
      throw 0;
    I e = err / den;
    y = Z(y.a.widen(e.h), y.b.widen(e.h));
    t = Z(t.a.widen((n * e).h), t.b.widen((n * e).h));
    z = divz(t, y);
    er = (I(z.a.e) + z.b.e).h;
    z = z.exact();
    I E = total + e;
    double high = D.range().h;
    if (high <= 0 || er > .3)
      throw 0;
    I excess = I(high) * (2 * E / 1024 + sq(E / 1024)) +
               2 * gamma * high * (sq(p.range() + X) + sq(a.range())) * (2 * E + sq(E)) * 7 / X;
    j0 = D / norm(y);
    inc = (excess / norm(y).range()).h;
  }
  // Re-expand at each step. The polynomial residual after multiplication
  // by (1+h*t)(rho+2b)^k is evaluated through its last coefficient.
  template <bool phase> void step(double X, double H) {
    F h = F(H) / X, l = X + 2 * b;
    F m[4];
    Z f[5], k[3];
    F r = p + X, t = 2 * r - c;
    if constexpr (phase) {
      m[0] = l;
      m[1] = H;
      Z K = Z(-D, (2 * p - c) * g) + F(X) * (p + r) * w;
      k[0] = Z(X) - 2 * rot(K);
      k[1] = Z(H) - 4 * H * r * rot(w);
      k[2] = (-2 * F(H) * H) * rot(w);
      Z A = Z(u * r * r + a * a * (x * x - g * g) - 2 * a * x, 2 * g * a * (a * x - 1)) + lam +
            2 * r * rot(w);
      Z B = H * (Z(2 * r * u) + 2 * rot(w)), C(F(H) * H * u);
      f[0] = X * A;
      f[1] = H * A + X * B;
      f[2] = H * B + X * C;
      f[3] = H * C;
    } else {
      m[0] = l * l;
      m[1] = 2 * H * l;
      m[2] = F(H) * H;
      k[0] = Z(X * l);
      k[1] = Z(F(H) * (X + l));
      k[2] = Z(m[2]);
      F s = x * x, L = 2 * x * X - D, L1 = 2 * x * H;
      Z A(lam.a + s * (d * r * r - t) + g * g * t, -2 * glo * x * (r * r + t + a * a * nu));
      Z B(2 * H * (s * (d * r - 1) + g * g), -4 * glo * x * H * (r + 1)),
          C(m[2] * s * d, -2 * glo * x * m[2]);
      f[0] = k[0].a * A + Z(sqr(g * t) - L * L, -2 * glo * t * L);
      f[1] = k[0].a * B + k[1].a * A +
             Z(4 * g * g * t * H - 2 * L * L1, -2 * glo * (t * L1 + 2 * H * L));
      f[2] = k[0].a * C + k[1].a * B + m[2] * A + Z(4 * g * g * m[2] - L1 * L1, -4 * glo * H * L1);
      f[3] = k[1].a * C + m[2] * B;
      f[4] = m[2] * C;
    }
    constexpr int K = phase ? 1 : 2;
    F den[4];
    den[0] = m[0];
    for (int j = 1; j <= K + 1; j++)
      den[j] = m[j] + h * m[j - 1];
    F inv0 = inverse(m[0]);
    Z y[N + 1], sqy[2 * N + 1];
    y[0] = z;
    double ra = 0, rb = 0;
    for (int i = 0; i <= 2 * N + K; i++) {
      if (i <= 2 * N) {
        Z v;
        for (int j = max(0, i - N); j <= i / 2; j++) {
          Z a = y[j], b = y[i - j];
          Z w = phase ? a * b : Z(a.a * b.a, a.a * b.b + a.b * b.a);
          v = v + (2 * j == i ? w : 2 * w);
        }
        sqy[i] = v;
      }
      Z v = i <= 4 ? f[i] : Z();
      for (int j = 0; j <= min(2, i); j++) {
        if (j <= K && i - j <= 2 * N)
          v = v - m[j] * sqy[i - j];
        if (i - j <= N)
          v = v - (phase ? k[j] * y[i - j] : k[j].a * y[i - j]);
      }
      v = h * v;
      for (int j = 1; j <= min(K + 1, i); j++)
        if (i - j < N)
          v = v - ((i - j + 1) * den[j]) * y[i - j + 1];
      double a, b;
      if (i < N) {
        Z val = inv0 * v;
        y[i + 1] = Z((val.a / (i + 1)).exact(), (val.b / (i + 1)).exact());
        // bound exact residual including error of nominal coefficients
        v = v - ((i + 1) * m[0]) * y[i + 1];
        a = v.a.mag();
        b = v.b.mag();
      } else {
        a = v.a.mag();
        b = v.b.mag();
      }
      ra += a / (i + 1);
      rb += b / (i + 1);
    }
    double hn = h.range().mag();
    I end = I(X) + H;
    I span(min(X, end.l), max(X, end.h)), D2 = span + 2 * b.range();
    I divisor = I(min(1., (end / X).l)) * (phase ? D2 : sq(D2));
    I residualA = I(ra) * (1 + 1e-11) / divisor, residualB = I(rb) * (1 + 1e-11) / divisor;
    Z v = y[0];

    I rangeA = v.a.range(), rangeB = v.b.range();
    for (int j = 1; j <= N; j++) {
      v = v + y[j];
      rangeA = rangeA + I(0, 1) * y[j].a.range();
      rangeB = rangeB + I(0, 1) * y[j].b.range();
    }
    // Damping in log radius. kappa is positive on the outward phase steps.
    I T = span / D2;
    I dt = I(H) / span;
    I damp = dt * (T + 2 * rangeA);
    I time = h.range(); // logarithmic time integral
    I q = time / (2 + time), q2 = sq(q);
    I duration = 2 * q * (1 + q2 * (I(1) / 3 + q2 * (I(1) / 5 + q2 / (7 * (1 - I(0, q2.h))))));
    F integral, term;
    for (int j = 0; j <= N; j++) {
      term = y[j].a - h * term;
      integral = integral + term / (j + 1);
    }
    I rem = I(term.range().mag()) * hn * hn / ((N + 2) * I(min(1., (end / X).l)));
    I mean = duration * T + 2 * ((h * integral).range() + width(rem.h));
    if constexpr (phase) {
      I defect = residualA + residualB;
      I B = 2 * (I(er) + defect) + 1e-18;
      if ((damp - I(hn) * B).l < -.6)
        throw 0;
      I decay = expi(-(mean - I(hn) * B)), amp = expi(-(damp - I(hn) * B));
      I err = I(er) * decay + defect * I(max(1., amp.h));
      // Use the sharper of the two uniform bounds for the log integral.
      B = I(min(B.h, (I(er) + defect).h * max(1., amp.h) * 1.000000001));
      logp = logp + (2 * h * integral).widen((2 * (rem + B * hn)).h);
      // j = (rho+2b) Im(rho R'/R). Positive sources only.
      I C = 2 * (p.range() + span) - c.range(), L = 2 * x.range() * span - Data::D.range();
      I loss = 2 * gamma * I(max(0., (-C * L / D2).h)) * hn;
      I A = rangeA + width(B.h);
      inc = (I(inc) + loss * expi(I(logp.range().h) + 2 * hn * I(A.mag()))).h;
      er = (err + v.a.e + v.b.e).h;
      if (!(er < .5))
        throw 0;
    } else {
      // J = (glo/gamma) Im z. Its sign is positive for a match.
      // The forward estimate need only control J from above.
      I E(er), G(ei), h0(dt.mag());
      I ea = E, eb = G;
      I aa = 0, bb = 0;
      for (int rep = 0; rep < 8; rep++) {
        I mu = mean - h0 * ea;
        auto grow = expi(-mu);
        I scale(max(1., expi(-damp + h0 * ea).h));
        I jabs = I(rangeB.mag()) + eb;
        I defa = residualA + h0 * sq((gamma / glo) * jabs);
        I defb = residualB + 2 * h0 * ea * jabs;
        aa = E * grow + defa * scale;
        bb = G * grow + defb * scale;
        I ma = (E + defa) * scale, mb = (G + defb) * scale;
        if (ea.l > ma.h && eb.l > mb.h)
          break;
        if (rep == 7)
          throw 0;
        ea = I((ma * 1.1 + 1.e-16).h);
        eb = I((mb * 1.1 + 1.e-18).h);
      }
      er = (aa + v.a.e).h;
      ei = (bb + v.b.e).h;
      if (!(er < 30 && ei < 1))
        throw 0;
    }
    z = v.exact();
  }
  void switch_to_real(double X) {
    F l = X + 2 * b, r = p + X;
    F A = z.a + g * (r * r + a * a) / l;
    F J = (j0.widen(inc) * expf(-logp)) / l;
    er = (I(er) + A.e).h;
    ei = J.e;
    z = Z(A.exact(), J.exact());
  }
};
} // namespace ray
