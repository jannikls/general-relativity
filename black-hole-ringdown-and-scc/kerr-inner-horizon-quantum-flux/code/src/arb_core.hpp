#pragma once
#include <algorithm>
#include <array>
#include <concepts>
#include <exception>
#include <flint/acb_mat.h>
#include <flint/acb_poly.h>
#include <flint/arb_mat.h>
#include <flint/arb_poly.h>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

namespace enclosure {
inline thread_local slong precision = 256;
inline void require(bool test, const char *why) {
  if (!test)
    throw std::domain_error(why);
}
struct Precision {
  slong saved = precision;
  explicit Precision(slong bits) {
    require(bits >= 32 && bits <= 1000000, "invalid precision");
    precision = bits;
  }
  ~Precision() { precision = saved; }
  Precision(const Precision &) = delete;
  Precision &operator=(const Precision &) = delete;
};
inline std::string owned_string(char *p) {
  std::unique_ptr<char, decltype(&flint_free)> data(p, flint_free);
  if (!p)
    throw std::bad_alloc();
  return std::string(p);
}
#define GR_VALUE(Name, api)                                                    \
  api##_t v;                                                                   \
  Name() { api##_init(v); }                                                    \
  Name(const Name &x) : Name() { api##_set(v, x.v); }                          \
  Name(Name &&x) noexcept : Name() { api##_swap(v, x.v); }                     \
  Name &operator=(Name x) noexcept {                                           \
    api##_swap(v, x.v);                                                        \
    return *this;                                                              \
  }                                                                            \
  ~Name() { api##_clear(v); }
#define GR_NUMBER(Name, api)                                                   \
  GR_VALUE(Name, api)                                                          \
  Name(slong n) : Name() { api##_set_si(v, n); }                               \
  template <std::floating_point T> Name(T) = delete;                           \
  bool finite() const { return api##_is_finite(v); }                           \
  bool contains_zero() const { return api##_contains_zero(v); }                \
  bool disjoint_from_zero() const { return finite() && !contains_zero(); }     \
  bool contains(const Name &b) const {                                         \
    return finite() && b.finite() && api##_contains(v, b.v);                   \
  }                                                                            \
  bool strictly_contains(const Name &b) const {                                \
    return finite() && b.finite() && api##_contains_interior(v, b.v);          \
  }                                                                            \
  friend Name operator+(const Name &a, const Name &b) {                        \
    Name c;                                                                    \
    api##_add(c.v, a.v, b.v, precision);                                       \
    return c;                                                                  \
  }                                                                            \
  friend Name operator-(const Name &a, const Name &b) {                        \
    Name c;                                                                    \
    api##_sub(c.v, a.v, b.v, precision);                                       \
    return c;                                                                  \
  }                                                                            \
  friend Name operator-(const Name &a) {                                       \
    Name c;                                                                    \
    api##_neg(c.v, a.v);                                                       \
    return c;                                                                  \
  }                                                                            \
  friend Name operator*(const Name &a, const Name &b) {                        \
    Name c;                                                                    \
    api##_mul(c.v, a.v, b.v, precision);                                       \
    return c;                                                                  \
  }                                                                            \
  friend Name operator/(const Name &a, const Name &b) {                        \
    require(b.disjoint_from_zero(), "singular divisor");                       \
    Name c;                                                                    \
    api##_div(c.v, a.v, b.v, precision);                                       \
    return c;                                                                  \
  }                                                                            \
  friend Name mid(const Name &a) {                                             \
    Name c;                                                                    \
    api##_get_mid(c.v, a.v);                                                   \
    return c;                                                                  \
  }
struct Integer {
  fmpz_t v;
  Integer() { fmpz_init(v); }
  ~Integer() { fmpz_clear(v); }
  Integer(const Integer &) = delete;
  Integer &operator=(const Integer &) = delete;
  std::string str() const { return owned_string(fmpz_get_str(nullptr, 10, v)); }
};
inline void arb_get_mid(arb_t y, const arb_t x) { arb_get_mid_arb(y, x); }
struct Arb {
  GR_NUMBER(Arb, arb)
  explicit Arb(const std::string &s) : Arb() {
    require(s.find('\0') == std::string::npos &&
                !arb_set_str(v, s.c_str(), precision) && finite(),
            "invalid Arb");
  }
  bool is_strictly_positive() const { return finite() && arb_is_positive(v); }
  bool is_strictly_negative() const { return finite() && arb_is_negative(v); }
  bool strictly_less_than(const Arb &b) const {
    return finite() && b.finite() && arb_lt(v, b.v);
  }
  friend bool operator<(const Arb &a, const Arb &b) {
    return a.strictly_less_than(b);
  }
  friend bool operator>(const Arb &a, const Arb &b) { return b < a; }
  std::string dump() const { return owned_string(arb_dump_str(v)); }
  std::string str(slong digits = 16) const {
    return owned_string(arb_get_str(v, digits, 0));
  }
  // Canonical integer endpoints in units of 10^-places.
  std::string canonical(unsigned places = 40) const {
    require(finite() && places <= 100000, "decimal range");
    Integer ten, scale, l, h;
    fmpz_set_ui(ten.v, 10);
    fmpz_pow_ui(scale.v, ten.v, places);
    Arb t;
    arb_mul_fmpz(t.v, v, scale.v, ARF_PREC_EXACT);
    arf_t lo, hi;
    arf_init(lo);
    arf_init(hi);
    arb_get_interval_arf(lo, hi, t.v, ARF_PREC_EXACT);
    arf_get_fmpz(l.v, lo, ARF_RND_FLOOR);
    arf_get_fmpz(h.v, hi, ARF_RND_CEIL);
    arf_clear(lo);
    arf_clear(hi);
    return "[" + l.str() + "," + h.str() + "]e-" + std::to_string(places);
  }
};
struct Acb {
  GR_NUMBER(Acb, acb)
  Acb(const Arb &x, const Arb &y = 0) : Acb() { acb_set_arb_arb(v, x.v, y.v); }
  Arb re() const {
    Arb a;
    arb_set(a.v, acb_realref(v));
    return a;
  }
  Arb im() const {
    Arb a;
    arb_set(a.v, acb_imagref(v));
    return a;
  }
  std::string canonical(unsigned places = 40) const {
    return re().canonical(places) + "," + im().canonical(places);
  }
};
struct ArbPoly {
  GR_VALUE(ArbPoly, arb_poly)
};
struct AcbPoly {
  GR_VALUE(AcbPoly, acb_poly)
};
#undef GR_NUMBER
#undef GR_VALUE
#define GR_MATRIX(Name, Scalar, api, base)                                     \
  struct Name {                                                                \
    api##_t v;                                                                 \
    Name(slong r = 0, slong c = 0) {                                           \
      require(r >= 0 && c >= 0 && r <= 10000000 && c <= 10000000 &&            \
                  r * c <= 100000000,                                          \
              "matrix dimensions");                                            \
      api##_init(v, r, c);                                                     \
    }                                                                          \
    Name(const Name &a) : Name(a.rows(), a.cols()) { api##_set(v, a.v); }      \
    Name(Name &&a) noexcept : Name() { api##_swap(v, a.v); }                   \
    Name &operator=(Name a) noexcept {                                         \
      api##_swap(v, a.v);                                                      \
      return *this;                                                            \
    }                                                                          \
    ~Name() { api##_clear(v); }                                                \
    slong rows() const { return api##_nrows(v); }                              \
    slong cols() const { return api##_ncols(v); }                              \
    void check(slong i, slong j) const {                                       \
      require(0 <= i && i < rows() && 0 <= j && j < cols(), "matrix index");   \
    }                                                                          \
    void set(slong i, slong j, const Scalar &x) {                              \
      check(i, j);                                                             \
      base##_set(api##_entry(v, i, j), x.v);                                   \
    }                                                                          \
    Scalar operator()(slong i, slong j) const {                                \
      check(i, j);                                                             \
      Scalar x;                                                                \
      base##_set(x.v, api##_entry(v, i, j));                                   \
      return x;                                                                \
    }                                                                          \
  };
GR_MATRIX(ArbMat, Arb, arb_mat, arb)
GR_MATRIX(AcbMat, Acb, acb_mat, acb)
#undef GR_MATRIX
inline Arb lower(const Arb &x) {
  Arb y;
  arb_get_lbound_arf(arb_midref(y.v), x.v, precision);
  return y;
}
inline Arb upper(const Arb &x) {
  Arb y;
  arb_get_ubound_arf(arb_midref(y.v), x.v, precision);
  return y;
}
inline Arb abs(const Arb &x) {
  Arb y;
  arb_abs(y.v, x.v);
  return y;
}
inline Arb abs(const Acb &x) {
  Arb y;
  acb_abs(y.v, x.v, precision);
  return y;
}
inline Arb radius(const Acb &x) {
  Arb y;
  acb_get_rad_ubound_arf(arb_midref(y.v), x.v, precision);
  return y;
}
inline Arb sqrt(const Arb &x) {
  Arb y;
  arb_sqrt(y.v, x.v, precision);
  require(y.finite(), "real sqrt");
  return y;
}
inline Acb sqrt(const Acb &x) {
  Acb y;
  acb_sqrt(y.v, x.v, precision);
  require(y.finite(), "complex sqrt");
  return y;
}
inline Arb pi() {
  Arb p;
  arb_const_pi(p.v, precision);
  return p;
}
inline Arb hull(const Arb &x, const Arb &y) {
  Arb z;
  arb_union(z.v, x.v, y.v, precision);
  return z;
}
inline Acb hull(const Acb &x, const Acb &y) {
  return {hull(x.re(), y.re()), hull(x.im(), y.im())};
}
template <class T> T inflate(T x, const Arb &r) {
  require(r.finite() && arb_is_nonnegative(r.v), "invalid error radius");
  if constexpr (std::same_as<T, Arb>)
    arb_add_error(x.v, r.v);
  else
    acb_add_error_arb(x.v, r.v);
  return x;
}
inline Arb power(Arb x, unsigned n) {
  Arb y;
  arb_pow_ui(y.v, x.v, n, precision);
  return y;
}
template <class Fn>
auto parallel_for_deterministic(size_t count, size_t workers, Fn fn) {
  using T = std::decay_t<std::invoke_result_t<Fn &, size_t>>;
  require(workers != 0, "no workers");
  workers = std::min(count, workers);
  std::vector<std::optional<T>> slots(count);
  std::vector<std::exception_ptr> errors(count);
  std::vector<std::thread> pool;
  struct Join {
    std::vector<std::thread> &threads;
    ~Join() {
      for (auto &t : threads)
        if (t.joinable())
          t.join();
    }
  } join{pool};
  for (size_t w = 0; w < workers; ++w)
    pool.emplace_back([&, w, p = precision] {
      precision = p;
      for (size_t i = w; i < count; i += workers) {
        try {
          slots[i].emplace(fn(i));
        } catch (...) {
          errors[i] = std::current_exception();
        }
      }
      flint_cleanup();
    });
  for (auto &t : pool)
    t.join();
  std::vector<T> result;
  result.reserve(count);
  for (size_t i = 0; i < count; ++i) {
    if (errors[i])
      std::rethrow_exception(errors[i]);
    result.push_back(std::move(*slots[i]));
  }
  return result;
}
} // namespace enclosure
