#pragma once
#include "../arb_core.hpp"
#include <map>
#include <set>
#include <sstream>

namespace grproof::v5 {
// Producer side of the ledger protocol. No floating conversion or display
// rounding. A triple [a,b,e] denotes the closed dyadic [a,b] * 2^e.
class Ledger {
  using Records = std::map<std::string, std::string>;
  std::map<std::string, Arb> values;
  std::set<std::string> ids;
  Records computed, inequalities, mutations;
  slong bits = precision;

  static std::string interval(const Arb &x) {
    grproof::require(x.finite(), "nonfinite witness");
    Integer a, b, e;
    arb_get_interval_fmpz_2exp(a.v, b.v, e.v, x.v);
    return "[" + a.str() + "," + b.str() + "," + e.str() + "]";
  }
  static std::string quote(const std::string &s) {
    for (unsigned char c : s)
      grproof::require(c >= 32 && c < 127 && c != '"' && c != '\\',
                       "invalid ledger text");
    return "\"" + s + "\"";
  }
  static std::string json(const Records &items) {
    std::string out = "{";
    for (const auto &[id, value] : items) {
      if (out.size() > 1)
        out += ",";
      out += quote(id) + ":" + value;
    }
    return out + "}";
  }
  void insert(const std::string &id) {
    grproof::require(bits == precision, "precision changed");
    grproof::require(!id.empty() && id.find_first_not_of(
        "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_")
        == std::string::npos && ids.insert(id).second, "invalid or duplicate check");
  }

public:
  void ball(const std::string &id, const Arb &x) {
    insert(id);
    grproof::require(x.finite(), "nonfinite result");
    values.emplace(id, x);
  }
  void lt(const std::string &id, const Arb &x, const Arb &y) {
    insert(id);
    if (!(x < y))
      throw std::domain_error("undecided inequality " + id);
    inequalities.emplace(id, "[" + interval(x) + "," + interval(y) + "]");
  }
  void require(const std::string &id, bool predicate) {
    insert(id);
    if (!predicate)
      throw std::domain_error("failed predicate " + id);
    computed.emplace(id, "true");
  }
  template <class Fn>
  void reject(const std::string &id, const std::string &expected, Fn mutation) {
    insert(id);
    try {
      mutation();
    } catch (const std::domain_error &error) {
      if (expected != error.what())
        throw;
      mutations.emplace(id, quote(error.what()));
      return;
    }
    throw std::runtime_error("accepted mutation " + id);
  }
  std::string record(const Ledger *prior) const {
    grproof::require(precision == bits && !values.empty() && !inequalities.empty(),
                     "invalid shard");
    grproof::require(prior ? (prior->bits * 2 == bits && prior->ids == ids &&
                              prior->values.size() == values.size()) : bits == 256,
                     "wrong precision trace");
    Records balls;
    for (const auto &[id, value] : values) {
      if (prior && !prior->values.at(id).contains(value))
        throw std::domain_error("non-nesting result " + id);
      balls.emplace(id, interval(value));
    }
    grproof::require(std::string(flint_version) == FLINT_VERSION, "FLINT ABI mismatch");
    return "{\"bits\":" + std::to_string(bits) + ",\"flint\":" + quote(flint_version) +
           ",\"inequalities\":" + json(inequalities) + ",\"predicates\":" +
           json(computed) + ",\"balls\":" + json(balls) + ",\"rejected\":" +
           json(mutations) + ",\"inside_bits\":" +
           (prior ? std::to_string(prior->bits) : "null") + "}";
  }
};
} // namespace grproof::v5
