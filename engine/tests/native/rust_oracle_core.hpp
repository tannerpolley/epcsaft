#pragma once
#include "core/linear_error.hpp"
#if __has_include(<boost/multiprecision/cpp_bin_float.hpp>)
#include <boost/multiprecision/cpp_bin_float.hpp>
#define ORACLE_BOOST_REFERENCE
#endif

namespace oracle_core {
using namespace rust_oracle_util;
using Wide = epcsaft::WiderScalar;
using View = std::string_view;

void require(bool valid) {
  if (!valid)
    throw std::invalid_argument("invalid core payload");
}
unsigned decimal(View s, unsigned max) {
  unsigned n = 0;
  auto r = std::from_chars(s.data(), s.data() + s.size(), n);
  require(r.ec == std::errc{} && r.ptr == s.data() + s.size() && n <= max);
  return n;
}
struct Output {
  View id;
  std::size_t &count;
  void value(View name, double x, View unit = "1") const {
    emit_row_value(id, name, 0, "-", unit, x, count);
  }
  void chunks(const std::string &prefix, View s) const {
    value(prefix + "_len", s.size());
    for (std::size_t i = 0; i < s.size(); i += 6) {
      std::uint64_t word = 0;
      for (unsigned j = 0; j < 6; ++j)
        word = word * 256 +
               (i + j < s.size() ? static_cast<unsigned char>(s[i + j]) : 0);
      value(prefix + "." + std::to_string(i / 6), static_cast<double>(word));
    }
  }
  template <class B> void derivative(View name, unsigned mask, B x) const {
    std::string tuple;
    unsigned order = 0;
    for (unsigned i = 0; mask; ++i, mask >>= 1)
      if (mask & 1) {
        if (order++)
          tuple += ".";
        tuple += std::to_string(i);
      }
    emit_row_value(id, name, order, order ? tuple : "-", "1",
                   static_cast<double>(x), count);
  }
};

void catalog(Output out) {
  using namespace epcsaft::policy;
  auto index = [](const Tolerance *p) {
    auto it = std::find(std::begin(ENTRIES), std::end(ENTRIES), p);
    require(it != std::end(ENTRIES));
    return it - std::begin(ENTRIES);
  };
  for (std::size_t i = 0; i < std::size(ENTRIES); ++i) {
    const auto &p = *ENTRIES[i];
    auto key = "p." + std::to_string(i) + "." + p.name + ".";
    out.value(key + "value", p.value);
    out.value(key + "category", static_cast<int>(p.category));
    out.value(key + "factor", p.factor);
    out.value(key + "upstream", p.upstream ? index(p.upstream) + 1 : 0);
    out.chunks(key + "source", p.source);
  }
  out.value("dense_dimension", EQUILIBRIUM_DENSE_KKT_MAX_DIMENSION);
  for (std::size_t i = 0; i < SOLVER_POLICIES.size(); ++i) {
    auto key = "solver." + std::to_string(i) + ".";
    out.value(key + "index", index(SOLVER_POLICIES[i]));
    out.chunks(key + "unit", SOLVER_UNITS[i]);
  }
}
void constants(Output out) {
#define CONSTANT(name, unit) out.value(#name, epcsaft::name, #unit)
  CONSTANT(ELEMENTARY_CHARGE_C, C);
  CONSTANT(VACUUM_PERMITTIVITY_F_PER_M, F_per_m);
  CONSTANT(BOLTZMANN_J_PER_K, J_per_K);
  CONSTANT(AVOGADRO_PER_MOL, per_mol);
  CONSTANT(FARADAY_C_PER_MOL, C_per_mol);
  CONSTANT(GAS_CONSTANT_J_PER_MOL_K, J_per_mol_K);
  CONSTANT(SPEED_OF_LIGHT_M_PER_S, m_per_s);
  CONSTANT(PI, 1);
  CONSTANT(ANGSTROM_M, m_per_A);
  CONSTANT(DEBYE_C_M, C_m_per_D);
  CONSTANT(DEBYE_SQUARED_J_ANGSTROM3, J_A3_per_D2);
  CONSTANT(NUMBER_DENSITY_PER_ANGSTROM3, Aneg3_per_mol_mneg3);
#undef CONSTANT
}

Wide operand(View &payload, bool last) {
  using std::ldexp;
  auto integer = [&](double min, double max, bool end = false) {
    double x = decode_f64(end ? take_last_field(payload) : take_field(payload));
    require(x >= min && x <= max && std::trunc(x) == x &&
            !(x == 0 && std::signbit(x)));
    return static_cast<std::int64_t>(x);
  };
  bool negative = integer(0, 1) != 0;
  int e = static_cast<int>(integer(-16382, 16383));
  auto hi = static_cast<std::uint64_t>(integer(0, UINT32_MAX));
  auto lo = static_cast<std::uint64_t>(integer(0, UINT32_MAX, last));
  require(e == -16382 || hi >= 0x80000000u);
  Wide x = ldexp(Wide((hi << 32) | lo), e - 63);
  return negative ? -x : x;
}

template <class B> B evaluate(View fn, B x, B y, B z) {
  using namespace std;
  if (fn == "add")
    return x + y;
  if (fn == "sub")
    return x - y;
  if (fn == "mul")
    return x * y;
  if (fn == "div")
    return x / y;
  if (fn == "sqrt")
    return sqrt(x);
  if (fn == "exp")
    return exp(x);
  if (fn == "expm1")
    return expm1(x);
  if (fn == "log")
    return log(x);
  if (fn == "log1p")
    return log1p(x);
  if (fn == "pow")
    return pow(x, y);
  if (fn == "sin")
    return sin(x);
  if (fn == "cos")
    return cos(x);
  if (fn == "sinh")
    return sinh(x);
  if (fn == "cosh")
    return cosh(x);
  if constexpr (std::is_same_v<B, Wide>)
    return epcsaft::core::product_residual(x, y, z);
  else
    return x * y - z;
}
#ifdef ORACLE_BOOST_REFERENCE
template <unsigned Bits> Wide reference(View fn, Wide x, Wide y, Wide z) {
  using namespace boost::multiprecision;
  using B =
      number<cpp_bin_float<Bits, digit_base_2, void, int, -100000, 100000>,
             et_off>;
  B result = evaluate(fn, B(x), B(y), B(z));
  if (!isfinite(result) || result == 0)
    return static_cast<Wide>(result);
  int exponent;
  frexp(abs(result), &exponent);
  int shift = std::max(-16445, exponent - 64);
  B scaled = ldexp(abs(result), -shift);
  B n = floor(scaled);
  if (scaled - n > B(0.5) || (scaled - n == B(0.5) && fmod(n, B(2)) != 0))
    ++n;
  Wide rounded = static_cast<Wide>(ldexp(n, shift));
  return result < 0 ? -rounded : rounded;
}
#endif
void wide(Output out, View payload, bool ref) {
  using namespace std;
  auto fn = take_field(payload);
  constexpr View unary[] = {"sqrt", "exp", "expm1", "log", "log1p",
                            "sin",  "cos", "sinh",  "cosh"};
  bool one = find(begin(unary), end(unary), fn) != end(unary);
  require(one || fn == "add" || fn == "sub" || fn == "mul" || fn == "div" ||
          fn == "pow" || fn == "residual");
  Wide x = operand(payload, one);
  Wide y = one ? Wide(0) : operand(payload, fn != "residual");
  Wide z = fn == "residual" ? operand(payload, true) : Wide(0);
  Wide r = 0;
  View cause;
  if (!ref) {
    try {
      r = evaluate(fn, x, y, z);
    } catch (const runtime_error &error) {
      // The software WiderScalar signals this range error by exception.
      if (fn != "residual" ||
          View(error.what()) != "product residual outside wider scalar range")
        throw;
      cause = "residual_range";
    }
  } else {
#ifdef ORACLE_BOOST_REFERENCE
    // Large argument reduction needs the separately certified offline vectors.
    bool trig = fn == "sin" || fn == "cos";
    if (trig && abs(x) > ldexp(Wide(1), 192))
      cause = "reference_backend_absent";
    else {
      Wide low =
          trig ? reference<512>(fn, x, y, z) : reference<256>(fn, x, y, z);
      r = trig ? reference<768>(fn, x, y, z) : reference<512>(fn, x, y, z);
      if (!(isnan(low) && isnan(r)) && (low != r || signbit(low) != signbit(r)))
        throw runtime_error("reference rounding disagreement");
    }
#elif defined(__GLIBC__) && defined(__FLT128_MANT_DIG__) && defined(__USE_GNU)
    // glibc binary128 arithmetic is a live cross-check, not a range
    // certificate.
    _Float128 a = x, b = y, c = z;
    if (fn == "add")
      r = static_cast<Wide>(a + b);
    else if (fn == "sub")
      r = static_cast<Wide>(a - b);
    else if (fn == "mul")
      r = static_cast<Wide>(a * b);
    else if (fn == "div")
      r = static_cast<Wide>(a / b);
    else if (fn == "sqrt")
      r = static_cast<Wide>(sqrtf128(a));
    else if (fn == "residual")
      r = static_cast<Wide>(fmaf128(a, b, -c));
    else
      cause = "reference_backend_absent";
#else
    cause = "reference_backend_absent";
#endif
  }
  if (isnan(r))
    cause = "domain";
  if (isinf(r))
    cause = fn == "residual" ? "residual_range"
            : signbit(r)     ? "negative_infinity"
                             : "positive_infinity";
  int e = -16382;
  uint64_t m = 0;
  if (cause.empty() && r != 0) {
    int n;
    frexp(abs(r), &n);
    e = max(e, n - 1);
    m = static_cast<uint64_t>(ldexp(abs(r), 63 - e));
  }
  const double fields[] = {double(signbit(r)), double(e), double(m >> 32),
                           double(m & UINT32_MAX)};
  unsigned i = 0;
  for (auto suffix : {".sign", ".exp", ".hi", ".lo"}) {
    auto key = string(fn) + suffix;
    if (cause.empty())
      out.value(key, fields[i++]);
    else
      emit_row_unavailable(out.id, key, 0, "-", "1", cause, out.count);
  }
}
template <unsigned D, class B> void series(Output out, View fn, View payload) {
  using namespace std;
  epcsaft::Taylor<D, B> x, y;
  for (unsigned j = 0; j <= D; ++j)
    x.c[j] = decode_f64(j == D && fn != "pow" ? take_last_field(payload)
                                              : take_field(payload));
  if (fn == "polynomial")
    y = x * x * x * x * x - B(3) * x * x + B(1);
  else if (fn == "reciprocal")
    y = B(1) / x;
  else if (fn == "sqrt")
    y = epcsaft::scalar_sqrt(x);
  else if (fn == "exp")
    y = epcsaft::scalar_exp(x);
  else if (fn == "expm1")
    y = epcsaft::scalar_expm1(x);
  else if (fn == "log")
    y = epcsaft::scalar_log(x);
  else if (fn == "log1p")
    y = epcsaft::scalar_log1p(x);
  else if (fn == "pow") {
    require(x.c[0] > 0);
    y = epcsaft::scalar_exp(B(decode_f64(take_last_field(payload))) *
                            epcsaft::scalar_log(x));
  } else {
    // Independent analytic cycles for affine paths only.
    bool hyper = fn == "sinh" || fn == "cosh";
    require(hyper || fn == "sin" || fn == "cos");
    for (unsigned j = 2; j <= D; ++j)
      require(x.c[j] == 0);
    B s = hyper ? sinh(x.c[0]) : sin(x.c[0]),
      c = hyper ? cosh(x.c[0]) : cos(x.c[0]);
    B power = 1;
    for (unsigned j = 0; j <= D; ++j) {
      out.derivative(fn, (1u << j) - 1,
                     power * ((fn == "sin" || fn == "sinh") ? s : c));
      B next = hyper ? s : -s;
      s = c;
      c = next;
      power *= x.c[1];
    }
    return;
  }
  unsigned factorial = 1;
  for (unsigned j = 0; j <= D; ++j) {
    if (j)
      factorial *= j;
    out.derivative(fn, (1u << j) - 1, B(factorial) * y.c[j]);
  }
}

template <class B> struct Monomial {
  unsigned m;
  unsigned powers[5]{};
  B x[5]{}, seed[5][5]{};
  template <unsigned K> B polarize(unsigned mask) const {
    B total = 0;
    for (unsigned u = mask;; u = (u - 1) & mask) {
      epcsaft::Taylor<K, B> product(B(1));
      for (unsigned i = 0; i < m; ++i) {
        epcsaft::Taylor<K, B> path(x[i]);
        for (unsigned j = 0; j < 5; ++j)
          if (u & (1u << j))
            path.c[1] += seed[j][i];
        for (unsigned j = 0; j < powers[i]; ++j)
          product *= path;
      }
      bool negative = false;
      for (unsigned bits = mask ^ u; bits; bits &= bits - 1)
        negative = !negative;
      total += negative ? -product.c[K] : product.c[K];
      if (!u)
        return total;
    }
  }
};
template <class B> void derivatives(Output out, View payload, bool mixed) {
  View fn = mixed ? "monomial" : take_field(payload);
  unsigned d = decimal(take_field(payload), 5);
  require(d > 0);
  if (!mixed) {
    switch (d) {
    case 1:
      return series<1, B>(out, fn, payload);
    case 2:
      return series<2, B>(out, fn, payload);
    case 3:
      return series<3, B>(out, fn, payload);
    case 4:
      return series<4, B>(out, fn, payload);
    default:
      return series<5, B>(out, fn, payload);
    }
  }
  Monomial<B> p;
  p.m = decimal(take_field(payload), 5);
  require(p.m > 0);
  unsigned degree = 0;
  for (unsigned i = 0; i < p.m; ++i) {
    p.powers[i] = decimal(take_field(payload), 5 - degree);
    degree += p.powers[i];
  }
  for (unsigned i = 0; i < p.m; ++i)
    p.x[i] = decode_f64(take_field(payload));
  for (unsigned j = 0; j < d; ++j)
    for (unsigned i = 0; i < p.m; ++i)
      p.seed[j][i] =
          decode_f64(j + 1 == d && i + 1 == p.m ? take_last_field(payload)
                                                : take_field(payload));
  for (unsigned mask = 0; mask < (1u << d); ++mask) {
    unsigned k = 0;
    for (unsigned bits = mask; bits; bits &= bits - 1)
      ++k;
    B value = 1;
    switch (k) {
    case 0:
      for (unsigned i = 0; i < p.m; ++i)
        for (unsigned j = 0; j < p.powers[i]; ++j)
          value *= p.x[i];
      break;
    case 1:
      value = p.template polarize<1>(mask);
      break;
    case 2:
      value = p.template polarize<2>(mask);
      break;
    case 3:
      value = p.template polarize<3>(mask);
      break;
    case 4:
      value = p.template polarize<4>(mask);
      break;
    default:
      value = p.template polarize<5>(mask);
    }
    out.derivative(fn, mask, value);
  }
}
} // namespace oracle_core

inline bool dispatch_core(std::string_view id, std::string_view op,
                          std::string_view payload, std::size_t &count) {
  using namespace oracle_core;
  Output out{id, count};
  if (op == "core_policy") {
    require(payload == "catalog_v1");
    catalog(out);
  } else if (op == "core_constants") {
    require(payload == "si_v1");
    constants(out);
  } else if (op == "core_wide" || op == "core_wide_ref")
    wide(out, payload, op == "core_wide_ref");
  else if (op == "core_series" || op == "core_mixed") {
    auto base = take_field(payload);
    require(base == "f64" || base == "wide");
    if (base == "f64")
      derivatives<double>(out, payload, op == "core_mixed");
    else
      derivatives<Wide>(out, payload, op == "core_mixed");
  } else
    return false;
  return true;
}
