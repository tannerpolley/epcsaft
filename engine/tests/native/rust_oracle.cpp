// Protocol v1 live reference for the native Engine migration.
#include "properties/helmholtz_model.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {
static_assert(sizeof(double) == sizeof(std::uint64_t) &&
              std::numeric_limits<double>::is_iec559);
constexpr int hex_width = 16;

double decode(std::string_view field) {
  if (field.size() != hex_width ||
      field.find_first_not_of("0123456789abcdef") != field.npos)
    throw std::invalid_argument("expected 16 lowercase hex digits");
  std::uint64_t bits;
  const auto result =
      std::from_chars(field.data(), field.data() + field.size(), bits, 16);
  if (result.ec != std::errc{})
    throw std::invalid_argument("invalid binary64 encoding");
  double value;
  std::memcpy(&value, &bits, sizeof(value));
  if (!std::isfinite(value))
    throw std::invalid_argument("nonfinite input");
  return value;
}

std::string_view take_field(std::string_view &line) {
  const auto tab = line.find('\t');
  if (tab == line.npos)
    throw std::invalid_argument("missing field");
  const auto field = line.substr(0, tab);
  line.remove_prefix(tab + 1);
  return field;
}

void pressure_row(std::string_view id, std::string_view payload) {
  const double temperature = decode(take_field(payload));
  const double density = decode(take_field(payload));
  epcsaft::Parameters parameters;
  parameters.ideal_gas = true;
  parameters.molar_mass_kg_per_mol = {decode(payload)};
  parameters.charge_number = {0};
  const epcsaft::HelmholtzModel model(parameters);
  const auto pressure = model.state_pressure(temperature, density, {1.0});

  std::cout << "ROW\t" << id << "\tpressure\t0\t-\tPa\t";
  if (pressure && std::isfinite(*pressure)) {
    std::uint64_t bits;
    std::memcpy(&bits, &*pressure, sizeof(bits));
    std::cout << "available\t" << std::hex << std::setfill('0')
              << std::setw(hex_width) << bits << std::dec << "\t-\n";
  } else {
    std::cout << "unavailable\t-\t"
              << (pressure ? "nonfinite_pressure" : "pressure_unavailable")
              << '\n';
  }
  std::cout << "CASE_END\t" << id << "\t1\n";
}

void batch() {
  std::string line;
  if (!std::getline(std::cin, line) || line != "EPCSAFT_ORACLE_V1\tREQUEST")
    throw std::invalid_argument("expected Protocol v1 request header");
  std::cout << "EPCSAFT_ORACLE_V1\tRESPONSE\tepcsaft-cpp\n";
  std::unordered_set<std::string> ids;
  while (std::getline(std::cin, line)) {
    if (std::cin.eof())
      throw std::invalid_argument("unterminated request line");
    std::string_view fields(line);
    const auto record = take_field(fields);
    if (record == "END") {
      if (fields != std::to_string(ids.size()))
        throw std::invalid_argument("incorrect END case count");
      if (std::cin.peek() != std::char_traits<char>::eof() || std::cin.bad())
        throw std::invalid_argument("expected EOF after END");
      std::cout << "END\t" << ids.size() << '\t' << ids.size() << '\n';
      return;
    }
    if (record != "CASE")
      throw std::invalid_argument("expected CASE or END");
    const auto id = take_field(fields);
    constexpr auto allowed =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789._:-";
    if (id.empty() || id.find_first_not_of(allowed) != id.npos)
      throw std::invalid_argument("invalid case ID");
    if (!ids.emplace(id).second)
      throw std::invalid_argument("duplicate case ID");
    if (take_field(fields) != "ideal_state_pressure")
      throw std::invalid_argument("unsupported operation");
    pressure_row(id, fields);
  }
  throw std::invalid_argument("missing END");
}
} // namespace

int main(int argc, char **argv) try {
  if (argc != 2 || std::string_view(argv[1]) != "--batch")
    throw std::invalid_argument("usage: rust_oracle --batch");
#ifdef _WIN32
  // Reject CRLF input and preserve literal LF framing on output.
  if (_setmode(_fileno(stdin), _O_BINARY) == -1 ||
      _setmode(_fileno(stdout), _O_BINARY) == -1)
    throw std::runtime_error("cannot set binary stream mode");
#endif
  batch();
  return 0;
} catch (const std::exception &error) {
  std::cerr << "rust_oracle: " << error.what() << '\n';
  return 2;
} catch (...) {
  std::cerr << "rust_oracle: unknown exception\n";
  return 2;
}
