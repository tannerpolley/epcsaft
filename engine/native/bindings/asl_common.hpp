#pragma once

using epcsaft::HelmholtzModel;
using epcsaft::equilibrium::model_at;

thread_local std::string callback_error;

constexpr double invalid_value = std::numeric_limits<double>::quiet_NaN();
namespace eq = epcsaft::equilibrium;

enum class EquilibriumOrder { Value, First, Exact };

constexpr std::size_t packed_index(std::size_t i, std::size_t j) { return j * (j + 1) / 2 + i; }

template <class Live, class F>
void visit_partials(int n, bool gradient, bool hessian, Live live, F visit) {
    if (gradient)
        for (int i = 0; i < n; ++i)
            if (live(i)) visit(1, i, i, i);
    if (hessian)
        for (int j = 0; j < n; ++j)
            if (live(j))
                for (int i = 0; i <= j; ++i)
                    if (live(i)) visit(2, i, j, packed_index(i, j));
}

struct Derivatives {
    arglist* args;
    bool live(int i) const { return !args->dig || !args->dig[i]; }

    int order(EquilibriumOrder maximum) const {
        if (maximum == EquilibriumOrder::Exact && args->hes) return 2;
        return maximum != EquilibriumOrder::Value && args->derivs ? 1 : 0;
    }

    // ASL never reads entries incident to a constant argument.
    template <class F> void write(int order, F evaluate) const {
        if (!args) return;
        visit_partials(args->nr, order && args->derivs, order == 2 && args->hes, [&](int i) { return live(i); },
            [&](int degree, int i, int j, std::size_t entry) {
                (degree == 1 ? args->derivs : args->hes)[entry] = evaluate(degree, i, j, entry);
            });
    }

    void invalidate() const { write(2, [](int, int, int, std::size_t) { return invalid_value; }); }
};

template <class State> void remember_state(std::list<State>& states, State state, std::size_t capacity) {
    states.push_front(std::move(state));
    if (states.size() > capacity) states.pop_back();
}

[[noreturn]] void reject(const std::string& message) {
    throw std::invalid_argument(message);
}

std::string_view record_text(const char* raw) {
    const auto length = strnlen(raw, eq::asl_record_byte_limit + 1);
    if (length > eq::asl_record_byte_limit) reject("equilibrium record exceeds 4 MiB");
    return {raw, length};
}

bool parse_size(std::string_view text, std::size_t& value) {
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    return parsed.ec == std::errc{} && parsed.ptr == text.data() + text.size();
}

const char* string_argument(arglist* arguments, int position) {
    if (arguments == nullptr) reject("missing arguments");
    const int index = arguments->at[position];
    if (index >= 0) reject("invalid string argument map");
    const char* value = arguments->sa[-index - 1];
    if (value == nullptr) reject("missing string argument");
    return value;
}

// Real arguments first, then `strings` string arguments, in declaration order; returns the real count.
int argument_count(arglist* arguments, int strings, const char* message) {
    constexpr int maximum = 2 + 2 * epcsaft::equilibrium::asl_record_vector_limit;
    if (arguments == nullptr || arguments->nr < 1 || arguments->nr > maximum || arguments->n != arguments->nr + strings
        || arguments->at == nullptr || arguments->ra == nullptr || arguments->sa == nullptr)
        reject(message);
    const int n = arguments->nr;
    for (int i = 0; i < arguments->n; ++i)
        if (arguments->at[i] != (i < n ? i : n - 1 - i)) reject("invalid argument map");
    return n;
}

std::size_t selector(arglist* arguments, int position, std::size_t maximum) {
    std::size_t v = 0;
    if (!parse_size(string_argument(arguments, position), v) || v >= maximum)
        reject("invalid observable selector");
    return v;
}

// One context per distinct record content, prepared once and retained for the process lifetime.
template <class Context> struct Prepared final {
    std::mutex mutex;
    std::map<std::string, std::unique_ptr<Context>, std::less<>> contexts;
    template <class Prepare> Context& find(std::string_view record, const char* kind, Prepare prepare) {
        if (const auto found = contexts.find(record); found != contexts.end()) return *found->second;
        auto context = prepare();
        auto& result = *contexts.emplace(std::string(record), std::move(context)).first->second;
        std::fprintf(stderr, "epcsaft_%s prepared record %zu\n", kind, contexts.size());
        return result;
    }
};

using epcsaft::core::bitwise_equal;

// Record admission reconstructs native inputs; the Surface builder owns parameter rules.
class RecordReader final {
public:
    explicit RecordReader(std::string_view text) : text_(text) {
        if (text.size() > eq::asl_record_byte_limit) reject("equilibrium record exceeds 4 MiB");
    }
    // Bound atom allocation while reading untrusted serialized records.
    std::string next() {
        const auto colon = text_.find(':', position_);
        if (colon == std::string_view::npos) reject("missing netstring length");
        std::size_t length = 0;
        const auto size = text_.substr(position_, colon - position_);
        if (!parse_size(size, length) || (size.size() > 1 && size.front() == '0')
            || length > eq::asl_record_atom_limit || length >= text_.size() - colon - 1
            || text_[colon + 1 + length] != ',') reject("malformed netstring");
        position_ = colon + length + 2;
        return std::string(text_.substr(colon + 1, length));
    }
    void tag(const char* name) {
        if (next() != name) reject(std::string("unexpected record field: ") + name);
    }
    void text(std::string& value) { value = next(); }
    void number(double& value) {  // a hexadecimal float as the writer prints it
        const auto text = next();
        if (text.empty()) reject("missing record number");
        char* end = nullptr;
        errno = 0;
        value = std::strtod(text.c_str(), &end);
        if (std::any_of(text.begin(), text.end(), [](unsigned char c) { return std::isspace(c) != 0; })
            || end != text.c_str() + text.size() || errno == ERANGE || !std::isfinite(value))
            reject("invalid record number");
    }
    // Bound default component-index and count fields during record admission.
    template<class T> void whole(T& value, std::size_t maximum = 64) {
        const auto text = next();
        std::size_t result = 0;
        if (!parse_size(text, result) || result > maximum)
            reject("invalid record integer");
        value = static_cast<T>(result);
    }
    void count(std::size_t& n, std::size_t maximum) { whole(n, maximum); }
    bool present(const char* name, bool) {  // a named block the writer may omit
        const auto start = position_;
        if (next() == name) return true;
        position_ = start;
        return false;
    }
    void finish() const {
        if (position_ != text_.size()) reject("trailing equilibrium record data");
    }
private:
    std::string_view text_;
    std::size_t position_ = 0;
};

// A solver only sees an evaluation error; name the typed cause and the trial real arguments.
double report_failure(arglist* arguments, const char* callback, bool value_only = false) {
    std::fprintf(stderr, "%s failure: %s controls=", callback, callback_error.c_str());
    for (int i = 0; arguments != nullptr && arguments->ra != nullptr && i < arguments->nr; ++i)
        std::fprintf(stderr, "%s%.17g", i != 0 ? "," : "", arguments->ra[i]);
    std::fputc('\n', stderr);
    Derivatives{arguments}.invalidate();
    if (arguments != nullptr) {
        if (!value_only && arguments->hes != nullptr) callback_error.insert(0, "\"");
        else if (!value_only && arguments->derivs != nullptr) callback_error.insert(0, "'");
        arguments->Errmsg = callback_error.data();
    }
    return invalid_value;
}
