#pragma once

#include "core/physical_constants.hpp"
#include "core/scalar.hpp"
#include "core/trace.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace CppAD { template <class Base> class AD; }

namespace epcsaft {

enum class MsaEvaluation { Initial, Residual, Slope, Energy };

template <typename Scalar>
Scalar msa_ion_volume(const Scalar& n, const Scalar& diameter) {
    return n * diameter * diameter * diameter;
}

// EqID: primitive_msa_auxiliaries
template<class S>
bool msa_positive_delta(const S& packing) {
    return packing < S(6.0 / PI);
}

template <typename Scalar>
struct MsaMoments final {
    Scalar denominator = Scalar(2.0 / PI), packing{}, coupling{}, q{}, q_gamma{}, h_moment{}, charge_square{}, energy{};
};

// The input sequence is the Bjerrum length followed by (number density, diameter, valence) for each ion.
// Only the contact denominator changes during screening iterations on one input chart.
template <typename Scalar>
class MsaIons {
    struct Ion {
        Scalar n, d, z, volume, charge_diameter, charge_square, inverse_contact;
    };
    std::vector<Ion> ions_;
    Scalar packing_{};
    Scalar charge_square_{};

public:
    explicit MsaIons(const std::vector<Scalar>& inputs) : ions_(inputs.size() / 3) {
        for (std::size_t i = 1; i < inputs.size(); i += 3) {
            const auto& n = inputs[i];
            const auto& d = inputs[i + 1];
            const auto& z = inputs[i + 2];
            auto& ion = ions_[i / 3];
            ion = {n, d, z, msa_ion_volume(n, d), n * z * d, n * z * z, {}};
            packing_ += ion.volume;
            charge_square_ += ion.charge_square;
        }
    }

    // EqIDs primitive_msa_auxiliaries, primitive_msa_screening, primitive_msa_helmholtz
    template <MsaEvaluation evaluation, bool ZeroScreening = false>
    MsaMoments<Scalar> moments(const Scalar& gamma) {
        MsaMoments<Scalar> m;
        m.packing = packing_;
        if constexpr (evaluation == MsaEvaluation::Initial) m.charge_square = charge_square_;
        for (auto& ion : ions_) {
            ion.inverse_contact = ZeroScreening ? Scalar(1.0) : Scalar(1.0) / (Scalar(1.0) + gamma * ion.d);
            m.denominator += ion.volume * ion.inverse_contact;
            m.coupling += ion.charge_diameter * ion.inverse_contact;
            if constexpr (evaluation == MsaEvaluation::Energy) m.energy += ion.charge_square * ion.inverse_contact;
        }
        m.denominator -= packing_ / Scalar(3.0);
        m.coupling /= m.denominator;
        if constexpr (evaluation == MsaEvaluation::Energy) {
            m.energy = gamma * m.energy + m.denominator * m.coupling * m.coupling;
        } else {
            Scalar moment{};
            for (const auto& ion : ions_) {
                const Scalar effective = (ion.z - m.coupling * ion.d * ion.d) * ion.inverse_contact;
                const Scalar q = ion.n * effective * effective;
                m.q += q;
                if constexpr (evaluation == MsaEvaluation::Slope) {
                    m.h_moment += ion.n * effective * ion.d * ion.d * ion.inverse_contact;
                    moment += q * ion.d * ion.inverse_contact;
                }
            }
            if constexpr (evaluation == MsaEvaluation::Slope)
                m.q_gamma = Scalar(2.0) * (m.h_moment * m.h_moment / m.denominator - moment);
        }
        return m;
    }
};

template <MsaEvaluation evaluation, typename Scalar>
MsaMoments<Scalar> msa_moments(const Scalar& gamma, const std::vector<Scalar>& inputs) {
    return MsaIons<Scalar>(inputs).template moments<evaluation>(gamma);
}

template <typename Scalar>
Scalar solve_msa_gamma(const std::vector<Scalar>& inputs, Scalar& slope) {
    core::Scope scope("msa_screening");
    if (!(inputs.front() > 0.0) || !all_finite(inputs))
        throw std::domain_error("MSA requires finite inputs and a positive Bjerrum length");
    for (std::size_t i = 1; i < inputs.size(); i += 3)
        if (inputs[i] < 0.0 || !(inputs[i + 1] > 0.0))
            throw std::domain_error("MSA requires nonnegative ion densities and positive contact diameters");
    MsaIons<Scalar> ions(inputs);
    const auto initial = ions.template moments<MsaEvaluation::Initial, true>(Scalar(0.0));
    if (!msa_positive_delta(initial.packing))
        throw std::domain_error("MSA ion packing requires positive Delta");
    const Scalar scale = scalar_sqrt(Scalar(PI) * inputs.front());
    Scalar lo = 0.0, hi = scale * scalar_sqrt(initial.q);
    if (!(hi > 0.0) || !wide_math::isfinite(hi))
        throw std::domain_error("MSA requires a finite positive screening bracket");
    Scalar gamma = std::min(hi, scale * scalar_sqrt(initial.charge_square));
    const auto maximum = static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value);
    const auto& target = policy::DENSITY_ROOT_RESIDUAL;
    double relative_residual = 0.0;
    std::size_t evaluations = 0;
    while (evaluations < maximum) {
        ++evaluations;
        const auto m = ions.template moments<MsaEvaluation::Slope>(gamma);
        const Scalar root_q = scalar_sqrt(m.q);
        slope = Scalar(1.0) - scale * m.q_gamma / (Scalar(2.0) * root_q);
        const Scalar residual = gamma - scale * root_q;
        relative_residual = static_cast<double>(wide_math::abs(residual) / gamma);
        if (relative_residual <= target.value || !std::isfinite(relative_residual) || evaluations == maximum) break;
        if (residual > 0.0) hi = gamma;
        else lo = gamma;
        const Scalar next = gamma - residual / slope;
        gamma = lo < next && next < hi ? next : lo + (hi - lo) / Scalar(2.0);
    }
    if (!scope.on() && relative_residual <= target.value) return gamma;
    core::Convergence record;
    record.stop = core::classify(relative_residual, target, std::nullopt, std::nullopt, evaluations == maximum);
    record.cause = "MSA screening";
    record.residual = relative_residual;
    record.iterations = evaluations - 1;
    record.evaluations = evaluations;
    record.criterion = std::make_shared<const policy::Tolerance>(target);
    scope.finish(record);
    if (record.stop != core::Stop::converged) throw core::ConvergenceFailure(record);
    return gamma;
}

template <typename Scalar>
Scalar solve_msa_gamma(const std::vector<Scalar>& inputs) {
    Scalar slope;
    return solve_msa_gamma(inputs, slope);
}

template <typename Scalar>
Scalar msa_gamma(const std::vector<Scalar>& inputs);
inline CppAD::AD<double> msa_gamma(const std::vector<CppAD::AD<double>>& inputs);

template <std::size_t N, typename Base>
void msa_gamma_coefficients(const std::vector<Taylor<N, Base>>& inputs, Taylor<N, Base>& gamma,
                           std::size_t first, std::size_t last) {
    std::vector<Base> central;
    central.reserve(inputs.size());
    for (const auto& input : inputs) central.push_back(input.c[0]);
    constexpr bool native = std::is_floating_point_v<Base> || std::is_same_v<Base, WiderScalar>;
    Base slope{};
    if (!first) {
        if constexpr (native) gamma.c[0] = solve_msa_gamma(central, slope);
        else gamma.c[0] = msa_gamma(central);
    }
    if (!last) return;
    if (first || !native) {
        const auto m = msa_moments<MsaEvaluation::Slope>(gamma.c[0], central);
        slope = Base(1.0) - scalar_sqrt(Base(PI) * central.front()) * m.q_gamma / (Base(2.0) * scalar_sqrt(m.q));
    }
    MsaIons<Taylor<N, Base>> ions(inputs);
    const auto scale = scalar_sqrt(Taylor<N, Base>(PI) * inputs.front());
    for (std::size_t k = std::max(std::size_t{1}, first); k <= last; ++k) {
        const auto m = ions.template moments<MsaEvaluation::Residual>(gamma);
        gamma.c[k] = -(gamma - scale * scalar_sqrt(m.q)).c[k] / slope;
    }
}

template <typename Scalar>
Scalar msa_gamma(const std::vector<Scalar>& inputs) {
    if constexpr (is_taylor<Scalar>) {
        Scalar gamma;
        constexpr auto gamma_order = std::tuple_size_v<decltype(gamma.c)> - 1;
        msa_gamma_coefficients(inputs, gamma, 0, gamma_order);
        return gamma;
    } else if constexpr (std::is_floating_point_v<Scalar> || std::is_same_v<Scalar, WiderScalar>) {
        return solve_msa_gamma(inputs);
    } else {
        throw std::logic_error("MSA screening requires the native Taylor or double CppAD scalar");
    }
}

template <typename Scalar>
// EqID: primitive_msa_helmholtz
Scalar msa_helmholtz_density(const Scalar& gamma, const std::vector<Scalar>& inputs, Scalar* coupling = nullptr) {
    const auto terms = msa_moments<MsaEvaluation::Energy>(gamma, inputs);
    if (coupling) *coupling = terms.coupling;
    return -inputs.front() * terms.energy + gamma * gamma * gamma / Scalar(3.0 * PI);
}

// EqIDs symmetric_bimsa_bond_density, symmetric_bimsa_screening
// The field varies at fixed ion densities, lambda = l_B z^2, common D and K = K^E g.
template<class S>
using BiMsaInputs = std::array<S, 5>;

template<class S>
S bimsa_contact_ratio(const S& u, const S& coupling) {
    const S h = S(1) + u;
    return scalar_exp(-coupling * u * (S(2) + u) / (h * h));
}

template<class S>
struct BiMsaField {
    S residual, slope, root, bonds, delta, discriminant, mobile, free_mean;
};

template<class S>
BiMsaField<S> bimsa_field(const S& u, const BiMsaInputs<S>& inputs) {
    const auto& [p, m, lambda, d, k] = inputs;
    const S c = (p + m) / S(2), h = S(1) + u, h3 = h*h*h;
    const S delta = k * bimsa_contact_ratio(u, lambda / d);
    const S imbalance = (p - m) * delta;
    const S w = scalar_sqrt(S(1) + S(4)*c*delta + imbalance*imbalance);
    const S bonds = S(2)*delta*p*m / (S(1) + S(2)*c*delta + w);
    // Rationalize c-q to retain the free population even for nearly complete pairing.
    const S free_mean = (S(2)*c + (p - m)*imbalance/S(2)) / (S(1) + w);
    const S mobile = c*u + free_mean;
    const S root = scalar_sqrt(S(2*PI)*lambda*d*d*mobile/h3);
    const S dq = -S(2)*lambda*bonds/(d*h3*w);
    return {u - root, S(1) - root/S(2)*((c - dq)/mobile - S(3)/h), root, bonds, delta, w, mobile, free_mean};
}

template<class S>
S bimsa_unpaired(const S& c, const S& lambda, const S& d) {
    const S kd = scalar_sqrt(S(8*PI)*lambda*c)*d;
    return kd/(S(1) + scalar_sqrt(S(1) + S(2)*kd));
}

template<class S>
S solve_bimsa(const BiMsaInputs<S>& inputs) {
    core::Scope scope("bimsa_screening");
    const auto& [p, m, lambda, d, k] = inputs;
    if (!all_finite(inputs) || p < 0 || m < 0 || !(p + m > 0 && lambda > 0 && d > 0 && k >= 0))
        throw core::FluidDomainError("invalid symmetric-bimsa field inputs");
    S lo = 0, hi = bimsa_unpaired((p+m)/S(2), lambda, d), u = hi;
    const auto& target = policy::DENSITY_ROOT_RESIDUAL;
    const auto maximum = static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value);
    core::Convergence record;
    while (true) {
        const auto field = bimsa_field(u, inputs);
        ++record.evaluations;
        record.residual = double(wide_math::abs(field.residual)/u);
        if (record.residual <= target.value || !std::isfinite(record.residual) || record.evaluations == maximum) {
            record.stop = core::classify(record.residual, target, {}, {}, record.evaluations == maximum);
            if (!wide_math::isfinite(field.slope)) record.stop = core::Stop::nonfinite;
            else if (!(field.slope > 0)) record.stop = core::Stop::singular;
            if (!scope.on() && record.stop == core::Stop::converged) return u;
            record.iterations = record.evaluations - 1;
            record.criterion = std::make_shared<const policy::Tolerance>(target);
            record.cause = "symmetric-bimsa screening";
            scope.probe("lower", double(lo));
            scope.probe("upper", double(hi));
            scope.probe("slope", double(field.slope));
            scope.finish(record);
            if (record.stop != core::Stop::converged) throw core::ConvergenceFailure(record);
            return u;
        }
        if (field.residual > 0) hi = u;
        else lo = u;
        const S next = u - field.residual/field.slope;
        u = lo < next && next < hi ? next : lo + (hi-lo)/S(2);
    }
}

template<class S>
S bimsa_root(const BiMsaInputs<S>& inputs);

template<std::size_t N, class Base>
void bimsa_coefficients(const BiMsaInputs<Taylor<N, Base>>& inputs, Taylor<N, Base>& u,
                        std::size_t first, std::size_t last) {
    BiMsaInputs<Base> center;
    for (std::size_t i = 0; i < center.size(); ++i) center[i] = inputs[i].c[0];
    if (!first) u.c[0] = bimsa_root(center);
    if (!last) return;
    const Base slope = bimsa_field(u.c[0], center).slope;
    for (std::size_t j = std::max(first, std::size_t{1}); j <= last; ++j) {
        u.c[j] = Base(0);
        u.c[j] = -bimsa_field(u, inputs).residual.c[j] / slope;
    }
}

template<class S>
S bimsa_root(const BiMsaInputs<S>& inputs) {
    if constexpr (is_taylor<S>) {
        S u;
        bimsa_coefficients(inputs, u, 0, u.c.size()-1);
        return u;
    } else if constexpr (std::is_floating_point_v<S> || std::is_same_v<S, WiderScalar>) {
        return solve_bimsa(inputs);
    } else throw std::logic_error("unsupported symmetric-bimsa scalar");
}

// EqID: symmetric_bimsa_helmholtz
// Add only the change of restricted screening to primitive MSA, retaining its transverse derivatives.
template<class S>
S bimsa_screening_change(const S& u, const BiMsaInputs<S>& inputs) {
    const auto& [p, m, lambda, d, k] = inputs;
    const S u0 = bimsa_unpaired((p+m)/S(2), lambda, d);
    // Factor the double zero at the stationary unpaired field.
    return (u-u0)*(u-u0)*(u + S(2)*u0 + (u*u + S(2)*u*u0 + S(3)*u0*u0))
        / (S(3*PI)*d*d*d*(S(1)+u));
}

}  // namespace epcsaft
