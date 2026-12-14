#pragma once

#include "core/numerical_policy.hpp"
#include "core/parameters.hpp"
#include "core/scalar.hpp"

#include <cmath>
#include <utility>
#include <vector>

namespace epcsaft {

// EqID: charge_form_factor_recurrence
// Horner coefficients for sinc(t) and 1-sinc(t)^2. Keep the conditional
// live on replay, including a finite denominator on the inactive branch.
template <class S> std::pair<S, S> charge_link_response(const S &t) {
    using std::sin;
    const S square = t * t;
    const S cutoff = S(policy::CHARGE_FORM_FACTOR_SERIES_SWITCH.value);
    const S limit = cutoff * cutoff;
    const S denominator = scalar_select_less(square, limit, S(1), t);
    const S h = sin(t) / denominator;
    const S v = (S(1) - h) * (S(1) + h);
    const S z = scalar_select_less(square, limit, square, S(0));
    S a(0), d(0);
    for (int r = 10; r > 0; --r) {
        const double n = 2 * r;
        a = -z * (S(1) + a) / (n * (n + 1));
        d = z * (S(1) - d) * 4.0 / ((n + 1) * (n + 2));
    }
    return {scalar_select_less(square, limit, S(1) + a, h), scalar_select_less(square, limit, d, v)};
}

// EqID: charge_form_factor_recurrence
// EqID: neutral_charge_form_factor_curvature
template <class S> S chain_form_factor(const ChargeGraph::Chain &chain, const S &k, std::size_t *steps = nullptr) {
    const auto weight = [&](const ChargeGraph::Center &center) -> S {
        if (!center.gaussian_width) return S(center.numerator);
        const S t = k * *center.gaussian_width;
        return center.numerator * scalar_exp(S(-0.5) * t * t);
    };
    S amplitude = weight(chain.centers.front()), variance(0);
    for (std::size_t j = 0; j < chain.links.size(); ++j) {
        const auto [h, v] = charge_link_response(S(k * chain.links[j].length));
        variance += v * amplitude * amplitude;
        amplitude = weight(chain.centers[j + 1]) + h * amplitude;
        if (steps) ++*steps;
    }
    amplitude /= chain.denominator;
    return amplitude * amplitude + variance / (chain.denominator * chain.denominator);
}

template <class Fixed> struct ChargedContact {
    Fixed distance, weight;
};

// EqID: charged_bond_cavity_ratio
template <class Fixed>
std::vector<ChargedContact<Fixed>> charged_contacts(const FixedParameters &p, const std::vector<Fixed> &x,
                                                    const std::vector<Fixed> &diameter) {
    std::vector<ChargedContact<Fixed>> contacts;
    if (!p.charged_chain()) return contacts;
    for (const auto &chain : p.charge_graph->chains) {
        for (std::size_t j = 0; j < chain.links.size(); ++j) {
            const auto &bond = chain.links[j].charged_bond;
            if (!bond) continue;
            const double a = chain.centers[j].numerator / chain.denominator;
            const double b = chain.centers[j + 1].numerator / chain.denominator;
            contacts.push_back(
                {(diameter[bond->first] + diameter[bond->second]) * 0.5, x[chain.component] * (bond->count * a * b)});
        }
    }
    return contacts;
}

// EqID: charged_hard_chain_correction
template <class S, class Fixed>
S charged_bond_energy(const std::vector<ChargedContact<Fixed>> &contacts, const S &bjerrum, const S &inverse_length,
                      bool msa) {
    S energy(0);
    for (const auto &[distance, weight] : contacts) {
        const S u = inverse_length * distance;
        const S one = S(1) + u;
        const S departure = msa ? (u / one) * ((S(2) + u) / one) : -scalar_expm1(S(-u));
        energy -= weight * (bjerrum / distance) * departure;
    }
    return energy;
}

} // namespace epcsaft
