#pragma once

#include <cmath>

#include "mc/types.hpp"

namespace mc {

inline double norm_cdf(double x) noexcept {
    return 0.5 * std::erfc(-x * 0.7071067811865475244);
}

inline double norm_pdf(double x) noexcept {
    constexpr double inv_sqrt_2pi = 0.39894228040143267794;
    return inv_sqrt_2pi * std::exp(-0.5 * x * x);
}

inline double bs_price(const OptionSpec& opt) noexcept {
    if (opt.maturity <= 0.0 || opt.vol <= 0.0) {
        double intrinsic = opt.type == OptionType::Call ? (opt.spot - opt.strike)
                                                        : (opt.strike - opt.spot);
        return intrinsic > 0.0 ? intrinsic : 0.0;
    }
    double sqrt_t = std::sqrt(opt.maturity);
    double d1 = (std::log(opt.spot / opt.strike) +
                 (opt.rate + 0.5 * opt.vol * opt.vol) * opt.maturity) /
                (opt.vol * sqrt_t);
    double d2 = d1 - opt.vol * sqrt_t;
    double disc = std::exp(-opt.rate * opt.maturity);
    if (opt.type == OptionType::Call) {
        return opt.spot * norm_cdf(d1) - opt.strike * disc * norm_cdf(d2);
    }
    return opt.strike * disc * norm_cdf(-d2) - opt.spot * norm_cdf(-d1);
}

inline Greeks bs_greeks(const OptionSpec& opt) noexcept {
    Greeks g{};
    if (opt.maturity <= 0.0 || opt.vol <= 0.0) return g;
    double sqrt_t = std::sqrt(opt.maturity);
    double d1 = (std::log(opt.spot / opt.strike) +
                 (opt.rate + 0.5 * opt.vol * opt.vol) * opt.maturity) /
                (opt.vol * sqrt_t);
    double pdf = norm_pdf(d1);
    g.delta = opt.type == OptionType::Call ? norm_cdf(d1) : (norm_cdf(d1) - 1.0);
    g.gamma = pdf / (opt.spot * opt.vol * sqrt_t);
    g.vega = opt.spot * pdf * sqrt_t;
    return g;
}

// Closed-form discrete-monitoring geometric Asian option price, used as a control variate.
inline double geom_asian_price(const OptionSpec& opt, int steps) noexcept {
    if (steps <= 0 || opt.maturity <= 0.0) return bs_price(opt);
    double n = static_cast<double>(steps);
    double dt = opt.maturity / n;
    double mu_g = (opt.rate - 0.5 * opt.vol * opt.vol) * dt * (n + 1.0) * 0.5;
    double var_g = opt.vol * opt.vol * dt * (n + 1.0) * (2.0 * n + 1.0) / (6.0 * n);
    double sig_g = std::sqrt(var_g);
    double d1 = (std::log(opt.spot / opt.strike) + mu_g + var_g) / sig_g;
    double d2 = d1 - sig_g;
    double disc = std::exp(-opt.rate * opt.maturity);
    double fwd_g = opt.spot * std::exp(mu_g + 0.5 * var_g);
    if (opt.type == OptionType::Call) {
        return disc * (fwd_g * norm_cdf(d1) - opt.strike * norm_cdf(d2));
    }
    return disc * (opt.strike * norm_cdf(-d2) - fwd_g * norm_cdf(-d1));
}

}  // namespace mc
