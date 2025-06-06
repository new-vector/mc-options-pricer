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
