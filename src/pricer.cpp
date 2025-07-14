#include "mc/pricer.hpp"

#include <chrono>
#include <cmath>
#include <stdexcept>
#include <thread>
#include <vector>

#include "mc/black_scholes.hpp"
#include "mc/rng.hpp"

namespace mc {

namespace {

struct ThreadStats {
    uint64_t samples = 0;
    double sum_y = 0.0;
    double sum_y2 = 0.0;
    double sum_c = 0.0;
    double sum_c2 = 0.0;
    double sum_yc = 0.0;
};

inline double calc_payoff(OptionType type, double s, double strike) noexcept {
    double diff = type == OptionType::Call ? (s - strike) : (strike - s);
    return diff > 0.0 ? diff : 0.0;
}

void run_european(const OptionSpec& opt, const SimConfig& cfg, uint64_t paths,
                  uint64_t seed, ThreadStats& st) {
    Xoshiro256Plus rng(seed);
    double drift = (opt.rate - 0.5 * opt.vol * opt.vol) * opt.maturity;
    double sig_sqt = opt.vol * std::sqrt(opt.maturity);
    double disc = std::exp(-opt.rate * opt.maturity);

    for (uint64_t i = 0; i < paths; ) {
