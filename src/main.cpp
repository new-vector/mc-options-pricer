#include <cstdio>
#include <thread>

#include "mc/black_scholes.hpp"
#include "mc/pricer.hpp"

int main() {
    mc::OptionSpec euro{mc::OptionType::Call, mc::PayoffKind::European, 100.0, 105.0, 0.05, 0.20, 1.0, 0.0};
    mc::SimConfig cfg;
    cfg.num_paths = 1000000;
    cfg.antithetic = true;
    cfg.control_variate = true;

    auto res = mc::price_mc(euro, cfg);
    double bs = mc::bs_price(euro);
