#include <cmath>
#include <cstdio>

#include "mc/black_scholes.hpp"
#include "mc/pricer.hpp"

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::fprintf(stderr, "FAIL: %s (%s:%d)\n", #cond, __FILE__, __LINE__); \
            return 1;                                                          \
        }                                                                      \
    } while (0)

int main() {
    mc::OptionSpec call{mc::OptionType::Call, mc::PayoffKind::European, 100.0, 100.0, 0.05, 0.20, 1.0, 0.0};
    mc::OptionSpec put = call;
    put.type = mc::OptionType::Put;

    mc::SimConfig cfg;
    cfg.num_paths = 500000;
    cfg.seed = 123;
    cfg.antithetic = true;
    cfg.control_variate = true;

    auto c_res = mc::price_mc(call, cfg);
    auto p_res = mc::price_mc(put, cfg);
    double c_bs = mc::bs_price(call);
    double p_bs = mc::bs_price(put);

