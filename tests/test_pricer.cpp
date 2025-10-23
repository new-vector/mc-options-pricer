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

    CHECK(std::fabs(c_res.price - c_bs) < 3.5 * c_res.std_err + 0.02);
    CHECK(std::fabs(p_res.price - p_bs) < 3.5 * p_res.std_err + 0.02);

    // Put-call parity: C - P = S - K * exp(-rT)
    double lhs = c_res.price - p_res.price;
    double rhs = call.spot - call.strike * std::exp(-call.rate * call.maturity);
    CHECK(std::fabs(lhs - rhs) < 0.05);

    // Variance reduction check on Arithmetic Asian
    mc::OptionSpec asian{mc::OptionType::Call, mc::PayoffKind::AsianArithmetic, 100.0, 100.0, 0.05, 0.25, 1.0, 0.0};
    mc::SimConfig acfg;
    acfg.num_paths = 100000;
    acfg.num_steps = 64;
    acfg.seed = 77;
    acfg.antithetic = false;
    acfg.control_variate = false;
    auto plain = mc::price_mc(asian, acfg);

    acfg.antithetic = true;
    acfg.control_variate = true;
    auto vr = mc::price_mc(asian, acfg);
    CHECK(vr.std_err < plain.std_err * 0.25);
    CHECK(std::fabs(vr.price - plain.price) < 4.0 * plain.std_err);

    // Down-and-out barrier must be <= vanilla call
    mc::OptionSpec bar{mc::OptionType::Call, mc::PayoffKind::BarrierDownOut, 100.0, 100.0, 0.05, 0.20, 1.0, 85.0};
    auto b_res = mc::price_mc(bar, acfg);
    CHECK(b_res.price > 0.0 && b_res.price < c_bs);

    // CRN Greeks against Black-Scholes
    auto g_mc = mc::greeks_mc(call, cfg);
    auto g_bs = mc::bs_greeks(call);
    CHECK(std::fabs(g_mc.delta - g_bs.delta) < 0.01);
    CHECK(std::fabs(g_mc.gamma - g_bs.gamma) < 0.005);
    CHECK(std::fabs(g_mc.vega - g_bs.vega) < 0.5);

    // Multi-thread vs single-thread consistency
    cfg.num_threads = 1;
    auto s1 = mc::price_mc(call, cfg);
    cfg.num_threads = 4;
    auto s4 = mc::price_mc(call, cfg);
    CHECK(std::fabs(s1.price - s4.price) < 4.0 * (s1.std_err + s4.std_err));

    std::printf("all mc pricer tests passed\n");
    return 0;
}
