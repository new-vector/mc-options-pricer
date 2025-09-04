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
    std::printf("European Call (1M paths): MC=%.5f (SE=%.5f) BS=%.5f time=%.2f ms\n",
                res.price, res.std_err, bs, res.elapsed_ms);

    auto g_mc = mc::greeks_mc(euro, cfg);
    auto g_bs = mc::bs_greeks(euro);
    std::printf("Greeks MC: delta=%.4f gamma=%.5f vega=%.4f | BS: delta=%.4f gamma=%.5f vega=%.4f\n",
                g_mc.delta, g_mc.gamma, g_mc.vega, g_bs.delta, g_bs.gamma, g_bs.vega);

    mc::OptionSpec asian{mc::OptionType::Call, mc::PayoffKind::AsianArithmetic, 100.0, 100.0, 0.05, 0.25, 1.0, 0.0};
    mc::SimConfig acfg;
    acfg.num_paths = 200000;
    acfg.num_steps = 252;

    acfg.antithetic = false;
    acfg.control_variate = false;
    auto a_plain = mc::price_mc(asian, acfg);

    acfg.antithetic = true;
    acfg.control_variate = true;
    auto a_vr = mc::price_mc(asian, acfg);
    std::printf("Asian Call plain: %.5f (SE=%.5f) | AV+CV: %.5f (SE=%.5f, %.1fx lower SE)\n",
                a_plain.price, a_plain.std_err, a_vr.price, a_vr.std_err,
                a_plain.std_err / a_vr.std_err);

    mc::OptionSpec barrier{mc::OptionType::Call, mc::PayoffKind::BarrierDownOut, 100.0, 100.0, 0.05, 0.20, 1.0, 85.0};
    auto b_res = mc::price_mc(barrier, acfg);
    std::printf("Down-and-Out Call (H=85): %.5f (SE=%.5f) time=%.2f ms\n",
                b_res.price, b_res.std_err, b_res.elapsed_ms);

    unsigned hw = std::thread::hardware_concurrency();
    acfg.num_threads = 1;
    auto t1 = mc::price_mc(asian, acfg).elapsed_ms;
    acfg.num_threads = hw > 0 ? static_cast<int>(hw) : 4;
    auto tn = mc::price_mc(asian, acfg).elapsed_ms;
    std::printf("Thread scaling (Asian 200k x 252): 1t=%.2f ms, %dt=%.2f ms (%.2fx)\n",
                t1, acfg.num_threads, tn, t1 / tn);
    return 0;
}
