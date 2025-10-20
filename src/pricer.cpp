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
        auto [z1, z2] = rng.normal_pair();
        if (cfg.antithetic) {
            double s_pos = opt.spot * std::exp(drift + sig_sqt * z1);
            double s_neg = opt.spot * std::exp(drift - sig_sqt * z1);
            double y = 0.5 * disc *
                       (calc_payoff(opt.type, s_pos, opt.strike) +
                        calc_payoff(opt.type, s_neg, opt.strike));
            double c = 0.5 * disc * (s_pos + s_neg);
            st.samples += 1;
            st.sum_y += y;
            st.sum_y2 += y * y;
            st.sum_c += c;
            st.sum_c2 += c * c;
            st.sum_yc += y * c;
            ++i;
            if (i < paths) {
                double s_p2 = opt.spot * std::exp(drift + sig_sqt * z2);
                double s_n2 = opt.spot * std::exp(drift - sig_sqt * z2);
                double y2 = 0.5 * disc *
                            (calc_payoff(opt.type, s_p2, opt.strike) +
                             calc_payoff(opt.type, s_n2, opt.strike));
                double c2 = 0.5 * disc * (s_p2 + s_n2);
                st.samples += 1;
                st.sum_y += y2;
                st.sum_y2 += y2 * y2;
                st.sum_c += c2;
                st.sum_c2 += c2 * c2;
                st.sum_yc += y2 * c2;
                ++i;
            }
        } else {
            double z[2] = {z1, z2};
            for (int k = 0; k < 2 && i < paths; ++k, ++i) {
                double s = opt.spot * std::exp(drift + sig_sqt * z[k]);
                double y = disc * calc_payoff(opt.type, s, opt.strike);
                double c = disc * s;
                st.samples += 1;
                st.sum_y += y;
                st.sum_y2 += y * y;
                st.sum_c += c;
                st.sum_c2 += c * c;
                st.sum_yc += y * c;
            }
        }
    }
}

void run_path_dependent(const OptionSpec& opt, const SimConfig& cfg, uint64_t paths,
                        uint64_t seed, ThreadStats& st) {
    Xoshiro256Plus rng(seed);
    int steps = cfg.num_steps > 0 ? cfg.num_steps : 1;
    double dt = opt.maturity / static_cast<double>(steps);
    double drift = (opt.rate - 0.5 * opt.vol * opt.vol) * dt;
    double sig_sqdt = opt.vol * std::sqrt(dt);
    double disc = std::exp(-opt.rate * opt.maturity);
    double inv_steps = 1.0 / static_cast<double>(steps);

    for (uint64_t i = 0; i < paths; ++i) {
        double s_pos = opt.spot;
        double s_neg = opt.spot;
        double sum_pos = 0.0;
        double sum_neg = 0.0;
        double log_pos = 0.0;
        double log_neg = 0.0;
        bool alive_pos = true;
        bool alive_neg = true;

        for (int step = 0; step < steps; ) {
            auto [z1, z2] = rng.normal_pair();
            double zs[2] = {z1, z2};
            for (int k = 0; k < 2 && step < steps; ++k, ++step) {
                double z = zs[k];
                s_pos *= std::exp(drift + sig_sqdt * z);
                if (opt.kind == PayoffKind::AsianArithmetic) {
                    sum_pos += s_pos;
                    log_pos += std::log(s_pos);
                } else if (opt.kind == PayoffKind::BarrierDownOut && s_pos <= opt.barrier) {
                    alive_pos = false;
                } else if (opt.kind == PayoffKind::BarrierUpOut && s_pos >= opt.barrier) {
                    alive_pos = false;
                }

                if (cfg.antithetic) {
                    s_neg *= std::exp(drift - sig_sqdt * z);
                    if (opt.kind == PayoffKind::AsianArithmetic) {
                        sum_neg += s_neg;
                        log_neg += std::log(s_neg);
                    } else if (opt.kind == PayoffKind::BarrierDownOut && s_neg <= opt.barrier) {
                        alive_neg = false;
                    } else if (opt.kind == PayoffKind::BarrierUpOut && s_neg >= opt.barrier) {
                        alive_neg = false;
                    }
                }
            }
        }

        double y = 0.0;
        double c = 0.0;
        if (opt.kind == PayoffKind::AsianArithmetic) {
            double avg_pos = sum_pos * inv_steps;
            double pay_pos = calc_payoff(opt.type, avg_pos, opt.strike);
            double g_pos = std::exp(log_pos * inv_steps);
            double cg_pos = calc_payoff(opt.type, g_pos, opt.strike);
            if (cfg.antithetic) {
                double avg_neg = sum_neg * inv_steps;
                double pay_neg = calc_payoff(opt.type, avg_neg, opt.strike);
                double g_neg = std::exp(log_neg * inv_steps);
                double cg_neg = calc_payoff(opt.type, g_neg, opt.strike);
                y = 0.5 * disc * (pay_pos + pay_neg);
                c = 0.5 * disc * (cg_pos + cg_neg);
            } else {
                y = disc * pay_pos;
                c = disc * cg_pos;
            }
        } else {
            double pay_pos = alive_pos ? calc_payoff(opt.type, s_pos, opt.strike) : 0.0;
            if (cfg.antithetic) {
                double pay_neg = alive_neg ? calc_payoff(opt.type, s_neg, opt.strike) : 0.0;
                y = 0.5 * disc * (pay_pos + pay_neg);
            } else {
                y = disc * pay_pos;
            }
        }

        st.samples += 1;
        st.sum_y += y;
        st.sum_y2 += y * y;
        st.sum_c += c;
        st.sum_c2 += c * c;
        st.sum_yc += y * c;
    }
}

}  // namespace

PriceResult price_mc(const OptionSpec& opt, const SimConfig& cfg) {
    if (opt.spot <= 0.0 || opt.strike <= 0.0 || opt.vol < 0.0 || opt.maturity < 0.0) {
        throw std::invalid_argument("invalid option parameters");
    }
    if (cfg.num_paths == 0) {
        throw std::invalid_argument("num_paths must be > 0");
    }

    auto t0 = std::chrono::steady_clock::now();

    int nthreads = cfg.num_threads;
    if (nthreads <= 0) {
        unsigned hw = std::thread::hardware_concurrency();
        nthreads = hw > 0 ? static_cast<int>(hw) : 4;
    }
    uint64_t total_units = cfg.antithetic ? ((cfg.num_paths + 1) / 2) : cfg.num_paths;
    if (static_cast<uint64_t>(nthreads) > total_units) {
        nthreads = static_cast<int>(total_units);
    }

    std::vector<ThreadStats> stats(nthreads);
    std::vector<std::thread> workers;
    workers.reserve(nthreads);

    uint64_t base = total_units / static_cast<uint64_t>(nthreads);
    uint64_t rem = total_units % static_cast<uint64_t>(nthreads);

    for (int tid = 0; tid < nthreads; ++tid) {
        uint64_t count = base + (static_cast<uint64_t>(tid) < rem ? 1 : 0);
        uint64_t tseed = cfg.seed + static_cast<uint64_t>(tid + 1) * 0x9e3779b97f4a7c15ULL;
        workers.emplace_back([&, tid, count, tseed] {
            if (opt.kind == PayoffKind::European) {
                run_european(opt, cfg, count, tseed, stats[tid]);
            } else {
                run_path_dependent(opt, cfg, count, tseed, stats[tid]);
            }
        });
    }
    for (auto& w : workers) w.join();

    ThreadStats tot{};
    for (const auto& s : stats) {
        tot.samples += s.samples;
        tot.sum_y += s.sum_y;
        tot.sum_y2 += s.sum_y2;
        tot.sum_c += s.sum_c;
        tot.sum_c2 += s.sum_c2;
        tot.sum_yc += s.sum_yc;
    }

    double n = static_cast<double>(tot.samples);
    double mean_y = tot.sum_y / n;
    double var_y = (tot.sum_y2 - n * mean_y * mean_y) / (n > 1.0 ? n - 1.0 : 1.0);
    if (var_y < 0.0) var_y = 0.0;

    double price = mean_y;
    double var = var_y;

    bool use_cv = cfg.control_variate &&
                  (opt.kind == PayoffKind::European || opt.kind == PayoffKind::AsianArithmetic);
    if (use_cv && tot.samples > 1) {
        double mean_c = tot.sum_c / n;
        double var_c = (tot.sum_c2 - n * mean_c * mean_c) / (n - 1.0);
        if (var_c > 1e-18) {
            double cov_yc = (tot.sum_yc - n * mean_y * mean_c) / (n - 1.0);
            double beta = cov_yc / var_c;
            double exp_c = opt.kind == PayoffKind::European
                               ? opt.spot
                               : geom_asian_price(opt, cfg.num_steps > 0 ? cfg.num_steps : 1);
            price = mean_y - beta * (mean_c - exp_c);
            var = var_y + beta * beta * var_c - 2.0 * beta * cov_yc;
            if (var < 0.0) var = 0.0;
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    double se = std::sqrt(var / n);

    PriceResult res;
    res.price = price;
    res.std_err = se;
    res.ci_low = price - 1.96 * se;
    res.ci_high = price + 1.96 * se;
    res.elapsed_ms = ms;
    return res;
}

Greeks greeks_mc(const OptionSpec& opt, const SimConfig& cfg) {
    // Common random numbers across bumped spots/vols keep finite-difference noise low.
    double ds = opt.spot * 0.01;
    double dv = 0.01;

    OptionSpec s_up = opt;
    s_up.spot += ds;
    OptionSpec s_dn = opt;
    s_dn.spot -= ds;

    double p0 = price_mc(opt, cfg).price;
    double p_up = price_mc(s_up, cfg).price;
    double p_dn = price_mc(s_dn, cfg).price;

    OptionSpec v_up = opt;
    v_up.vol += dv;
    OptionSpec v_dn = opt;
    v_dn.vol = opt.vol > dv ? (opt.vol - dv) : 1e-4;
    double dv_span = v_up.vol - v_dn.vol;

    double pv_up = price_mc(v_up, cfg).price;
    double pv_dn = price_mc(v_dn, cfg).price;

    Greeks g;
    g.delta = (p_up - p_dn) / (2.0 * ds);
    g.gamma = (p_up - 2.0 * p0 + p_dn) / (ds * ds);
    g.vega = (pv_up - pv_dn) / dv_span;
    return g;
}

}  // namespace mc
