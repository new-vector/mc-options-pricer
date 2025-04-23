#pragma once

#include <cstdint>

namespace mc {

enum class OptionType { Call, Put };

enum class PayoffKind {
    European,
    AsianArithmetic,
    BarrierDownOut,
    BarrierUpOut,
};

struct OptionSpec {
    OptionType type = OptionType::Call;
    PayoffKind kind = PayoffKind::European;
    double spot = 100.0;
    double strike = 100.0;
    double rate = 0.05;
    double vol = 0.20;
    double maturity = 1.0;
    double barrier = 0.0;
};

struct SimConfig {
    uint64_t num_paths = 200000;
    int num_steps = 252;
    int num_threads = 0;  // 0 = hardware_concurrency
    uint64_t seed = 42;
    bool antithetic = true;
    bool control_variate = true;
};

struct PriceResult {
    double price = 0.0;
    double std_err = 0.0;
    double ci_low = 0.0;
    double ci_high = 0.0;
    double elapsed_ms = 0.0;
};

struct Greeks {
    double delta = 0.0;
    double gamma = 0.0;
    double vega = 0.0;
};

}  // namespace mc
