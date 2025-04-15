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
