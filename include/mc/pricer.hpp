#pragma once

#include "mc/types.hpp"

namespace mc {

PriceResult price_mc(const OptionSpec& opt, const SimConfig& cfg);
Greeks greeks_mc(const OptionSpec& opt, const SimConfig& cfg);

}  // namespace mc
