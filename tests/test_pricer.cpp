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

