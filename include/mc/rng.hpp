#pragma once

#include <cmath>
#include <cstdint>
#include <utility>

namespace mc {

struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}

    uint64_t next() noexcept {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
};

struct Xoshiro256Plus {
    uint64_t s[4];

    explicit Xoshiro256Plus(uint64_t seed) {
        SplitMix64 sm(seed);
        for (int i = 0; i < 4; ++i) s[i] = sm.next();
    }

    static inline uint64_t rotl(uint64_t x, int k) noexcept {
        return (x << k) | (x >> (64 - k));
    }

    uint64_t next_u64() noexcept {
        uint64_t res = s[0] + s[3];
        uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return res;
    }

    // Uniform in (0, 1) using top 53 bits.
    double uniform01() noexcept {
        uint64_t x = next_u64() >> 11;
        return (static_cast<double>(x) + 0.5) * (1.0 / 9007199254740992.0);
    }

    // Marsaglia polar avoids trig calls per pair.
    std::pair<double, double> normal_pair() noexcept {
        double u, v, r2;
        do {
            u = 2.0 * uniform01() - 1.0;
            v = 2.0 * uniform01() - 1.0;
            r2 = u * u + v * v;
        } while (r2 >= 1.0 || r2 == 0.0);
        double f = std::sqrt(-2.0 * std::log(r2) / r2);
        return {u * f, v * f};
    }
};

}  // namespace mc
