# mc-options-pricer

Multithreaded Monte Carlo option pricing engine in C++17 with variance reduction and common-random-numbers (CRN) Greeks.

## Features

- **Payoffs**: European Call/Put, discrete-monitored Arithmetic Asian, and Down-and-Out / Up-and-Out Barrier options
- **Fast PRNG**: Per-thread `Xoshiro256Plus` seeded via `SplitMix64` with Marsaglia polar normal sampling
- **Variance reduction**: Antithetic variates and optimal control variates (discounted terminal spot for European, closed-form Geometric Asian for Arithmetic Asian)
- **Greeks**: Central finite-difference Delta, Gamma, and Vega using Common Random Numbers (CRN)
- **Parallelism**: Lock-free `std::thread` path partitioning with per-thread sufficient-statistics reduction

## Build & Run

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
./build/mc_pricer
```
