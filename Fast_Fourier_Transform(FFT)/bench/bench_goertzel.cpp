// bench_goertzel.cpp - when is Goertzel cheaper than the FFT?
// Goertzel computes ONE frequency in O(N); K frequencies cost O(K N).
// The real FFT computes ALL N/2 + 1 bins in O(N log N). The crossover K*
// should grow like log N. Times one analysis window (already windowed).
//   results/goertzel_vs_fft.csv: N, method, K, seconds per window
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "dtmf.hpp"
#include "fft_plan.hpp"

using Clock = std::chrono::steady_clock;
volatile double g_sink = 0;

template <class F>
double median_time(F f, int outer, double min_sample) {
    int inner = 1;
    for (;;) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) f();
        if (std::chrono::duration<double>(Clock::now() - t0).count() >= min_sample || inner >= (1 << 24)) break;
        inner *= 2;
    }
    std::vector<double> s;
    for (int r = 0; r < outer; ++r) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) f();
        s.push_back(std::chrono::duration<double>(Clock::now() - t0).count() / inner);
    }
    std::sort(s.begin(), s.end());
    return s[s.size() / 2];
}

int main(int argc, char** argv) {
    const bool quick = argc > 1 && std::string(argv[1]) == "--quick";
    const std::string dir = argc > 1 && !quick ? argv[1] : (argc > 2 ? argv[2] : "results");
    const int outer = quick ? 3 : 7;
    const double min_sample = quick ? 0.01 : 0.05;
    FILE* f = std::fopen((dir + "/goertzel_vs_fft.csv").c_str(), "w");
    std::fprintf(f, "N,method,K,seconds\n");
    std::mt19937 rng(5);
    std::normal_distribution<double> nd(0, 1);
    const double fs = 8000;
    for (std::size_t n : {256u, 1024u, 4096u, 16384u}) {
        std::vector<double> x(n);
        for (auto& v : x) v = nd(rng);
        const fft::RealFftPlan plan(n);
        const double t_fft = median_time([&] { g_sink = g_sink + plan.forward(x)[n / 8].real(); }, outer, min_sample);
        std::fprintf(f, "%zu,fft,0,%.9e\n", n, t_fft);
        for (int k : {1, 2, 4, 8, 16, 32, 64, 128}) {
            const double t = median_time([&] {
                double acc = 0;
                for (int j = 0; j < k; ++j) acc += dtmf::goertzel_power(x.data(), n, 100.0 + 25.0 * j, fs);
                g_sink = g_sink + acc;
            }, outer, min_sample);
            std::fprintf(f, "%zu,goertzel,%d,%.9e\n", n, k, t);
            std::vector<double> freqs(k), out(k);
            for (int j = 0; j < k; ++j) freqs[j] = 100.0 + 25.0 * j;
            const double ti = median_time([&] {
                dtmf::goertzel_powers(x.data(), n, freqs.data(), std::size_t(k), fs, out.data());
                g_sink = g_sink + out[0];
            }, outer, min_sample);
            std::fprintf(f, "%zu,goertzel_interleaved,%d,%.9e\n", n, k, ti);
            std::fflush(f);
        }
        std::fprintf(stderr, "  N=%-6zu real FFT %.3e s per window\n", n, t_fft);
    }
    std::fclose(f);
    return 0;
}
