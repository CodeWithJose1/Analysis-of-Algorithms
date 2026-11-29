// real_flags.cpp - why does -O3 slow down the real-input FFT?
// Times the current RealFftPlan::forward ("v1") and a variant ("v2") whose
// separation loop has no conditionals (k = 0 and k = N/2 handled apart).
// Compiled with different flag sets by scripts/flag_bisect.sh.
#include "fft.hpp"
#include "fft_plan.hpp"

#include <algorithm>
#include <chrono>
#include <cstring>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

using fft::cd;
using fft::Signal;
using Clock = std::chrono::steady_clock;

namespace {
constexpr double PI = 3.14159265358979323846;
volatile double g_sink = 0.0;

// v3: robust version. Packing is a memcpy: the C++ standard guarantees that an
// array of std::complex<double> has the layout of an array of double pairs
// (re, im). The separation uses explicit real arithmetic: no std::complex
// multiplication, hence no slow-path call for infinities/NaN.
Signal real_forward_v3(const fft::FftPlan& half, const std::vector<cd>& w, const std::vector<double>& x) {
    const std::size_t h = x.size() / 2;
    Signal z(h);
    std::copy(x.begin(), x.end(), reinterpret_cast<double*>(z.data()));
    half.forward_radix4(z);
    Signal X(h + 1);
    X[0] = cd(z[0].real() + z[0].imag(), 0.0);
    X[h] = cd(z[0].real() - z[0].imag(), 0.0);
    const double* zd = reinterpret_cast<const double*>(z.data());
    for (std::size_t k = 1; k < h; ++k) {
        const double ar = zd[2 * k], ai = zd[2 * k + 1];                  // Z[k]
        const double br = zd[2 * (h - k)], bi = -zd[2 * (h - k) + 1];     // conj(Z[h-k])
        const double er = 0.5 * (ar + br), ei = 0.5 * (ai + bi);           // E[k]
        const double orr = 0.5 * (ai - bi), oi = -0.5 * (ar - br);         // O[k]
        const double wr = w[k].real(), wi = w[k].imag();
        X[k] = cd(er + wr * orr - wi * oi, ei + wr * oi + wi * orr);       // E + W O
    }
    return X;
}

// v2: same math as RealFftPlan::forward, extremes outside the loop.
Signal real_forward_v2(const fft::FftPlan& half, const std::vector<cd>& w, const std::vector<double>& x) {
    const std::size_t h = x.size() / 2;
    Signal z(h);
    for (std::size_t m = 0; m < h; ++m) z[m] = cd(x[2 * m], x[2 * m + 1]);
    half.forward_radix4(z);
    Signal X(h + 1);
    X[0] = cd(z[0].real() + z[0].imag(), 0.0);  // k = 0:   E = Re Z0, O = Im Z0, W = 1
    X[h] = cd(z[0].real() - z[0].imag(), 0.0);  // k = N/2: W = -1
    for (std::size_t k = 1; k < h; ++k) {
        const cd zk = z[k], zc = std::conj(z[h - k]);
        const cd e = 0.5 * (zk + zc);
        const cd o = cd(0.0, -0.5) * (zk - zc);
        X[k] = e + w[k] * o;
    }
    return X;
}

template <class F>
double median_us(F f) {
    int inner = 1;
    for (;;) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) g_sink = g_sink + f()[1].real();
        if (std::chrono::duration<double>(Clock::now() - t0).count() >= 0.02) break;
        inner *= 2;
    }
    std::vector<double> s;
    for (int r = 0; r < 5; ++r) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) g_sink = g_sink + f()[1].real();
        s.push_back(1e6 * std::chrono::duration<double>(Clock::now() - t0).count() / inner);
    }
    std::sort(s.begin(), s.end());
    return s[2];
}
}  // namespace

int main() {
    std::mt19937 rng(3);
    std::normal_distribution<double> d(0.0, 1.0);
    for (std::size_t n : {1024u, 16384u}) {
        std::vector<double> x(n);
        for (auto& v : x) v = d(rng);
        const fft::RealFftPlan plan(n);
        const fft::FftPlan half(n / 2);
        std::vector<cd> w(n / 2 + 1);
        for (std::size_t k = 0; k <= n / 2; ++k) w[k] = std::polar(1.0, -2.0 * PI * k / n);

        // v2 must give the same result as v1.
        const Signal a = plan.forward(x);
        for (const Signal& b : {real_forward_v2(half, w, x), real_forward_v3(half, w, x)}) {
            double num = 0, den = 0;
            for (std::size_t k = 0; k < a.size(); ++k) { num += std::norm(a[k] - b[k]); den += std::norm(a[k]); }
            if (std::sqrt(num / den) > 1e-14) { std::printf("MISMATCH\n"); return 1; }
        }
        std::printf(" %8.2f %8.2f %8.2f", median_us([&] { return plan.forward(x); }),
                    median_us([&] { return real_forward_v2(half, w, x); }),
                    median_us([&] { return real_forward_v3(half, w, x); }));
    }
    std::printf("\n");
    return 0;
}
