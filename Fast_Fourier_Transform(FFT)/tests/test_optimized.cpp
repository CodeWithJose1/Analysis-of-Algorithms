// test_optimized.cpp - correctness of the Presentation II optimizations.
// Every optimized transform must give the same result as the definition.
#include "fft.hpp"
#include "fft_plan.hpp"

#include <cmath>
#include <cstdio>
#include <random>
#include <string>

using fft::cd;
using fft::Signal;

namespace {
int failures = 0, checks = 0;

double rel_error(const Signal& a, const Signal& b, std::size_t count) {
    double num = 0.0, den = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        num += std::norm(a[i] - b[i]);
        den += std::norm(b[i]);
    }
    return den == 0.0 ? std::sqrt(num) : std::sqrt(num / den);
}
double rel_error(const Signal& a, const Signal& b) { return rel_error(a, b, b.size()); }

void check(const std::string& name, double err, double tol = 1e-10) {
    const bool ok = err <= tol;
    ++checks;
    if (!ok) ++failures;
    std::printf("[%s] %-46s err = %.2e\n", ok ? "PASS" : "FAIL", name.c_str(), err);
}

Signal random_signal(std::size_t n, std::mt19937& rng) {
    std::normal_distribution<double> d(0.0, 1.0);
    Signal x(n);
    for (auto& v : x) v = cd(d(rng), d(rng));
    return x;
}
}  // namespace

int main() {
    std::mt19937 rng(11);

    std::puts("== 1. Plan radix-2 and radix-4 vs naive DFT (N = 2^0 .. 2^12) ==");
    for (std::size_t n = 1; n <= 4096; n <<= 1) {
        const Signal x = random_signal(n, rng);
        const Signal ref = fft::dft_naive(x);
        const fft::FftPlan plan(n);
        Signal a = x, b = x;
        plan.forward(a);
        plan.forward_radix4(b);
        check("plan radix-2 N=" + std::to_string(n), rel_error(a, ref));
        check("plan radix-4 N=" + std::to_string(n), rel_error(b, ref));
    }

    std::puts("\n== 2. Large N: radix-4 vs Presentation I iterative FFT ==");
    for (std::size_t n : {1u << 14, 1u << 17, 1u << 20}) {
        const Signal x = random_signal(n, rng);
        const fft::FftPlan plan(n);
        Signal b = x;
        plan.forward_radix4(b);
        check("radix-4 vs iterative N=" + std::to_string(n), rel_error(b, fft::fft_iterative(x)));
    }

    std::puts("\n== 3. Round trip with the plan: inverse(forward(x)) == x ==");
    for (std::size_t n : {2u, 8u, 512u, 1u << 15}) {
        const Signal x = random_signal(n, rng);
        const fft::FftPlan plan(n);
        Signal a = x;
        plan.forward_radix4(a);
        plan.inverse(a);
        check("round trip N=" + std::to_string(n), rel_error(a, x));
    }

    std::puts("\n== 4. Real-input FFT vs naive DFT (bins 0..N/2) ==");
    for (std::size_t n = 2; n <= 4096; n <<= 1) {
        std::normal_distribution<double> d(0.0, 1.0);
        std::vector<double> xr(n);
        Signal xc(n);
        for (std::size_t i = 0; i < n; ++i) { xr[i] = d(rng); xc[i] = cd(xr[i], 0.0); }
        const fft::RealFftPlan plan(n);
        const Signal X = plan.forward(xr);
        check("real FFT N=" + std::to_string(n), rel_error(X, fft::dft_naive(xc), n / 2 + 1));
    }

    std::puts("\n== 5. A plan is reusable: two different inputs, same plan ==");
    {
        const std::size_t n = 1024;
        const fft::FftPlan plan(n);
        const Signal x1 = random_signal(n, rng), x2 = random_signal(n, rng);
        Signal a1 = x1, a2 = x2;
        plan.forward_radix4(a1);
        plan.forward_radix4(a2);
        check("reuse: first input", rel_error(a1, fft::dft_naive(x1)));
        check("reuse: second input", rel_error(a2, fft::dft_naive(x2)));
    }

    std::printf("\n%s: %d checks, %d failure%s\n", failures ? "SOME TESTS FAILED" : "ALL TESTS PASSED",
                checks, failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
