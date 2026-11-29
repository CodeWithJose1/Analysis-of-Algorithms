// bench_bigint.cpp - Presentation II, step 4a: large-integer multiplication.
//
//   E9   time vs number of digits: schoolbook O(n^2), Karatsuba O(n^1.585), FFT O(n log n)
//   E10  exactness limit of FFT convolution in double precision, for several bases
//   E11  real task: N! by a product tree, with Karatsuba and with the FFT
//
// Writes results/bigint_timing.csv, results/bigint_exactness.csv, results/factorial.csv,
// and data/bigmul_case_*.txt, data/factorial_*.txt for scripts/verify_bigint.py.
// Usage: ./bench_bigint [--quick] [results_dir] [data_dir]
#include "bigint.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <vector>

using namespace bigint;
using Clock = std::chrono::steady_clock;

namespace {
double seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }
volatile std::size_t g_sink = 0;

double median_time(const std::function<void()>& f, int outer, double min_sample) {
    int inner = 1;
    for (;;) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) f();
        if (seconds(Clock::now() - t0) >= min_sample || inner >= (1 << 20)) break;
        inner *= 2;
    }
    std::vector<double> s;
    for (int r = 0; r < outer; ++r) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) f();
        s.push_back(seconds(Clock::now() - t0) / inner);
    }
    std::sort(s.begin(), s.end());
    return s[s.size() / 2];
}

std::string random_digits(std::size_t n, std::mt19937& rng) {
    std::uniform_int_distribution<int> d(0, 9), first(1, 9);
    std::string s(1, char('0' + first(rng)));
    for (std::size_t i = 1; i < n; ++i) s += char('0' + d(rng));
    return s;
}

// Product tree lo * (lo+1) * ... * hi: balanced operand sizes, which is what
// makes fast multiplication pay off.
Limbs product(std::uint64_t lo, std::uint64_t hi, Limbs (*mul)(const Limbs&, const Limbs&)) {
    if (hi - lo < 8) {
        Limbs r = from_u64(lo);
        for (std::uint64_t v = lo + 1; v <= hi; ++v) r = mul_schoolbook(r, from_u64(v));
        return r;
    }
    const std::uint64_t mid = lo + (hi - lo) / 2;
    return mul(product(lo, mid, mul), product(mid + 1, hi, mul));
}
// Exact verification of a convolution without recomputing it: evaluate the
// polynomials at random points r modulo the prime p = 2^31 - 1 and check
// c(r) == a(r) * b(r) (mod p). A wrong c passes one test with probability
// <= deg/p (Schwartz-Zippel); four independent points make that < 1e-10.
// Products of two residues fit in 64 bits, so this is standard C++. Cost O(n).
constexpr std::uint64_t P31 = (std::uint64_t{1} << 31) - 1;
std::uint64_t eval_mod(const std::vector<std::uint64_t>& coef, std::uint64_t r) {
    std::uint64_t acc = 0;  // Horner
    for (std::size_t i = coef.size(); i-- > 0;) acc = (acc * r + coef[i] % P31) % P31;
    return acc;
}
bool convolution_is_exact(const std::vector<double>& a, const std::vector<double>& b,
                          const std::vector<double>& c, std::mt19937_64& rng) {
    std::vector<std::uint64_t> ia(a.begin(), a.end()), ib(b.begin(), b.end()), ic(c.size());
    for (std::size_t i = 0; i < c.size(); ++i) ic[i] = static_cast<std::uint64_t>(std::llround(c[i] < 0 ? 0 : c[i]));
    for (int t = 0; t < 4; ++t) {
        const std::uint64_t r = rng() % P31;
        if (eval_mod(ic, r) != eval_mod(ia, r) * eval_mod(ib, r) % P31) return false;
    }
    return true;
}

Limbs mul_fft_plain(const Limbs& a, const Limbs& b) { return mul_fft(a, b); }
// Hybrid, as real libraries do: the fastest method for each operand size.
// Thresholds follow the crossovers measured in E9 (schoolbook below ~100
// digits = 32 limbs, Karatsuba only up to ~300 digits = 100 limbs, then FFT).
Limbs mul_auto(const Limbs& a, const Limbs& b) {
    const std::size_t n = std::min(a.size(), b.size());
    if (n < 32) return mul_schoolbook(a, b);
    if (n < 100) return mul_karatsuba(a, b);
    return mul_fft(a, b);
}
}  // namespace

int main(int argc, char** argv) {
    bool quick = false;
    std::vector<std::string> pos;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--quick") quick = true; else pos.push_back(a);
    }
    const std::string dir = pos.size() > 0 ? pos[0] : "results";
    const std::string data = pos.size() > 1 ? pos[1] : "data";
    const int outer = quick ? 3 : 5;
    const double min_sample = quick ? 0.01 : 0.05;
    std::mt19937 rng(31);

    // ---------------- E9: time vs digits ----------------
    std::fprintf(stderr, "E9: multiplication time vs digits\n");
    FILE* ft = std::fopen((dir + "/bigint_timing.csv").c_str(), "w");
    std::fprintf(ft, "method,digits,median_s\n");
    const double max_digits = quick ? 3e5 : 3e6;
    for (double dd = 100; dd <= max_digits * 1.001; dd *= std::sqrt(10.0)) {
        const std::size_t d = static_cast<std::size_t>(std::llround(dd));
        const Limbs a = from_string(random_digits(d, rng)), b = from_string(random_digits(d, rng));
        auto row = [&](const char* m, double t) {
            std::fprintf(ft, "%s,%zu,%.9e\n", m, d, t);
            std::fflush(ft);
            std::fprintf(stderr, "  %-11s digits=%-9zu %.3e s\n", m, d, t);
        };
        if (d <= (quick ? 30000u : 100000u))
            row("schoolbook", median_time([&] { g_sink = g_sink + mul_schoolbook(a, b).size(); }, outer, min_sample));
        if (d <= (quick ? 300000u : 1000000u))
            row("karatsuba", median_time([&] { g_sink = g_sink + mul_karatsuba(a, b).size(); }, outer, min_sample));
        row("fft", median_time([&] { g_sink = g_sink + mul_fft(a, b).size(); }, outer, min_sample));
    }
    std::fclose(ft);

    // Cases for the independent check in Python.
    for (std::size_t d : {1000u, 100000u}) {
        const std::string sa = random_digits(d, rng), sb = random_digits(d, rng);
        FILE* f = std::fopen((data + "/bigmul_case_" + std::to_string(d) + ".txt").c_str(), "w");
        std::fprintf(f, "%s\n%s\n%s\n", sa.c_str(), sb.c_str(),
                     to_string(mul_fft(from_string(sa), from_string(sb))).c_str());
        std::fclose(f);
    }

    // ---------------- E10: exactness limit ----------------
    // Convolution of n random integers in [0, B): exact only if every computed
    // coefficient is within 0.5 of an integer. The coefficients reach n (B-1)^2.
    std::fprintf(stderr, "E10: exactness of FFT convolution in double precision\n");
    FILE* fe = std::fopen((dir + "/bigint_exactness.csv").c_str(), "w");
    std::fprintf(fe, "base,n,max_round_error,max_coefficient,exact\n");
    std::mt19937_64 rng64(97);
    const int max_e = quick ? 18 : 20;  // plans are cached: 2^22 would need > 1 GB of RAM
    for (double base : {1e2, 1e3, 1e4, 1e5, 1e6}) {
        std::uniform_int_distribution<long long> u(0, static_cast<long long>(base) - 1);
        for (int e = 6; e <= max_e; e += 2) {
            const std::size_t n = std::size_t{1} << e;
            std::vector<double> a(n), b(n);
            for (std::size_t i = 0; i < n; ++i) { a[i] = double(u(rng)); b[i] = double(u(rng)); }
            const std::vector<double> c = convolve_fft(a, b);
            double worst = 0, cmax = 0;
            for (double v : c) { worst = std::max(worst, std::fabs(v - std::nearbyint(v))); cmax = std::max(cmax, v); }
            const bool exact = convolution_is_exact(a, b, c, rng64);
            std::fprintf(fe, "%.0f,%zu,%.6e,%.6e,%d\n", base, n, worst, cmax, exact ? 1 : 0);
            std::fflush(fe);
            std::fprintf(stderr, "  base=%-8.0f n=%-8zu max rounding error %.2e  %s\n", base, n, worst,
                         exact ? "exact" : "WRONG RESULT");
        }
    }
    std::fclose(fe);

    // ---------------- E11: N! ----------------
    std::fprintf(stderr, "E11: factorials by product tree\n");
    FILE* ff = std::fopen((dir + "/factorial.csv").c_str(), "w");
    std::fprintf(ff, "N,digits,method,seconds\n");
    const std::vector<std::uint64_t> Ns = quick ? std::vector<std::uint64_t>{1000, 10000, 30000}
                                                : std::vector<std::uint64_t>{1000, 10000, 100000, 300000};
    for (std::uint64_t N : Ns) {
        Limbs result;
        for (auto [name, mul] : {std::pair{"schoolbook", &mul_schoolbook}, std::pair{"karatsuba", &mul_karatsuba},
                                 std::pair{"fft", &mul_fft_plain}, std::pair{"hybrid", &mul_auto}}) {
            if (std::string(name) == "schoolbook" && N > (quick ? 10000u : 100000u)) continue;
            const auto t0 = Clock::now();
            const Limbs r = product(1, N, mul);
            const double t = seconds(Clock::now() - t0);
            if (!result.empty() && r != result) std::fprintf(stderr, "  MISMATCH for %s\n", name);
            result = r;
            const std::string s = to_string(r);
            std::fprintf(ff, "%llu,%zu,%s,%.6f\n", (unsigned long long)N, s.size(), name, t);
            std::fflush(ff);
            std::fprintf(stderr, "  %llu! (%zu digits) %-10s %.3f s\n", (unsigned long long)N, s.size(), name, t);
        }
        FILE* f = std::fopen((data + "/factorial_" + std::to_string(N) + ".txt").c_str(), "w");
        std::fprintf(f, "%s\n", to_string(result).c_str());
        std::fclose(f);
    }
    std::fclose(ff);
    std::fprintf(stderr, "Done (sink=%zu)\n", std::size_t(g_sink));
    return 0;
}
