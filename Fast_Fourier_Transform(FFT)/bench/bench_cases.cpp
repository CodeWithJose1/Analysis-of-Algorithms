// bench_cases.cpp - Presentation II, step 2: best, average and worst case.
//
// The FFT is data-oblivious: its sequence of operations depends only on N.
// These experiments test that claim and its limits:
//   E6  time vs the CONTENT of the input (same N): random, zeros, constant,
//       impulse, tone, sparse, subnormal, one NaN, one infinity
//   E7  memory: peak and total heap bytes of each algorithm, measured exactly
//       by replacing the global operator new/delete in this program
//   E8  time vs the VALUE of N for arbitrary N (Bluestein): where in an
//       octave [2^k, 2^(k+1)] are the best, average and worst cases?
//
// Usage: ./bench_cases [--quick] [outdir]
#include "fft.hpp"
#include "fft_plan.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <new>
#include <random>
#include <string>
#include <vector>

#if defined(__x86_64__) || defined(__i386__)
#include <pmmintrin.h>
#include <xmmintrin.h>
#define HAVE_FTZ 1
#else
#define HAVE_FTZ 0
#endif

// ---------------------------------------------------------------------------
// Counting allocator: every new/delete in this program goes through here.
// A 16-byte header stores the size, so delete knows how much is released.
// ---------------------------------------------------------------------------
namespace mem {
std::size_t current = 0, peak = 0, total = 0;
}
// GCC cannot see that operator delete receives exactly the pointer returned by
// operator new (16 bytes past the malloc'ed block), so it reports false
// -Warray-bounds / -Wmismatched-new-delete warnings for this allocator only.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Warray-bounds"
#pragma GCC diagnostic ignored "-Wmismatched-new-delete"
void* operator new(std::size_t n) {
    void* p = std::malloc(n + 16);
    if (!p) throw std::bad_alloc();
    *static_cast<std::size_t*>(p) = n;
    mem::current += n;
    mem::total += n;
    if (mem::current > mem::peak) mem::peak = mem::current;
    return static_cast<char*>(p) + 16;
}
void operator delete(void* p) noexcept {
    if (!p) return;
    char* base = static_cast<char*>(p) - 16;
    mem::current -= *reinterpret_cast<std::size_t*>(base);
    std::free(base);
}
void* operator new[](std::size_t n) { return operator new(n); }
void operator delete[](void* p) noexcept { operator delete(p); }
void operator delete(void* p, std::size_t) noexcept { operator delete(p); }
void operator delete[](void* p, std::size_t) noexcept { operator delete(p); }
#pragma GCC diagnostic pop

using fft::cd;
using fft::Signal;
using Clock = std::chrono::steady_clock;

namespace {
constexpr double PI = 3.14159265358979323846;
volatile double g_sink = 0.0;
double seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }

struct Cfg { int outer = 7; double min_sample = 0.05; bool quick = false; };

template <class F>
double median_time(F f, const Cfg& c) {
    int inner = 1;
    for (;;) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) f();
        if (seconds(Clock::now() - t0) >= c.min_sample || inner >= (1 << 24)) break;
        inner *= 2;
    }
    std::vector<double> s;
    for (int r = 0; r < c.outer; ++r) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) f();
        s.push_back(seconds(Clock::now() - t0) / inner);
    }
    std::sort(s.begin(), s.end());
    return s[s.size() / 2];
}

// ---- E6 inputs: same N, different content ----
const char* INPUTS[] = {"gaussian", "zeros", "constant", "impulse", "tone",
                        "sparse", "subnormal", "one_nan", "one_inf"};

Signal make_input(const std::string& kind, std::size_t n, std::mt19937& rng) {
    std::normal_distribution<double> nd(0.0, 1.0);
    Signal x(n, cd(0.0, 0.0));
    if (kind == "gaussian" || kind == "one_nan" || kind == "one_inf")
        for (auto& v : x) v = cd(nd(rng), nd(rng));
    else if (kind == "constant")
        for (auto& v : x) v = cd(1.0, 0.0);
    else if (kind == "impulse")
        x[0] = cd(1.0, 0.0);
    else if (kind == "tone")  // a single frequency (bin 5)
        for (std::size_t j = 0; j < n; ++j) x[j] = std::polar(1.0, 2.0 * PI * 5.0 * j / n);
    else if (kind == "sparse") {  // 1% non-zero samples
        std::uniform_int_distribution<std::size_t> pos(0, n - 1);
        for (std::size_t j = 0; j < std::max<std::size_t>(1, n / 100); ++j) x[pos(rng)] = cd(nd(rng), nd(rng));
    } else if (kind == "subnormal")  // |x| ~ 1e-318: below the smallest normal double (2.2e-308)
        for (auto& v : x) v = cd(nd(rng) * 1e-318, nd(rng) * 1e-318);
    if (kind == "one_nan") x[n / 2] = cd(std::numeric_limits<double>::quiet_NaN(), 0.0);
    if (kind == "one_inf") x[n / 2] = cd(std::numeric_limits<double>::infinity(), 0.0);
    return x;
}

void set_ftz(bool on) {
#if HAVE_FTZ
    _MM_SET_FLUSH_ZERO_MODE(on ? _MM_FLUSH_ZERO_ON : _MM_FLUSH_ZERO_OFF);
    _MM_SET_DENORMALS_ZERO_MODE(on ? _MM_DENORMALS_ZERO_ON : _MM_DENORMALS_ZERO_OFF);
#else
    (void)on;
#endif
}

void experiment_inputs(const Cfg& c, const std::string& dir) {
    FILE* f = std::fopen((dir + "/cases_input.csv").c_str(), "w");
    std::fprintf(f, "method,input,N,median_s\n");
    std::mt19937 rng(77);
    const std::vector<int> exps = c.quick ? std::vector<int>{10, 14} : std::vector<int>{10, 14, 18};
    for (int e : exps) {
        const std::size_t n = std::size_t{1} << e;
        const fft::FftPlan plan(n);
        const fft::RealFftPlan rplan(n);
        for (const char* kind : INPUTS) {
            const Signal x = make_input(kind, n, rng);
            std::vector<double> xr(n);
            for (std::size_t j = 0; j < n; ++j) xr[j] = x[j].real();
            Signal buf(n);
            auto row = [&](const char* m, double t) {
                std::fprintf(f, "%s,%s,%zu,%.9e\n", m, kind, n, t);
                std::fflush(f);
                std::fprintf(stderr, "  %-18s %-10s N=%-7zu %.3e s\n", m, kind, n, t);
            };
            if (e == 10)
                row("naive_dft", median_time([&] { g_sink = g_sink + fft::dft_naive(x)[1].real(); }, c));
            row("pI_table", median_time([&] {
                g_sink = g_sink + fft::fft_iterative(x, fft::Twiddle::Table)[1].real(); }, c));
            row("plan_radix4", median_time([&] {
                buf = x; plan.forward_radix4(buf); g_sink = g_sink + buf[1].real(); }, c));
            row("real_radix4", median_time([&] { g_sink = g_sink + rplan.forward(xr)[1].real(); }, c));
#if HAVE_FTZ
            // Mitigation for subnormals: flush-to-zero / denormals-are-zero.
            set_ftz(true);
            row("plan_radix4_ftz", median_time([&] {
                buf = x; plan.forward_radix4(buf); g_sink = g_sink + buf[1].real(); }, c));
            set_ftz(false);
#endif
        }
    }
    std::fclose(f);
}

// ---- E7 memory ----
struct Mem { std::size_t peak, total; };
template <class F>
Mem measure_mem(F f) {
    const std::size_t base = mem::current, total0 = mem::total;
    mem::peak = base;
    f();
    return {mem::peak - base, mem::total - total0};
}

void experiment_memory(const Cfg& c, const std::string& dir) {
    FILE* f = std::fopen((dir + "/cases_memory.csv").c_str(), "w");
    std::fprintf(f, "method,N,input_bytes,peak_extra_bytes,total_alloc_bytes\n");
    std::mt19937 rng(78);
    const int max_e = c.quick ? 14 : 20;
    for (int e = 4; e <= max_e; ++e) {
        const std::size_t n = std::size_t{1} << e;
        const Signal x = make_input("gaussian", n, rng);
        std::vector<double> xr(n);
        for (std::size_t j = 0; j < n; ++j) xr[j] = x[j].real();
        const std::size_t in_bytes = n * sizeof(cd);
        auto row = [&](const char* m, std::size_t nn, const Mem& r) {
            std::fprintf(f, "%s,%zu,%zu,%zu,%zu\n", m, nn, nn * sizeof(cd), r.peak, r.total);
        };
        if (e <= 13) row("naive_dft", n, measure_mem([&] { g_sink = g_sink + fft::dft_naive(x)[0].real(); }));
        row("fft_recursive", n, measure_mem([&] { g_sink = g_sink + fft::fft_recursive(x)[0].real(); }));
        Signal a = x;  // in-place transforms: measure only what they allocate themselves
        row("pI_table_inplace", n, measure_mem([&] { fft::fft_iterative_inplace(a, fft::Twiddle::Table); }));
        a = x;
        row("pI_recurrence_inplace", n, measure_mem([&] { fft::fft_iterative_inplace(a, fft::Twiddle::Recurrence); }));
        fft::FftPlan* plan = nullptr;
        row("plan_build", n, measure_mem([&] { plan = new fft::FftPlan(n); }));
        a = x;
        row("plan_radix4_inplace", n, measure_mem([&] { plan->forward_radix4(a); }));
        delete plan;
        const fft::RealFftPlan rplan(n);
        row("real_radix4", n, measure_mem([&] { g_sink = g_sink + rplan.forward(xr)[0].real(); }));
        // Bluestein at the worst position of the octave: N = 2^e + 1.
        const Signal xb = make_input("gaussian", n + 1, rng);
        row("bluestein", n + 1, measure_mem([&] { g_sink = g_sink + fft::bluestein(xb)[0].real(); }));
        (void)in_bytes;
    }
    std::fclose(f);
}

// ---- E8 Bluestein: cost as a function of the position of N in its octave ----
void experiment_octave(const Cfg& c, const std::string& dir) {
    FILE* f = std::fopen((dir + "/cases_octave.csv").c_str(), "w");
    std::fprintf(f, "N,median_s,is_pow2\n");
    std::mt19937 rng(79);
    const std::size_t lo = c.quick ? 4096 : 16384, hi = 2 * lo;
    const int steps = c.quick ? 16 : 64;
    std::vector<std::size_t> ns;
    for (int i = 0; i <= steps; ++i) ns.push_back(lo + (hi - lo) * i / steps);
    ns.push_back(lo + 1);
    ns.push_back(hi - 1);
    ns.push_back(lo / 2);
    ns.push_back(2 * hi);
    std::sort(ns.begin(), ns.end());
    ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
    Cfg cc = c;
    cc.outer = c.quick ? 3 : 5;
    for (std::size_t n : ns) {
        const Signal x = make_input("gaussian", n, rng);
        const double t = median_time([&] { g_sink = g_sink + fft::fft_any(x)[0].real(); }, cc);
        std::fprintf(f, "%zu,%.9e,%d\n", n, t, fft::is_power_of_two(n) ? 1 : 0);
        std::fflush(f);
        std::fprintf(stderr, "  octave N=%-7zu %.3e s\n", n, t);
    }
    std::fclose(f);
}
}  // namespace

int main(int argc, char** argv) {
    Cfg c;
    std::string dir = "results";
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--quick") { c.quick = true; c.outer = 3; c.min_sample = 0.01; }
        else dir = a;
    }
    std::fprintf(stderr, "E6: time vs input content\n");
    experiment_inputs(c, dir);
    std::fprintf(stderr, "E7: memory\n");
    experiment_memory(c, dir);
    std::fprintf(stderr, "E8: Bluestein position in the octave\n");
    experiment_octave(c, dir);
    std::fprintf(stderr, "Done (sink=%g, FTZ %s)\n", double(g_sink), HAVE_FTZ ? "tested" : "not available");
    return 0;
}
