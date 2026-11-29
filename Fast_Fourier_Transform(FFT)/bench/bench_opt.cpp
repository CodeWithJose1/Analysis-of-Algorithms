// bench_opt.cpp - Presentation II experiments: is the optimized FFT better?
//
//   <out>/opt_timing<tag>.csv   time vs N: Presentation I versions vs optimized versions
//   <out>/opt_plan<tag>.csv     cost of building a plan (paid once per N)
//   <out>/opt_error<tag>.csv    accuracy of the optimized versions
//
// Usage: ./bench_opt [--quick] [--tag NAME] [outdir]
// The same protocol as benchmark.cpp: samples >= min_sample seconds, median of
// `outer` samples, volatile sink, fixed seeds. Every complex transform is timed
// out-of-place (copy of the input + transform) exactly like Presentation I,
// so the comparison is fair.
#include "fft.hpp"
#include "fft_plan.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

using fft::cd;
using fft::Signal;
using Clock = std::chrono::steady_clock;

namespace {
struct Config {
    bool quick = false;
    int outer = 7;
    double min_sample = 0.05;
    int max_exp = 22;
    int fwd_err_max_exp = 13;
    int rt_err_max_exp = 22;
    int trials = 5;
};

volatile double g_sink = 0.0;
void consume(const Signal& y) { if (!y.empty()) g_sink = g_sink + y[y.size() / 2].real(); }
double seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }

struct Timing { double median_s, min_s; };

template <class F>
Timing time_it(F f, const Config& cfg) {
    int inner = 1;
    for (;;) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) consume(f());
        if (seconds(Clock::now() - t0) >= cfg.min_sample || inner >= (1 << 24)) break;
        inner *= 2;
    }
    std::vector<double> s;
    for (int r = 0; r < cfg.outer; ++r) {
        const auto t0 = Clock::now();
        for (int i = 0; i < inner; ++i) consume(f());
        s.push_back(seconds(Clock::now() - t0) / inner);
    }
    std::sort(s.begin(), s.end());
    return {s[s.size() / 2], s.front()};
}

FILE* open_csv(const std::string& path, const char* header) {
    FILE* f = std::fopen(path.c_str(), "w");
    if (!f) { std::perror(path.c_str()); std::exit(1); }
    std::fprintf(f, "%s\n", header);
    return f;
}

using cld = std::complex<long double>;
std::vector<cld> dft_reference(const Signal& x) {
    const std::size_t n = x.size();
    const long double PI_L = 3.141592653589793238462643383279502884L;
    std::vector<cld> w(n), X(n);
    for (std::size_t m = 0; m < n; ++m) w[m] = std::polar(1.0L, -2.0L * PI_L * m / n);
    for (std::size_t k = 0; k < n; ++k) {
        cld sum(0, 0);
        std::size_t idx = 0;
        for (std::size_t j = 0; j < n; ++j) {
            sum += cld(x[j]) * w[idx];
            idx += k;
            if (idx >= n) idx -= n;
        }
        X[k] = sum;
    }
    return X;
}
double rel_err_ref(const Signal& a, const std::vector<cld>& ref, std::size_t count) {
    long double num = 0, den = 0;
    for (std::size_t i = 0; i < count; ++i) {
        num += std::norm(cld(a[i]) - ref[i]);
        den += std::norm(ref[i]);
    }
    return static_cast<double>(std::sqrt(num / den));
}
double rel_err(const Signal& a, const Signal& b) {
    long double num = 0, den = 0;
    for (std::size_t i = 0; i < a.size(); ++i) { num += std::norm(a[i] - b[i]); den += std::norm(b[i]); }
    return static_cast<double>(std::sqrt(num / den));
}
}  // namespace

int main(int argc, char** argv) {
    Config cfg;
    std::string dir = "results", tag;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--quick") cfg.quick = true;
        else if (a == "--tag" && i + 1 < argc) tag = std::string("_") + argv[++i];
        else dir = a;
    }
    if (cfg.quick) {
        cfg.outer = 3; cfg.min_sample = 0.01; cfg.max_exp = 18;
        cfg.fwd_err_max_exp = 10; cfg.rt_err_max_exp = 16; cfg.trials = 3;
    }
    std::mt19937 rng(2027);
    std::normal_distribution<double> nd(0.0, 1.0);

    // ---------------- E4: time vs N ----------------
    std::fprintf(stderr, "E4: optimized transforms, time vs N\n");
    FILE* ft = open_csv(dir + "/opt_timing" + tag + ".csv", "method,N,median_s,min_s");
    FILE* fp = open_csv(dir + "/opt_plan" + tag + ".csv", "N,plan_radix4_s,plan_real_s");
    for (int e = 4; e <= cfg.max_exp; ++e) {
        const std::size_t n = std::size_t{1} << e;
        Signal x(n);
        std::vector<double> xr(n);
        for (std::size_t i = 0; i < n; ++i) { xr[i] = nd(rng); x[i] = cd(xr[i], nd(rng)); }

        auto row = [&](const char* m, const Timing& t) {
            std::fprintf(ft, "%s,%zu,%.9e,%.9e\n", m, n, t.median_s, t.min_s);
            std::fflush(ft);
            std::fprintf(stderr, "  %-16s N=%-8zu median=%.3e s\n", m, n, t.median_s);
        };

        // Presentation I versions (as submitted).
        row("pI_table", time_it([&] { return fft::fft_iterative(x, fft::Twiddle::Table); }, cfg));
        row("pI_recurrence", time_it([&] { return fft::fft_iterative(x, fft::Twiddle::Recurrence); }, cfg));

        // Planning cost (paid once), then the optimized transforms.
        const Timing tplan = time_it([&] { fft::FftPlan p(n); return Signal(1, cd(double(p.size()), 0)); }, cfg);
        const Timing treal = time_it([&] { fft::RealFftPlan p(n); return Signal(1, cd(double(p.size()), 0)); }, cfg);
        std::fprintf(fp, "%zu,%.9e,%.9e\n", n, tplan.median_s, treal.median_s);
        std::fflush(fp);

        const fft::FftPlan plan(n);
        const fft::RealFftPlan rplan(n);
        row("plan_radix2", time_it([&] { Signal a(x); plan.forward(a); return a; }, cfg));
        row("plan_radix4", time_it([&] { Signal a(x); plan.forward_radix4(a); return a; }, cfg));
        row("real_radix4", time_it([&] { return rplan.forward(xr); }, cfg));
    }
    std::fclose(ft);
    std::fclose(fp);

    // ---------------- E5: accuracy ----------------
    std::fprintf(stderr, "E5: accuracy of the optimized transforms\n");
    FILE* fe = open_csv(dir + "/opt_error" + tag + ".csv", "kind,method,N,mean_error,max_error");
    auto erow = [&](const char* kind, const char* m, std::size_t n, const std::vector<double>& v) {
        double mean = 0, mx = 0;
        for (double e : v) { mean += e; mx = std::max(mx, e); }
        std::fprintf(fe, "%s,%s,%zu,%.6e,%.6e\n", kind, m, n, mean / v.size(), mx);
        std::fflush(fe);
    };
    for (int e = 2; e <= cfg.fwd_err_max_exp; ++e) {
        const std::size_t n = std::size_t{1} << e;
        std::vector<double> r2, r4, rr;
        const fft::FftPlan plan(n);
        const fft::RealFftPlan rplan(n);
        for (int t = 0; t < cfg.trials; ++t) {
            Signal x(n);
            for (auto& v : x) v = cd(nd(rng), nd(rng));
            const auto ref = dft_reference(x);
            Signal a = x, b = x;
            plan.forward(a);
            plan.forward_radix4(b);
            r2.push_back(rel_err_ref(a, ref, n));
            r4.push_back(rel_err_ref(b, ref, n));
            std::vector<double> xr(n);
            Signal xc(n);
            for (std::size_t i = 0; i < n; ++i) { xr[i] = nd(rng); xc[i] = cd(xr[i], 0); }
            rr.push_back(rel_err_ref(rplan.forward(xr), dft_reference(xc), n / 2 + 1));
        }
        erow("forward", "plan_radix2", n, r2);
        erow("forward", "plan_radix4", n, r4);
        erow("forward", "real_radix4", n, rr);
    }
    for (int e = 4; e <= cfg.rt_err_max_exp; ++e) {
        const std::size_t n = std::size_t{1} << e;
        std::fprintf(stderr, "  round trip N=%zu\n", n);
        const fft::FftPlan plan(n);
        std::vector<double> rt;
        for (int t = 0; t < (e > 18 ? 2 : cfg.trials); ++t) {
            Signal x(n);
            for (auto& v : x) v = cd(nd(rng), nd(rng));
            Signal a = x;
            plan.forward_radix4(a);
            plan.inverse(a);
            rt.push_back(rel_err(a, x));
        }
        erow("roundtrip", "plan_radix4", n, rt);
    }
    std::fclose(fe);
    std::fprintf(stderr, "Done (sink=%g)\n", double(g_sink));
    return 0;
}
