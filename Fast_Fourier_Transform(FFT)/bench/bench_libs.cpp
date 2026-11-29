// bench_libs.cpp - Presentation II, step 3: how far are we from the state of the art?
// Compares our best transforms with FFTW 3 under the same protocol.
//
//   <out>/libs_timing.csv   time vs N (ours, FFTW_ESTIMATE, FFTW_MEASURE, real r2c)
//   <out>/libs_plan.csv     planning time: ours vs FFTW_ESTIMATE vs FFTW_MEASURE
//   <out>/libs_error.csv    accuracy: FFTW vs ours (forward error, round trip)
//
// Every transform is timed as "copy the input into the work buffer + execute",
// the same protocol as Presentation I, all single-threaded.
// Build: needs FFTW 3 (Fedora: sudo dnf install fftw-devel), see `make bench-libs`.
#include <fftw3.h>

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
volatile double g_sink = 0.0;
double seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }
struct Cfg { int outer = 7; double min_sample = 0.05; int max_exp = 22; int err_exp = 13; bool quick = false; };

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

template <class F>
double once(F f) {
    const auto t0 = Clock::now();
    f();
    return seconds(Clock::now() - t0);
}

// fftw_complex is double[2], layout-compatible with std::complex<double>.
void load(fftw_complex* dst, const Signal& x) {
    std::copy(reinterpret_cast<const double*>(x.data()),
              reinterpret_cast<const double*>(x.data()) + 2 * x.size(), &dst[0][0]);
}

using cld = std::complex<long double>;
std::vector<cld> dft_reference(const Signal& x) {
    const std::size_t n = x.size();
    const long double PI_L = 3.141592653589793238462643383279502884L;
    std::vector<cld> w(n), X(n);
    for (std::size_t m = 0; m < n; ++m) w[m] = std::polar(1.0L, -2.0L * PI_L * m / n);
    for (std::size_t k = 0; k < n; ++k) {
        cld s(0, 0);
        std::size_t idx = 0;
        for (std::size_t j = 0; j < n; ++j) { s += cld(x[j]) * w[idx]; idx += k; if (idx >= n) idx -= n; }
        X[k] = s;
    }
    return X;
}
template <class Get>
double err_vs(const std::vector<cld>& ref, Get get) {
    long double num = 0, den = 0;
    for (std::size_t i = 0; i < ref.size(); ++i) { num += std::norm(cld(get(i)) - ref[i]); den += std::norm(ref[i]); }
    return double(std::sqrt(num / den));
}
}  // namespace

int main(int argc, char** argv) {
    Cfg c;
    std::string dir = "results";
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--quick") { c.quick = true; c.outer = 3; c.min_sample = 0.01; c.max_exp = 18; c.err_exp = 10; }
        else dir = a;
    }
    std::fprintf(stderr, "Comparing with %s\n", fftw_version);
    FILE* ft = std::fopen((dir + "/libs_timing.csv").c_str(), "w");
    FILE* fp = std::fopen((dir + "/libs_plan.csv").c_str(), "w");
    std::fprintf(ft, "method,N,median_s\n");
    std::fprintf(fp, "N,ours_s,fftw_estimate_s,fftw_measure_s,fftw_r2c_measure_s\n");
    {
        FILE* fv = std::fopen((dir + "/fftw_version.txt").c_str(), "w");
        std::fprintf(fv, "%s\n", fftw_version);
        std::fclose(fv);
    }
    std::mt19937 rng(2028);
    std::normal_distribution<double> nd(0.0, 1.0);

    for (int e = 4; e <= c.max_exp; ++e) {
        const std::size_t n = std::size_t{1} << e;
        const int ni = static_cast<int>(n);
        Signal x(n);
        std::vector<double> xr(n);
        for (std::size_t j = 0; j < n; ++j) { xr[j] = nd(rng); x[j] = cd(xr[j], nd(rng)); }

        fftw_complex* in = fftw_alloc_complex(n);
        fftw_complex* out = fftw_alloc_complex(n);
        double* rin = fftw_alloc_real(n);
        fftw_complex* rout = fftw_alloc_complex(n / 2 + 1);

        // Planning (cold: forget accumulated wisdom first). MEASURE overwrites
        // the arrays while it experiments, so inputs are loaded afterwards.
        fftw_forget_wisdom();
        fftw_plan p_est = nullptr, p_meas = nullptr, p_r2c = nullptr;
        const double t_est = once([&] { p_est = fftw_plan_dft_1d(ni, in, out, FFTW_FORWARD, FFTW_ESTIMATE); });
        fftw_forget_wisdom();
        const double t_meas = once([&] { p_meas = fftw_plan_dft_1d(ni, in, out, FFTW_FORWARD, FFTW_MEASURE); });
        const double t_r2c = once([&] { p_r2c = fftw_plan_dft_r2c_1d(ni, rin, rout, FFTW_MEASURE); });
        const double t_ours = median_time([&] { fft::FftPlan pl(n); g_sink = g_sink + double(pl.size()); }, c);
        std::fprintf(fp, "%zu,%.9e,%.9e,%.9e,%.9e\n", n, t_ours, t_est, t_meas, t_r2c);
        std::fflush(fp);

        const fft::FftPlan plan(n);
        const fft::RealFftPlan rplan(n);
        Signal buf(n);
        auto row = [&](const char* m, double t) {
            std::fprintf(ft, "%s,%zu,%.9e\n", m, n, t);
            std::fflush(ft);
            std::fprintf(stderr, "  %-18s N=%-8zu %.3e s\n", m, n, t);
        };
        row("pI_table", median_time([&] { g_sink = g_sink + fft::fft_iterative(x)[1].real(); }, c));
        row("ours_radix4", median_time([&] { buf = x; plan.forward_radix4(buf); g_sink = g_sink + buf[1].real(); }, c));
        row("fftw_estimate", median_time([&] { load(in, x); fftw_execute(p_est); g_sink = g_sink + out[1][0]; }, c));
        row("fftw_measure", median_time([&] { load(in, x); fftw_execute(p_meas); g_sink = g_sink + out[1][0]; }, c));
        row("ours_real", median_time([&] { g_sink = g_sink + rplan.forward(xr)[1].real(); }, c));
        row("fftw_r2c_measure", median_time([&] {
            std::copy(xr.begin(), xr.end(), rin); fftw_execute(p_r2c); g_sink = g_sink + rout[1][0]; }, c));

        fftw_destroy_plan(p_est);
        fftw_destroy_plan(p_meas);
        fftw_destroy_plan(p_r2c);
        fftw_free(in); fftw_free(out); fftw_free(rin); fftw_free(rout);
    }
    std::fclose(ft);
    std::fclose(fp);

    // Accuracy: forward error vs long double reference, and round trip.
    FILE* fe = std::fopen((dir + "/libs_error.csv").c_str(), "w");
    std::fprintf(fe, "kind,method,N,error\n");
    for (int e = 2; e <= c.max_exp; ++e) {
        const std::size_t n = std::size_t{1} << e;
        const int ni = static_cast<int>(n);
        Signal x(n);
        for (auto& v : x) v = cd(nd(rng), nd(rng));
        fftw_complex* a = fftw_alloc_complex(n);
        fftw_complex* b = fftw_alloc_complex(n);
        fftw_plan pf = fftw_plan_dft_1d(ni, a, b, FFTW_FORWARD, FFTW_ESTIMATE);
        fftw_plan pb = fftw_plan_dft_1d(ni, b, a, FFTW_BACKWARD, FFTW_ESTIMATE);
        load(a, x);
        fftw_execute(pf);
        const fft::FftPlan plan(n);
        Signal ours = x;
        plan.forward_radix4(ours);
        if (e <= c.err_exp) {
            const auto ref = dft_reference(x);
            std::fprintf(fe, "forward,fftw,%zu,%.6e\n", n, err_vs(ref, [&](std::size_t i) { return cd(b[i][0], b[i][1]); }));
            std::fprintf(fe, "forward,ours_radix4,%zu,%.6e\n", n, err_vs(ref, [&](std::size_t i) { return ours[i]; }));
        }
        fftw_execute(pb);  // unnormalized inverse: divide by N
        long double num = 0, den = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const cd r(a[i][0] / double(n), a[i][1] / double(n));
            num += std::norm(r - x[i]);
            den += std::norm(x[i]);
        }
        std::fprintf(fe, "roundtrip,fftw,%zu,%.6e\n", n, double(std::sqrt(num / den)));
        plan.inverse(ours);
        num = 0;
        for (std::size_t i = 0; i < n; ++i) num += std::norm(ours[i] - x[i]);
        std::fprintf(fe, "roundtrip,ours_radix4,%zu,%.6e\n", n, double(std::sqrt(num / den)));
        std::fflush(fe);
        fftw_destroy_plan(pf);
        fftw_destroy_plan(pb);
        fftw_free(a);
        fftw_free(b);
    }
    std::fclose(fe);
    std::fprintf(stderr, "Done (sink=%g)\n", double(g_sink));
    return 0;
}
