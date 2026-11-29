// test_dtmf.cpp - Goertzel, WAV I/O, edit distance and the DTMF decoder.
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "dtmf.hpp"
#include "fft.hpp"
#include "wav.hpp"

namespace {
int failures = 0, checks = 0;
void check(const std::string& name, bool ok, const std::string& detail = "") {
    ++checks;
    if (!ok) ++failures;
    std::printf("[%s] %-52s %s\n", ok ? "PASS" : "FAIL", name.c_str(), detail.c_str());
}
constexpr double PI = 3.14159265358979323846;
const double ROWS[4] = {697, 770, 852, 941}, COLS[4] = {1209, 1336, 1477, 1633};
const char* KEYS[4] = {"123A", "456B", "789C", "*0#D"};

std::vector<double> synth(const std::string& seq, double fs) {
    std::vector<double> x(static_cast<std::size_t>(0.2 * fs), 0.0);
    for (char ch : seq) {
        int r = 0, c = 0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                if (KEYS[i][j] == ch) { r = i; c = j; }
        for (std::size_t i = 0; i < std::size_t(0.1 * fs); ++i)
            x.push_back(0.4 * std::sin(2 * PI * ROWS[r] * i / fs) + 0.4 * std::sin(2 * PI * COLS[c] * i / fs));
        x.resize(x.size() + std::size_t(0.1 * fs), 0.0);
    }
    return x;
}
}  // namespace

int main() {
    std::mt19937 rng(4);
    std::normal_distribution<double> nd(0, 1);

    std::puts("== 1. Goertzel == |DFT bin|^2 at bin centres ==");
    {
        const std::size_t n = 256;
        const double fs = 8000;
        std::vector<double> x(n);
        fft::Signal xc(n);
        for (std::size_t i = 0; i < n; ++i) { x[i] = nd(rng); xc[i] = x[i]; }
        const fft::Signal X = fft::dft_naive(xc);
        double worst = 0;
        for (std::size_t k : {1u, 7u, 22u, 64u, 127u}) {
            const double g = dtmf::goertzel_power(x.data(), n, double(k) * fs / n, fs);
            worst = std::max(worst, std::fabs(g - std::norm(X[k])) / std::norm(X[k]));
        }
        char buf[48];
        std::snprintf(buf, sizeof buf, "(max relative error %.1e)", worst);
        check("goertzel_power matches the DFT", worst < 1e-9, buf);

        std::vector<double> f(40), out(40);
        for (std::size_t j = 0; j < f.size(); ++j) f[j] = 100 + 37.3 * j;
        dtmf::goertzel_powers(x.data(), n, f.data(), f.size(), fs, out.data());
        bool same = true;
        for (std::size_t j = 0; j < f.size(); ++j) same &= out[j] == dtmf::goertzel_power(x.data(), n, f[j], fs);
        check("interleaved Goertzel == one-at-a-time, bit for bit (K=40)", same);
    }

    std::puts("\n== 2. WAV write/read round trip ==");
    {
        wav::Audio a;
        a.sample_rate = 8000;
        for (int i = 0; i < 1000; ++i) a.samples.push_back(0.5 * std::sin(0.01 * i));
        wav::write16("/tmp/test_dtmf_roundtrip.wav", a);
        const wav::Audio b = wav::read("/tmp/test_dtmf_roundtrip.wav");
        double worst = 0;
        for (std::size_t i = 0; i < a.samples.size(); ++i) worst = std::max(worst, std::fabs(a.samples[i] - b.samples[i]));
        check("sample rate preserved", b.sample_rate == 8000);
        check("samples preserved within 16-bit quantization", b.samples.size() == 1000 && worst < 1.0 / 32768);
    }

    std::puts("\n== 3. Edit distance ==");
    check("identical strings: 0", dtmf::edit_distance("0123", "0123") == 0);
    check("one deletion: 1", dtmf::edit_distance("013", "0123") == 1);
    check("one substitution: 1", dtmf::edit_distance("0723", "0123") == 1);
    check("empty vs 4 keys: 4", dtmf::edit_distance("", "0123") == 4);

    std::puts("\n== 4. Decoder on clean tones (all 16 keys, repeated keys) ==");
    for (double fs : {8000.0, 44100.0}) {
        const std::string seq = "0123456789*#ABCD5577";
        const std::vector<double> x = synth(seq, fs);
        for (auto [name, m] : {std::pair{"fft", dtmf::Method::Fft}, std::pair{"goertzel", dtmf::Method::Goertzel}}) {
            const std::string got = dtmf::decode(x, fs, m).keys;
            check(std::string(name) + " fs=" + std::to_string(int(fs)), got == seq, "decoded " + got);
        }
    }
    check("digital silence (exact zeros) decodes to nothing",
          dtmf::decode(std::vector<double>(16000, 0.0), 8000, dtmf::Method::Fft).keys.empty());
    {
        std::vector<double> silence(8000 * 2, 0.0);
        for (auto& v : silence) v = 0.01 * nd(rng);
        check("pure noise decodes to nothing", dtmf::decode(silence, 8000, dtmf::Method::Fft).keys.empty());
    }

    std::printf("\n%s: %d checks, %d failure%s\n", failures ? "SOME TESTS FAILED" : "ALL TESTS PASSED",
                checks, failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
