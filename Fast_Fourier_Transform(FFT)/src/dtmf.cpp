// dtmf.cpp - see dtmf.hpp.
#include "dtmf.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "fft_plan.hpp"

namespace dtmf {

namespace {
constexpr double PI = 3.14159265358979323846;
const double ROWS[4] = {697, 770, 852, 941};
const double COLS[4] = {1209, 1336, 1477, 1633};
const char KEYS[4][5] = {"123A", "456B", "789C", "*0#D"};

struct Best { int idx; double p1, p2; };  // strongest index, its power, second power
Best strongest(const double* p) {
    int i1 = 0;
    for (int i = 1; i < 4; ++i) if (p[i] > p[i1]) i1 = i;
    double p2 = 0;
    for (int i = 0; i < 4; ++i) if (i != i1) p2 = std::max(p2, p[i]);
    return {i1, p[i1], p2};
}
}  // namespace

std::size_t window_for(double sample_rate) {
    return fft::next_power_of_two(static_cast<std::size_t>(std::ceil(sample_rate / 36.0)));
}

double goertzel_power(const double* x, std::size_t n, double f, double sample_rate) {
    const double c = 2.0 * std::cos(2.0 * PI * f / sample_rate);
    double s1 = 0.0, s2 = 0.0;
    for (std::size_t i = 0; i < n; ++i) {  // one multiplication and two additions per sample
        const double s = x[i] + c * s1 - s2;
        s2 = s1;
        s1 = s;
    }
    return s1 * s1 + s2 * s2 - c * s1 * s2;  // |X(f)|^2
}

void goertzel_powers(const double* x, std::size_t n, const double* freqs, std::size_t k,
                     double sample_rate, double* out) {
    // Fixed-size state on the stack for the common case (no heap allocation per window).
    constexpr std::size_t MAXK = 32;
    if (k == 1) { out[0] = goertzel_power(x, n, freqs[0], sample_rate); return; }  // nothing to interleave
    if (k > MAXK) {
        for (std::size_t j = 0; j < k; j += MAXK)
            goertzel_powers(x, n, freqs + j, std::min(MAXK, k - j), sample_rate, out + j);
        return;
    }
    double c[MAXK], s1[MAXK] = {}, s2[MAXK] = {};
    for (std::size_t j = 0; j < k; ++j) c[j] = 2.0 * std::cos(2.0 * PI * freqs[j] / sample_rate);
    for (std::size_t i = 0; i < n; ++i) {
        const double xi = x[i];
        for (std::size_t j = 0; j < k; ++j) {  // independent across j
            const double s = xi + c[j] * s1[j] - s2[j];
            s2[j] = s1[j];
            s1[j] = s;
        }
    }
    for (std::size_t j = 0; j < k; ++j) out[j] = s1[j] * s1[j] + s2[j] * s2[j] - c[j] * s1[j] * s2[j];
}

Result decode(const std::vector<double>& x, double fs, Method method, const Params& p) {
    Result res;
    const std::size_t n = window_for(fs), hop = n / static_cast<std::size_t>(p.hop_divisor);
    res.window = n;
    res.hop = hop;
    if (x.size() < n) return res;

    std::vector<double> w(n);
    for (std::size_t i = 0; i < n; ++i) w[i] = 0.5 - 0.5 * std::cos(2.0 * PI * double(i) / double(n));
    const double sumw = std::accumulate(w.begin(), w.end(), 0.0);

    std::vector<std::size_t> starts;
    for (std::size_t s = 0; s + n <= x.size(); s += hop) starts.push_back(s);
    double sumw2 = 0;
    for (double v : w) sumw2 += v * v;
    // A white-noise sample of power s^2 produces an expected "tone power" of
    // noise_gain * s^2 in any bin: 2 * sum(w^2) / sum(w)^2 (= 3/N for Hann).
    const double noise_gain = 2.0 * sumw2 / (sumw * sumw);

    const fft::RealFftPlan plan(n);
    std::vector<double> y(n);
    fft::Signal spectrum;
    char active = 0, run_key = 0;
    int run_len = 0;
    for (std::size_t f = 0; f < starts.size(); ++f) {
        double frame_power = 0;
        for (std::size_t i = 0; i < n; ++i) {
            y[i] = w[i] * x[starts[f] + i];
            frame_power += x[starts[f] + i] * x[starts[f] + i];
        }
        frame_power /= double(n);

        // |Y(f)| -> amplitude estimate A = 2|Y|/sum(w) -> tone power A^2/2.
        double pr[4], pc[4];
        auto tone_power = [&](double mag2) { const double a = 2.0 * std::sqrt(mag2) / sumw; return 0.5 * a * a; };
        if (method == Method::Goertzel) {
            static const double freqs[8] = {ROWS[0], ROWS[1], ROWS[2], ROWS[3], COLS[0], COLS[1], COLS[2], COLS[3]};
            double g[8];
            goertzel_powers(y.data(), n, freqs, 8, fs, g);  // all 8 tones in one pass
            for (int i = 0; i < 4; ++i) { pr[i] = tone_power(g[i]); pc[i] = tone_power(g[4 + i]); }
        } else {
            spectrum = plan.forward(y);
            const fft::Signal& X = spectrum;
            auto peak = [&](double freq) {  // largest bin that can contain a tone of this frequency
                const double bin = fs / double(n);
                long lo, hi;
                if (p.fft_neighbors >= 0) {
                    const long k0 = std::lround(freq / bin);
                    lo = k0 - p.fft_neighbors;
                    hi = k0 + p.fft_neighbors;
                } else {
                    lo = std::lround(std::ceil(freq * (1.0 - p.freq_tolerance) / bin - 0.5));
                    hi = std::lround(std::floor(freq * (1.0 + p.freq_tolerance) / bin + 0.5));
                }
                double m = 0;
                for (long k = std::max(0L, lo); k <= std::min<long>(long(n / 2), hi); ++k)
                    m = std::max(m, std::norm(X[k]));
                return m;
            };
            for (int i = 0; i < 4; ++i) { pr[i] = tone_power(peak(ROWS[i])); pc[i] = tone_power(peak(COLS[i])); }
        }

        const Best r = strongest(pr), c = strongest(pc);
        double per_bin_noise;
        if (p.robust_noise && method == Method::Fft) {
            // Median bin power of the voice band, converted to the same "tone power"
            // units; for noise, |X_k|^2 is exponential: median = ln 2 * mean.
            std::vector<double> band;
            for (std::size_t k = std::size_t(300.0 * n / fs); k <= std::min(n / 2, std::size_t(3400.0 * n / fs)); ++k)
                band.push_back(std::norm(spectrum[k]));
            std::nth_element(band.begin(), band.begin() + band.size() / 2, band.end());
            per_bin_noise = std::max(tone_power(band[band.size() / 2] / std::log(2.0)), 1e-300);
        } else {
            // Noise power = what is left after removing the two candidate tones.
            const double noise = std::max(frame_power - r.p1 - c.p1, 1e-15 * frame_power + 1e-300);
            per_bin_noise = noise_gain * noise;
        }
        const double snr_db = 10.0 * std::log10(std::max(std::min(r.p1, c.p1), 1e-300) / per_bin_noise);
        const double twist_db = 10.0 * std::log10(std::max(r.p1, 1e-300) / std::max(c.p1, 1e-300));
        // A window without energy (digital silence, below -100 dBFS) holds no key: without
        // this guard the ratios below become 0/0 and silence would decode as '1'.
        constexpr double SILENCE = 1e-10;
        const bool valid = frame_power > SILENCE && snr_db >= p.min_tone_snr_db && r.p1 >= p.min_dominance * r.p2 &&
                           c.p1 >= p.min_dominance * c.p2 && std::fabs(twist_db) <= p.max_twist_db;
        const char key = valid ? KEYS[r.idx][c.idx] : 0;
        res.frames.push_back({(double(starts[f]) + 0.5 * double(n)) / fs, key, snr_db});

        // Debouncing with hysteresis: a key starts after `confirm_frames`
        // consecutive windows and ends after `release_frames` windows without it.
        if (key == run_key) ++run_len; else { run_key = key; run_len = 1; }
        const int needed = run_key == 0 ? p.release_frames : p.confirm_frames;
        if (run_len >= needed && run_key != active) {
            if (run_key != 0) res.keys += run_key;
            active = run_key;
        }
    }
    return res;
}

std::size_t edit_distance(const std::string& a, const std::string& b) {
    std::vector<std::size_t> prev(b.size() + 1), cur(b.size() + 1);
    for (std::size_t j = 0; j <= b.size(); ++j) prev[j] = j;
    for (std::size_t i = 1; i <= a.size(); ++i) {
        cur[0] = i;
        for (std::size_t j = 1; j <= b.size(); ++j)
            cur[j] = std::min({prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] == b[j - 1] ? 0 : 1)});
        std::swap(prev, cur);
    }
    return prev[b.size()];
}

}  // namespace dtmf
