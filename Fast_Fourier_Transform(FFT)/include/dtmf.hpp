// dtmf.hpp - decoding DTMF (telephone keypad) tones in continuous audio.
//
// Each key = one "row" tone (697, 770, 852, 941 Hz) + one "column" tone
// (1209, 1336, 1477, 1633 Hz). The signal is cut into overlapping windows;
// in each window the power at the 8 frequencies is estimated with either
//   - the FFT (all N/2 + 1 bins at once, O(N log N)), or
//   - the Goertzel algorithm (one frequency at a time, O(N) each, O(K N) for K).
// Both use the same Hann window and the same decision rules, so only the
// spectral estimator differs.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace dtmf {

enum class Method { Fft, Goertzel };

struct Params {
    // Each tone must stand out of the noise IN ITS OWN BIN. For white noise of
    // power s^2, the Hann-window tone-power estimate is about 3 s^2 / N, so this
    // per-bin SNR grows with N: the processing gain of the transform.
    double min_tone_snr_db = 10.0;
    double min_dominance = 4.0;   // strongest / second strongest in each group (6 dB)
    // |row power / column power| in dB. The telephone standard allows 8 dB on a
    // LINE; recorded through the air, small phone speakers attenuate the low
    // group by up to ~18 dB (measured on our recordings). 20 dB was chosen on
    // the synthetic "acoustic" set: errors stop decreasing beyond it.
    double max_twist_db = 20.0;
    int confirm_frames = 2;       // a key starts after this many consecutive windows
    int release_frames = 3;       // ... and ends after this many windows without it (tuned on the synthetic set)
    int hop_divisor = 4;          // hop = N / 4: more chances to catch short (40 ms) tones
    // FFT: search the bins that can hold the tone, i.e. the nominal frequency
    // +- the tolerance of the standard (1.5 %) plus half a bin. Derived from the
    // standard, not tuned: it adapts to every sample rate and frequency.
    double freq_tolerance = 0.015;
    int fft_neighbors = -1;       // >= 0 forces a fixed +-k bins (only for experiments)
    // Per-bin noise estimate.
    //   false: residual = frame power - the two tone powers. Biased when the
    //          strong tone falls between bins (Hann scalloping loss up to 28 %):
    //          its leftover is counted as noise, which caps the SNR of the weak
    //          tone when the twist is large. Used for the pre-registered test.
    //   true (FFT only): median of the power spectrum (300-3400 Hz) / ln 2,
    //          a robust noise floor that ignores tones and harmonics. Post-hoc
    //          experiment after diagnosing the test-set errors: it improved the
    //          synthetic set (9.7 % -> 9.0 %) but made the real recordings much
    //          worse (22.9 % -> 64.6 %), because background music then passes as
    //          keys ("talk-off"). The residual estimator, by charging every
    //          non-tone component as noise, also demands that the two tones
    //          dominate the window. Kept OFF; available for reproducibility.
    bool robust_noise = false;
};

struct Frame {
    double time_s;
    char key;        // '\0' when no valid key in this window
    double snr_db;   // per-bin SNR of the weaker of the two strongest tones
};

struct Result {
    std::string keys;            // decoded key sequence
    std::vector<Frame> frames;   // per-window decisions
    std::size_t window = 0, hop = 0;
};

// Window length chosen from the physics: the closest DTMF tones are 73 Hz
// apart, and a Hann window separates tones that are >= 2 bins apart, so we
// need fs / N <= ~36 Hz -> N = next power of two >= fs / 36.
std::size_t window_for(double sample_rate);

Result decode(const std::vector<double>& x, double sample_rate, Method m, const Params& p = Params());

// Goertzel power |sum_n x[n] e^{-i w n}|^2 at frequency f (any f, not only bin centres).
// One frequency: a chain of dependent operations (each step needs the previous two).
double goertzel_power(const double* x, std::size_t n, double f, double sample_rate);

// K frequencies in ONE pass over the samples: K independent chains that the CPU
// can execute in parallel (and the compiler can vectorize). Same arithmetic per
// frequency, so the same results, bit for bit.
void goertzel_powers(const double* x, std::size_t n, const double* freqs, std::size_t k,
                     double sample_rate, double* out);

// Levenshtein distance between decoded and expected sequences.
std::size_t edit_distance(const std::string& a, const std::string& b);

}  // namespace dtmf
