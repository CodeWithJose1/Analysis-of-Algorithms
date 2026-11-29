// fft_plan.cpp - see fft_plan.hpp.
#include "fft_plan.hpp"

#include <cmath>
#include <algorithm>
#include <cstring>
#include <stdexcept>
#include <utility>

namespace fft {

namespace {
constexpr double PI = 3.14159265358979323846;

// Multiplication by -i is free: (re, im) * (-i) = (im, -re). No multiplications.
inline cd mul_neg_i(const cd& z) { return cd(z.imag(), -z.real()); }

inline cd root(std::size_t k, std::size_t len) {  // exp(-2*pi*i*k/len), computed directly
    return std::polar(1.0, -2.0 * PI * static_cast<double>(k) / static_cast<double>(len));
}
}  // namespace

// ---------------------------------------------------------------------------
FftPlan::FftPlan(std::size_t n) : n_(n), odd_log_(false) {
    if (!is_power_of_two(n)) throw std::invalid_argument("FftPlan: N must be a power of two");
    if (n > (std::size_t{1} << 31)) throw std::invalid_argument("FftPlan: N too large");

    // Bit-reversal pairs, computed once.
    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            swap_i_.push_back(static_cast<std::uint32_t>(i));
            swap_j_.push_back(static_cast<std::uint32_t>(j));
        }
    }

    // Radix-2 twiddles: stage len uses W_len^k, k < len/2, stored at offset len/2 - 1.
    // Total N - 1 values, every one computed directly (no accumulated error).
    tw2_.reserve(n > 1 ? n - 1 : 0);
    for (std::size_t len = 2; len <= n; len <<= 1)
        for (std::size_t k = 0; k < len / 2; ++k) tw2_.push_back(root(k, len));

    // Radix-4 twiddles.
    int log2n = 0;
    while ((std::size_t{1} << log2n) < n) ++log2n;
    odd_log_ = (log2n % 2) == 1;
    for (std::size_t q = odd_log_ ? 2 : 1; 4 * q <= n; q *= 4)
        for (std::size_t k = 0; k < q; ++k) {
            tw4_.push_back(root(k, 4 * q));
            tw4_.push_back(root(2 * k, 4 * q));
            tw4_.push_back(root(3 * k, 4 * q));
        }
}

void FftPlan::permute(Signal& a) const {
    for (std::size_t s = 0; s < swap_i_.size(); ++s) std::swap(a[swap_i_[s]], a[swap_j_[s]]);
}

// ---------------------------------------------------------------------------
// Improvement 1: same algorithm as Presentation I, but no trig and no allocation
// per call, and twiddles read sequentially.
// ---------------------------------------------------------------------------
void FftPlan::forward(Signal& a) const {
    if (a.size() != n_) throw std::invalid_argument("FftPlan::forward: wrong size");
    permute(a);
    for (std::size_t len = 2; len <= n_; len <<= 1) {
        const std::size_t half = len / 2;
        const cd* w = tw2_.data() + (half - 1);
        for (std::size_t start = 0; start < n_; start += len) {
            cd* lo = a.data() + start;
            cd* hi = lo + half;
            for (std::size_t k = 0; k < half; ++k) {
                const cd u = lo[k];
                const cd v = hi[k] * w[k];
                lo[k] = u + v;
                hi[k] = u - v;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Improvement 2: radix-4.
//
// After the radix-2 bit-reversal, a block of length 4q consists of four
// quarters holding the length-q DFTs of the samples with index (relative to
// the block) = 0, 2, 1, 3 (mod 4), in that order. With W = W_{4q} and
//   F0 = quarter 0, F1 = quarter 2, F2 = quarter 1, F3 = quarter 3,
// the radix-4 decimation-in-time formula is
//   X[k + m q] = sum_r  W^{r k} (-i)^{r m} F_r[k],   m = 0..3,
// because W^{q} = -i. Expanded, with t_r = W^{rk} F_r[k]:
//   X[k]      = (t0 + t2) + (t1 + t3)
//   X[k + 2q] = (t0 + t2) - (t1 + t3)
//   X[k +  q] = (t0 - t2) - i (t1 - t3)
//   X[k + 3q] = (t0 - t2) + i (t1 - t3)
// Only t1, t2, t3 need a multiplication: 3 per 4 outputs. Two radix-2 stages
// would use 4. Each element is also loaded/stored once per two levels.
// ---------------------------------------------------------------------------
void FftPlan::forward_radix4(Signal& a) const {
    if (a.size() != n_) throw std::invalid_argument("FftPlan::forward_radix4: wrong size");
    permute(a);
    cd* x = a.data();
    std::size_t q = 1;
    if (odd_log_) {  // one radix-2 stage of length 2 (twiddle = 1)
        for (std::size_t s = 0; s < n_; s += 2) {
            const cd u = x[s], v = x[s + 1];
            x[s] = u + v;
            x[s + 1] = u - v;
        }
        q = 2;
    }
    const cd* w = tw4_.data();
    for (; 4 * q <= n_; q *= 4) {
        const std::size_t len = 4 * q;
        for (std::size_t start = 0; start < n_; start += len) {
            cd* p0 = x + start;
            cd* p1 = p0 + q;
            cd* p2 = p1 + q;
            cd* p3 = p2 + q;
            for (std::size_t k = 0; k < q; ++k) {
                const cd t0 = p0[k];
                const cd t1 = p2[k] * w[3 * k];      // F1 = quarter 2
                const cd t2 = p1[k] * w[3 * k + 1];  // F2 = quarter 1
                const cd t3 = p3[k] * w[3 * k + 2];  // F3 = quarter 3
                const cd s02 = t0 + t2, d02 = t0 - t2;
                const cd s13 = t1 + t3, d13 = t1 - t3;
                p0[k] = s02 + s13;
                p2[k] = s02 - s13;
                p1[k] = d02 + mul_neg_i(d13);
                p3[k] = d02 - mul_neg_i(d13);
            }
        }
        w += 3 * q;
    }
}

void FftPlan::inverse(Signal& a) const {
    for (auto& v : a) v = std::conj(v);
    forward_radix4(a);
    const double inv_n = 1.0 / static_cast<double>(n_);
    for (auto& v : a) v = std::conj(v) * inv_n;
}

// ---------------------------------------------------------------------------
// Improvement 3: real input.
// Pack the real samples as z[m] = x[2m] + i x[2m+1] (length N/2) and compute
// Z = FFT(z). With E, O the DFTs of the even and odd samples:
//   E[k] = (Z[k] + conj(Z[N/2-k])) / 2,   O[k] = (Z[k] - conj(Z[N/2-k])) / (2i)
//   X[k] = E[k] + W_N^k O[k],             k = 0..N/2
// One complex FFT of half the size plus O(N) work: about half the cost.
// ---------------------------------------------------------------------------
RealFftPlan::RealFftPlan(std::size_t n) : n_(n), half_(n >= 2 ? n / 2 : 1) {
    if (n < 2 || !is_power_of_two(n))
        throw std::invalid_argument("RealFftPlan: N must be a power of two >= 2");
    w_.resize(n / 2 + 1);
    for (std::size_t k = 0; k <= n / 2; ++k) w_[k] = root(k, n);
}

Signal RealFftPlan::forward(const std::vector<double>& x) const {
    if (x.size() != n_) throw std::invalid_argument("RealFftPlan::forward: wrong size");
    const std::size_t h = n_ / 2;

    // Packing z[m] = x[2m] + i x[2m+1] is a plain copy: the C++ standard
    // guarantees that an array of std::complex<double> has the layout of an
    // array of (re, im) double pairs.
    Signal z(h);
    std::copy(x.begin(), x.end(), reinterpret_cast<double*>(z.data()));
    half_.forward_radix4(z);

    // Separation. The extremes k = 0 and k = N/2 only need Z[0]:
    //   X[0] = Re Z[0] + Im Z[0],   X[N/2] = Re Z[0] - Im Z[0].
    Signal X(h + 1);
    X[0] = cd(z[0].real() + z[0].imag(), 0.0);
    X[h] = cd(z[0].real() - z[0].imag(), 0.0);

    // For 0 < k < N/2, written with explicit real arithmetic. Presentation II
    // found that the same loop written with std::complex multiplication can
    // run ~2.4x slower depending on the compiler and flags (auto-vectorization
    // combined with the infinity/NaN semantics of complex multiplication);
    // this form is fast with every flag set tested (scripts/flag_bisect.sh).
    const double* zd = reinterpret_cast<const double*>(z.data());
    for (std::size_t k = 1; k < h; ++k) {
        const double ar = zd[2 * k], ai = zd[2 * k + 1];               // Z[k]
        const double br = zd[2 * (h - k)], bi = -zd[2 * (h - k) + 1];  // conj(Z[N/2-k])
        const double er = 0.5 * (ar + br), ei = 0.5 * (ai + bi);        // E[k]
        const double orr = 0.5 * (ai - bi), oi = -0.5 * (ar - br);      // O[k] = (Z - conj)/(2i)
        const double wr = w_[k].real(), wi = w_[k].imag();               // W_N^k
        X[k] = cd(er + wr * orr - wi * oi, ei + wr * oi + wi * orr);    // E + W O
    }
    return X;
}

}  // namespace fft
