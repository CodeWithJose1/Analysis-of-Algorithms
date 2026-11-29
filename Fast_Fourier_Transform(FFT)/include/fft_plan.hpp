// fft_plan.hpp - optimized FFTs for Presentation II ("Can you improve the algorithm?").
//
// The Presentation I code recomputes everything on every call: the bit-reversal
// order and, in Table mode, about N sin/cos evaluations per transform. A *plan*
// (the idea behind FFTW) separates the work that depends only on N from the
// work that depends on the data:
//
//   FftPlan plan(N);        // once: O(N) trig calls + O(N) memory
//   plan.forward(a);        // many times: only butterflies, no trig, no allocation
//
// Three improvements are provided, each measured against Presentation I:
//   1. FftPlan::forward          radix-2 with precomputed, contiguous twiddles
//   2. FftPlan::forward_radix4   radix-4 stages: 3 complex multiplications per
//                                4 outputs instead of 4 (25% fewer)
//   3. RealFftPlan               real input: one complex FFT of size N/2 (~2x)
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "fft.hpp"

namespace fft {

class FftPlan {
public:
    explicit FftPlan(std::size_t n);  // n must be a power of two (n >= 1)

    std::size_t size() const { return n_; }

    // In-place forward DFT (same convention as fft.hpp), radix-2 stages.
    void forward(Signal& a) const;
    // In-place forward DFT using radix-4 stages (plus one radix-2 stage if
    // log2(n) is odd). Same result, fewer multiplications and memory passes.
    void forward_radix4(Signal& a) const;
    // In-place inverse DFT (includes the 1/N factor), radix-4 internally.
    void inverse(Signal& a) const;

private:
    void permute(Signal& a) const;

    std::size_t n_;
    std::vector<std::uint32_t> swap_i_, swap_j_;  // bit-reversal swaps, i < j
    // Radix-2: twiddles of stage len are stored contiguously at offset len/2 - 1,
    // so the inner loop reads w[0], w[1], ... sequentially (cache friendly).
    std::vector<cd> tw2_;
    // Radix-4: for each stage (quarter size q) three twiddles per k:
    // W^k, W^{2k}, W^{3k} with W = exp(-2*pi*i/(4q)), interleaved.
    std::vector<cd> tw4_;
    bool odd_log_;  // log2(n) odd -> one radix-2 stage first
};

// FFT of a REAL signal of even length n (power of two).
// Returns the n/2 + 1 non-redundant bins X[0..n/2]; the others follow from
// the Hermitian symmetry X[n-k] = conj(X[k]).
class RealFftPlan {
public:
    explicit RealFftPlan(std::size_t n);  // n power of two, n >= 2
    std::size_t size() const { return n_; }
    Signal forward(const std::vector<double>& x) const;

private:
    std::size_t n_;
    FftPlan half_;
    std::vector<cd> w_;  // W_N^k, k = 0..n/2
};

}  // namespace fft
