// bigint.cpp - see bigint.hpp.
#include "bigint.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>

#include "fft_plan.hpp"

namespace bigint {

namespace {
void trim(Limbs& a) {
    while (!a.empty() && a.back() == 0) a.pop_back();
}

// Carry propagation of non-negative convolution coefficients.
template <class T>
Limbs carry(const std::vector<T>& coef) {
    Limbs r;
    r.reserve(coef.size() + 4);
    std::uint64_t c = 0;
    for (const T& v : coef) {
        c += static_cast<std::uint64_t>(v);
        r.push_back(static_cast<std::uint32_t>(c % BASE));
        c /= BASE;
    }
    while (c) { r.push_back(static_cast<std::uint32_t>(c % BASE)); c /= BASE; }
    trim(r);
    return r;
}

// ---- Karatsuba on coefficient vectors (no carries until the end) ----
// Coefficients stay below n * 999^2 * 2^depth < 2^63 for the sizes used here.
using Poly = std::vector<std::int64_t>;
constexpr std::size_t KARATSUBA_CUTOFF = 32;

void kara(const std::int64_t* a, const std::int64_t* b, std::size_t n, std::int64_t* out) {
    // out has 2n - 1 entries, already zero.
    if (n <= KARATSUBA_CUTOFF) {
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) out[i + j] += a[i] * b[j];
        return;
    }
    const std::size_t m = n / 2, h = n - m;  // low part m, high part h >= m
    Poly z0(2 * m - 1, 0), z2(2 * h - 1, 0), z1(2 * h - 1, 0), sa(h, 0), sb(h, 0);
    kara(a, b, m, z0.data());
    kara(a + m, b + m, h, z2.data());
    for (std::size_t i = 0; i < h; ++i) {
        sa[i] = a[m + i] + (i < m ? a[i] : 0);
        sb[i] = b[m + i] + (i < m ? b[i] : 0);
    }
    kara(sa.data(), sb.data(), h, z1.data());  // (a0 + a1)(b0 + b1)
    for (std::size_t i = 0; i < z0.size(); ++i) z1[i] -= z0[i];
    for (std::size_t i = 0; i < z2.size(); ++i) z1[i] -= z2[i];
    for (std::size_t i = 0; i < z0.size(); ++i) out[i] += z0[i];
    for (std::size_t i = 0; i < z1.size(); ++i) out[m + i] += z1[i];
    for (std::size_t i = 0; i < z2.size(); ++i) out[2 * m + i] += z2[i];
}

// Plans are cached by size: building one costs O(N) trig calls, and a
// factorial computes many products of the same few sizes.
const fft::FftPlan& plan_for(std::size_t n) {
    static std::map<std::size_t, std::unique_ptr<fft::FftPlan>> cache;
    auto& p = cache[n];
    if (!p) p = std::make_unique<fft::FftPlan>(n);
    return *p;
}
}  // namespace

// ---------------------------------------------------------------------------
Limbs from_string(const std::string& s) {
    Limbs r;
    for (std::size_t end = s.size(); end > 0;) {
        const std::size_t start = end >= DIGITS_PER_LIMB ? end - DIGITS_PER_LIMB : 0;
        r.push_back(static_cast<std::uint32_t>(std::stoul(s.substr(start, end - start))));
        end = start;
    }
    trim(r);
    return r;
}

std::string to_string(const Limbs& a) {
    if (a.empty()) return "0";
    std::string s = std::to_string(a.back());
    char buf[8];
    for (std::size_t i = a.size() - 1; i-- > 0;) {
        std::snprintf(buf, sizeof buf, "%03u", a[i]);
        s += buf;
    }
    return s;
}

Limbs from_u64(std::uint64_t v) {
    Limbs r;
    while (v) { r.push_back(static_cast<std::uint32_t>(v % BASE)); v /= BASE; }
    return r;
}

Limbs mul_schoolbook(const Limbs& a, const Limbs& b) {
    if (a.empty() || b.empty()) return {};
    std::vector<std::uint64_t> coef(a.size() + b.size() - 1, 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        const std::uint64_t ai = a[i];
        for (std::size_t j = 0; j < b.size(); ++j) coef[i + j] += ai * b[j];
    }
    return carry(coef);
}

Limbs mul_karatsuba(const Limbs& a, const Limbs& b) {
    if (a.empty() || b.empty()) return {};
    const std::size_t n = std::max(a.size(), b.size());
    Poly pa(n, 0), pb(n, 0), out(2 * n - 1, 0);
    std::copy(a.begin(), a.end(), pa.begin());
    std::copy(b.begin(), b.end(), pb.begin());
    kara(pa.data(), pb.data(), n, out.data());
    out.resize(a.size() + b.size() - 1);
    return carry(out);
}

std::vector<double> convolve_fft(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.empty() || b.empty()) return {};
    const std::size_t need = a.size() + b.size() - 1;
    const std::size_t m = fft::next_power_of_two(need);
    const fft::FftPlan& plan = plan_for(m);

    // z = a + i b: one FFT transforms both sequences.
    fft::Signal z(m, fft::cd(0.0, 0.0));
    for (std::size_t i = 0; i < a.size(); ++i) z[i] = fft::cd(a[i], z[i].imag());
    for (std::size_t i = 0; i < b.size(); ++i) z[i] = fft::cd(z[i].real(), b[i]);
    plan.forward_radix4(z);

    // Separate with Hermitian symmetry: A = (Z_k + conj Z_{m-k})/2, B = (Z_k - conj Z_{m-k})/(2i),
    // then C = A * B (convolution theorem). Explicit real arithmetic (see Presentation II, step 1).
    fft::Signal c(m);
    const double* zd = reinterpret_cast<const double*>(z.data());
    for (std::size_t k = 0; k < m; ++k) {
        const std::size_t kc = (m - k) & (m - 1);
        const double zr = zd[2 * k], zi = zd[2 * k + 1];
        const double cr = zd[2 * kc], ci = -zd[2 * kc + 1];        // conj(Z_{m-k})
        const double ar = 0.5 * (zr + cr), ai = 0.5 * (zi + ci);    // A_k
        const double br = 0.5 * (zi - ci), bi = -0.5 * (zr - cr);   // B_k = (Z - conj)/(2i)
        c[k] = fft::cd(ar * br - ai * bi, ar * bi + ai * br);
    }
    plan.inverse(c);

    std::vector<double> r(need);
    for (std::size_t i = 0; i < need; ++i) r[i] = c[i].real();
    return r;
}

Limbs mul_fft(const Limbs& a, const Limbs& b, double* max_round_error) {
    if (a.empty() || b.empty()) {
        if (max_round_error) *max_round_error = 0.0;
        return {};
    }
    const std::vector<double> c = convolve_fft(std::vector<double>(a.begin(), a.end()),
                                               std::vector<double>(b.begin(), b.end()));
    std::vector<std::uint64_t> coef(c.size());
    double worst = 0.0;
    for (std::size_t i = 0; i < c.size(); ++i) {
        const double r = std::nearbyint(c[i]);
        worst = std::max(worst, std::fabs(c[i] - r));
        coef[i] = r < 0 ? 0 : static_cast<std::uint64_t>(r);
    }
    if (max_round_error) *max_round_error = worst;
    return carry(coef);
}

}  // namespace bigint
