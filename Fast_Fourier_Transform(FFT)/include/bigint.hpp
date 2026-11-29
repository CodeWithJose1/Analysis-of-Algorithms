// bigint.hpp - application: multiplication of very large integers.
//
// Multiplying two integers is a CONVOLUTION of their digit sequences followed
// by carry propagation. Three algorithms from three complexity classes:
//   mul_schoolbook   Theta(n^2)          the method taught in primary school
//   mul_karatsuba    Theta(n^log2(3))    divide and conquer, 3 products of half size
//   mul_fft          Theta(n log n)      convolution theorem with our FFT
// Numbers are stored little-endian in base 1000 ("limbs" of 3 decimal digits).
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace bigint {

constexpr std::uint32_t BASE = 1000;
constexpr int DIGITS_PER_LIMB = 3;
using Limbs = std::vector<std::uint32_t>;  // little-endian, no leading zero limbs; {} == 0

Limbs from_string(const std::string& decimal);
std::string to_string(const Limbs& a);
Limbs from_u64(std::uint64_t v);

Limbs mul_schoolbook(const Limbs& a, const Limbs& b);
Limbs mul_karatsuba(const Limbs& a, const Limbs& b);
// max_round_error (optional): largest distance between a computed convolution
// coefficient and the nearest integer. Exact results need it < 0.5.
Limbs mul_fft(const Limbs& a, const Limbs& b, double* max_round_error = nullptr);

// Linear convolution of two real sequences with ONE forward complex FFT and
// ONE inverse: a and b are packed as the real and imaginary parts of z.
std::vector<double> convolve_fft(const std::vector<double>& a, const std::vector<double>& b);

}  // namespace bigint
