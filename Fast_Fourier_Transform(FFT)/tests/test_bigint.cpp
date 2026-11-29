// test_bigint.cpp - the three multiplication algorithms must agree exactly.
#include "bigint.hpp"

#include <cstdio>
#include <random>
#include <string>

using namespace bigint;

namespace {
int failures = 0, checks = 0;
void check(const std::string& name, bool ok, const std::string& detail = "") {
    ++checks;
    if (!ok) ++failures;
    std::printf("[%s] %-52s %s\n", ok ? "PASS" : "FAIL", name.c_str(), detail.c_str());
}
std::string random_digits(std::size_t n, std::mt19937& rng) {
    std::uniform_int_distribution<int> d(0, 9), first(1, 9);
    std::string s(1, char('0' + first(rng)));
    for (std::size_t i = 1; i < n; ++i) s += char('0' + d(rng));
    return s;
}
}  // namespace

int main() {
    std::mt19937 rng(9);

    std::puts("== 1. Known products ==");
    check("123 * 456 = 56088", to_string(mul_fft(from_string("123"), from_string("456"))) == "56088");
    check("0 * x = 0", to_string(mul_fft({}, from_string("987654321"))) == "0");
    check("leading zeros are trimmed", to_string(from_string("000042")) == "42");
    for (std::size_t k : {10u, 1000u, 20000u}) {   // (10^k - 1)^2 = 10^2k - 2*10^k + 1
        const std::string nines(k, '9');
        const std::string expect = std::string(k - 1, '9') + "8" + std::string(k - 1, '0') + "1";
        for (auto [name, f] : {std::pair{"schoolbook", &mul_schoolbook}, std::pair{"karatsuba", &mul_karatsuba}}) {
            if (k > 1000 && std::string(name) == "schoolbook") continue;
            check(std::string(name) + " (10^" + std::to_string(k) + "-1)^2",
                  to_string(f(from_string(nines), from_string(nines))) == expect);
        }
        double err = 0;
        check("fft (10^" + std::to_string(k) + "-1)^2",
              to_string(mul_fft(from_string(nines), from_string(nines), &err)) == expect);
    }

    std::puts("\n== 2. Random operands: the three algorithms agree ==");
    for (std::size_t n : {1u, 2u, 5u, 31u, 97u, 100u, 1000u, 3001u}) {
        const Limbs a = from_string(random_digits(n, rng)), b = from_string(random_digits(n + n / 3 + 1, rng));
        const Limbs s = mul_schoolbook(a, b), k = mul_karatsuba(a, b);
        double err = 0;
        const Limbs f = mul_fft(a, b, &err);
        char buf[64];
        std::snprintf(buf, sizeof buf, "(max rounding error %.1e)", err);
        check("digits=" + std::to_string(n) + ": schoolbook == karatsuba == fft", s == k && k == f, buf);
    }

    std::printf("\n%s: %d checks, %d failure%s\n", failures ? "SOME TESTS FAILED" : "ALL TESTS PASSED",
                checks, failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
