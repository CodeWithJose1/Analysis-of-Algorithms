// wav.cpp - see wav.hpp. Walks the RIFF chunks, so extra chunks (LIST, fact...)
// written by recording programs are skipped safely.
#include "wav.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>

namespace wav {

namespace {
std::uint32_t u32(const unsigned char* p) { return p[0] | (p[1] << 8) | (p[2] << 16) | (std::uint32_t(p[3]) << 24); }
std::uint16_t u16(const unsigned char* p) { return static_cast<std::uint16_t>(p[0] | (p[1] << 8)); }
}  // namespace

Audio read(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::vector<unsigned char> b((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (b.size() < 12 || std::memcmp(b.data(), "RIFF", 4) != 0 || std::memcmp(b.data() + 8, "WAVE", 4) != 0)
        throw std::runtime_error(path + ": not a RIFF/WAVE file");

    int format = 0, channels = 0, bits = 0;
    double rate = 0;
    const unsigned char* data = nullptr;
    std::size_t data_len = 0;
    for (std::size_t pos = 12; pos + 8 <= b.size();) {
        const std::uint32_t len = u32(&b[pos + 4]);
        const unsigned char* body = &b[pos + 8];
        if (std::memcmp(&b[pos], "fmt ", 4) == 0 && len >= 16) {
            format = u16(body);
            channels = u16(body + 2);
            rate = u32(body + 4);
            bits = u16(body + 14);
            if (format == 0xFFFE && len >= 26) format = u16(body + 24);  // WAVE_FORMAT_EXTENSIBLE
        } else if (std::memcmp(&b[pos], "data", 4) == 0) {
            data = body;
            data_len = std::min<std::size_t>(len, b.size() - pos - 8);
        }
        pos += 8 + len + (len & 1);
    }
    if (!data || channels <= 0) throw std::runtime_error(path + ": no fmt/data chunk");
    const bool pcm16 = format == 1 && bits == 16, f32 = format == 3 && bits == 32;
    if (!pcm16 && !f32) throw std::runtime_error(path + ": only 16-bit PCM or 32-bit float WAV supported");

    const std::size_t bytes = bits / 8, frames = data_len / (bytes * channels);
    Audio a;
    a.sample_rate = rate;
    a.samples.resize(frames);
    for (std::size_t i = 0; i < frames; ++i) {
        double acc = 0.0;
        for (int c = 0; c < channels; ++c) {
            const unsigned char* p = data + (i * channels + c) * bytes;
            if (pcm16) acc += static_cast<std::int16_t>(u16(p)) / 32768.0;
            else { float f; std::memcpy(&f, p, 4); acc += f; }
        }
        a.samples[i] = acc / channels;
    }
    return a;
}

void write16(const std::string& path, const Audio& a) {
    std::ofstream out(path, std::ios::binary);
    auto w32 = [&](std::uint32_t v) { for (int i = 0; i < 4; ++i) out.put(char((v >> (8 * i)) & 0xFF)); };
    auto w16 = [&](std::uint16_t v) { out.put(char(v & 0xFF)); out.put(char(v >> 8)); };
    const std::uint32_t n = static_cast<std::uint32_t>(a.samples.size()), sr = static_cast<std::uint32_t>(a.sample_rate);
    out.write("RIFF", 4); w32(36 + 2 * n); out.write("WAVE", 4);
    out.write("fmt ", 4); w32(16); w16(1); w16(1); w32(sr); w32(2 * sr); w16(2); w16(16);
    out.write("data", 4); w32(2 * n);
    for (double s : a.samples) w16(static_cast<std::uint16_t>(static_cast<std::int16_t>(
        std::lround(std::clamp(s, -1.0, 1.0) * 32767.0))));
}

}  // namespace wav
