// wav.hpp - minimal reader/writer for PCM WAV files (16-bit integer or 32-bit
// float, any sample rate, mono or multi-channel mixed down to mono).
#pragma once

#include <string>
#include <vector>

namespace wav {

struct Audio {
    double sample_rate = 0.0;
    std::vector<double> samples;  // mono, scaled to [-1, 1]
};

Audio read(const std::string& path);  // throws std::runtime_error on unsupported files
void write16(const std::string& path, const Audio& a);

}  // namespace wav
