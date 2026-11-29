// dtmf_eval.cpp - decode every WAV listed in a labels.csv with the FFT and with
// Goertzel, and compare with the expected key sequences.
//
// Usage: ./dtmf_eval <labels.csv> <output.csv> [frames_dir]
//   labels.csv: "file,sequence[,...]" with paths relative to the CSV's folder.
//   output.csv: file, method, expected, decoded, edit distance, decode time.
//   frames_dir (optional): per-window decisions of each file, for plotting.
// Single file: ./dtmf_eval --file recording.wav
#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "dtmf.hpp"
#include "wav.hpp"

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    bool quiet = false;
    if (argc >= 3 && std::string(argv[1]) == "--file") {
        const wav::Audio a = wav::read(argv[2]);
        for (auto [name, m] : {std::pair{"fft", dtmf::Method::Fft}, std::pair{"goertzel", dtmf::Method::Goertzel}}) {
            const dtmf::Result r = dtmf::decode(a.samples, a.sample_rate, m);
            std::printf("%-9s %s   (fs=%.0f Hz, window=%zu)\n", name, r.keys.c_str(), a.sample_rate, r.window);
        }
        return 0;
    }
    // Optional tuning flags (used for the parameter search on the synthetic set):
    //   --snr DB --dom X --twist DB --confirm K --release K --hop D
    dtmf::Params params;
    std::vector<std::string> pos;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&] { return std::stod(argv[++i]); };
        if (a == "--snr") params.min_tone_snr_db = next();
        else if (a == "--dom") params.min_dominance = next();
        else if (a == "--twist") params.max_twist_db = next();
        else if (a == "--confirm") params.confirm_frames = int(next());
        else if (a == "--release") params.release_frames = int(next());
        else if (a == "--hop") params.hop_divisor = int(next());
        else if (a == "--neighbors") params.fft_neighbors = int(next());
        else if (a == "--robust-noise") params.robust_noise = true;
        else if (a == "--quiet") quiet = true;
        else pos.push_back(a);
    }
    if (pos.size() < 2) { std::fprintf(stderr, "usage: %s labels.csv out.csv [frames_dir] [flags]\n", argv[0]); return 1; }
    const std::string labels = pos[0], dir = labels.substr(0, labels.find_last_of('/') + 1);
    const std::string frames_dir = pos.size() > 2 ? pos[2] : "";
    std::ifstream in(labels);
    std::ofstream out(pos[1]);
    out << "file,method,sample_rate,window,expected,decoded,edit_distance,seconds_audio,seconds_decode\n";
    std::string line;
    std::getline(in, line);  // header
    std::size_t total_keys = 0, total_err[2] = {0, 0};
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string file, expected;
        std::getline(ss, file, ',');
        std::getline(ss, expected, ',');
        const wav::Audio a = wav::read(dir + file);
        total_keys += expected.size();
        int mi = 0;
        for (auto [name, m] : {std::pair{"fft", dtmf::Method::Fft}, std::pair{"goertzel", dtmf::Method::Goertzel}}) {
            const auto t0 = Clock::now();
            const dtmf::Result r = dtmf::decode(a.samples, a.sample_rate, m, params);
            const double t = std::chrono::duration<double>(Clock::now() - t0).count();
            const std::size_t ed = dtmf::edit_distance(r.keys, expected);
            total_err[mi++] += ed;
            out << file << ',' << name << ',' << a.sample_rate << ',' << r.window << ',' << expected << ','
                << r.keys << ',' << ed << ',' << double(a.samples.size()) / a.sample_rate << ',' << t << '\n';
            if (!quiet)
                std::printf("%-30s %-9s expected %-16s decoded %-16s errors %zu\n", file.c_str(), name,
                            expected.c_str(), r.keys.c_str(), ed);
            if (!frames_dir.empty()) {
                std::ofstream fr(frames_dir + "/" + file + "." + name + ".frames.csv");
                fr << "time_s,key,snr_db\n";
                for (const auto& f : r.frames) fr << f.time_s << ',' << (f.key ? f.key : '-') << ',' << f.snr_db << '\n';
            }
        }
    }
    std::printf("\nKey error rate: FFT %.2f%%, Goertzel %.2f%% (%zu keys)\n", 100.0 * total_err[0] / total_keys,
                100.0 * total_err[1] / total_keys, total_keys);
    return 0;
}
