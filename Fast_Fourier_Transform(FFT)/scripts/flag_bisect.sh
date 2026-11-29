#!/usr/bin/env bash
# Why does the real-input FFT become ~2x slower with some flag sets?
# For each flag set: median times (us) of v1 (library), v2 (no conditionals),
# v3 (explicit real arithmetic + memcpy), and how many call sites of
# __muldc3 (the slow path of std::complex multiplication) each function has.
set -e
cd "$(dirname "$0")/.."
mkdir -p build
SRC="bench/real_flags.cpp src/fft.cpp src/fft_plan.cpp"
VARIANTS=(
  "-O2"
  "-O3"
  "-O3 -fno-tree-vectorize"
  "-O2 -fcx-limited-range"
  "-O3 -fcx-limited-range"
  "-O2 -march=native"
  "-O3 -march=native"
)
g++ --version | head -1
printf "%-28s %8s %8s %8s %8s %8s %8s   %s\n" "flags" "v1 1k" "v2 1k" "v3 1k" "v1 16k" "v2 16k" "v3 16k" "__muldc3 calls (v1 v2 v3)"
for f in "${VARIANTS[@]}"; do
  g++ -std=c++17 $f -Iinclude $SRC -o build/real_flags
  calls=$(objdump -d --no-show-raw-insn build/real_flags | c++filt | awk '
    /^[0-9a-f]+ <.*>:$/ { fn=$0 }
    /call.*__muldc3/ {
      if (fn ~ /RealFftPlan::forward/) a++
      else if (fn ~ /real_forward_v2/) b++
      else if (fn ~ /real_forward_v3/) c++
    }
    END { printf "%d %d %d", a+0, b+0, c+0 }')
  printf "%-28s" "$f"
  t=$(./build/real_flags)
  printf "%s   %s\n" "$t" "$calls"
done
