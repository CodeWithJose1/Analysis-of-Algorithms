CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -pedantic
INC      := -Iinclude
BUILD    := build
LIB      := src/fft.cpp src/fft_plan.cpp src/bigint.cpp src/wav.cpp src/dtmf.cpp
HDR      := include/fft.hpp include/fft_plan.hpp include/bigint.hpp include/wav.hpp include/dtmf.hpp
# Optional CPU pinning to reduce noise, e.g.:  make bench PIN="taskset -c 2"
PIN      ?=

all: $(BUILD)/test_correctness $(BUILD)/test_optimized $(BUILD)/test_bigint $(BUILD)/test_dtmf $(BUILD)/export_cases $(BUILD)/benchmark $(BUILD)/dtmf_demo

$(BUILD)/%: tests/%.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) -o $@

$(BUILD)/benchmark: bench/benchmark.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) -o $@

$(BUILD)/dtmf_demo: examples/dtmf_demo.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) -o $@

# Presentation II: optimized transforms, built with the course flags (-O2)
# and with aggressive flags for this CPU, to separate algorithmic gains from compiler gains.
NATIVE_FLAGS ?= -std=c++17 -O3 -march=native -Wall -Wextra -pedantic

$(BUILD)/bench_opt: bench/bench_opt.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) -o $@

$(BUILD)/bench_opt_native: bench/bench_opt.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(NATIVE_FLAGS) $(INC) $< $(LIB) -o $@

$(BUILD)/bench_cases: bench/bench_cases.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) -o $@

# Step 3: comparison with FFTW (Fedora: sudo dnf install fftw-devel) and NumPy.
FFTW_FLAGS ?= $(shell pkg-config --cflags --libs fftw3 2>/dev/null || echo -lfftw3)

$(BUILD)/bench_libs: bench/bench_libs.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) $(FFTW_FLAGS) -o $@

$(BUILD)/bench_bigint: bench/bench_bigint.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) -o $@

$(BUILD)/dtmf_eval: examples/dtmf_eval.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) -o $@

$(BUILD)/bench_goertzel: bench/bench_goertzel.cpp $(LIB) $(HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) $< $(LIB) -o $@

$(BUILD):
	mkdir -p $(BUILD)

test: $(BUILD)/test_correctness $(BUILD)/test_optimized $(BUILD)/test_bigint $(BUILD)/test_dtmf
	./$(BUILD)/test_correctness
	./$(BUILD)/test_optimized
	./$(BUILD)/test_bigint
	./$(BUILD)/test_dtmf

validate: $(BUILD)/export_cases
	mkdir -p data
	./$(BUILD)/export_cases data
	python3 scripts/validate_numpy.py data

# Records the machine and compiler, then runs the three experiments.
system-info:
	mkdir -p results
	( (lscpu 2>/dev/null || sysctl -n machdep.cpu.brand_string); echo; \
	  $(CXX) --version | head -1; echo "CXXFLAGS=$(CXXFLAGS)"; date ) > results/system.txt

bench: $(BUILD)/benchmark system-info
	$(PIN) ./$(BUILD)/benchmark results

bench-quick: $(BUILD)/benchmark system-info
	$(PIN) ./$(BUILD)/benchmark --quick results

bench-opt: $(BUILD)/bench_opt $(BUILD)/bench_opt_native system-info
	$(PIN) ./$(BUILD)/bench_opt results
	$(PIN) ./$(BUILD)/bench_opt_native --tag native results

bench-opt-quick: $(BUILD)/bench_opt $(BUILD)/bench_opt_native system-info
	$(PIN) ./$(BUILD)/bench_opt --quick results
	$(PIN) ./$(BUILD)/bench_opt_native --quick --tag native results

bench-cases: $(BUILD)/bench_cases system-info
	$(PIN) ./$(BUILD)/bench_cases results

bench-cases-quick: $(BUILD)/bench_cases system-info
	$(PIN) ./$(BUILD)/bench_cases --quick results

bench-libs: $(BUILD)/bench_libs system-info
	$(PIN) ./$(BUILD)/bench_libs results
	$(PIN) python3 scripts/bench_numpy.py results

bench-libs-quick: $(BUILD)/bench_libs system-info
	$(PIN) ./$(BUILD)/bench_libs --quick results
	$(PIN) python3 scripts/bench_numpy.py --quick results

bench-bigint: $(BUILD)/bench_bigint system-info
	mkdir -p data
	$(PIN) ./$(BUILD)/bench_bigint results data
	python3 scripts/verify_bigint.py results data

bench-bigint-quick: $(BUILD)/bench_bigint system-info
	mkdir -p data
	$(PIN) ./$(BUILD)/bench_bigint --quick results data
	python3 scripts/verify_bigint.py results data

# Step 4b: DTMF in continuous audio. Synthetic set = development (parameters were
# tuned on it); recordings in datasets/dtmf = test set (never used for tuning).
dtmf-synth:
	python3 scripts/make_dtmf_wav.py data/dtmf_synth

dtmf-eval: $(BUILD)/dtmf_eval
	mkdir -p results data/frames
	@[ -f data/dtmf_synth/labels.csv ] || python3 scripts/make_dtmf_wav.py data/dtmf_synth
	./$(BUILD)/dtmf_eval data/dtmf_synth/labels.csv results/dtmf_synth_eval.csv data/frames
	@if [ -f datasets/dtmf/labels.csv ]; then ./$(BUILD)/dtmf_eval datasets/dtmf/labels.csv results/dtmf_real_eval.csv data/frames; \
	else echo "No recordings yet: datasets/dtmf/labels.csv not found"; fi

# Post-hoc experiment (see Params::robust_noise): same evaluation with the
# spectral-median noise estimator. Reported separately from the test result.
dtmf-posthoc: $(BUILD)/dtmf_eval
	./$(BUILD)/dtmf_eval data/dtmf_synth/labels.csv results/dtmf_synth_eval_posthoc.csv --robust-noise --quiet
	@if [ -f datasets/dtmf/labels.csv ]; then ./$(BUILD)/dtmf_eval datasets/dtmf/labels.csv results/dtmf_real_eval_posthoc.csv --robust-noise; fi

bench-goertzel: $(BUILD)/bench_goertzel system-info
	$(PIN) ./$(BUILD)/bench_goertzel results

dtmf: $(BUILD)/dtmf_demo
	mkdir -p results
	./$(BUILD)/dtmf_demo results

plots:
	python3 scripts/plot_results.py results figures
	@if [ -f results/opt_timing.csv ]; then python3 scripts/plot_opt.py results figures; fi

plots-opt:
	python3 scripts/plot_opt.py results figures

plots-cases:
	python3 scripts/plot_cases.py results figures

plots-libs:
	python3 scripts/plot_libs.py results figures

plots-bigint:
	python3 scripts/plot_bigint.py results figures

plots-dtmf:
	python3 scripts/plot_dtmf.py results figures

clean:
	rm -rf $(BUILD) data

.PHONY: all test validate system-info bench bench-quick bench-opt bench-opt-quick bench-cases bench-cases-quick bench-libs bench-libs-quick bench-bigint bench-bigint-quick dtmf-synth dtmf-eval dtmf-posthoc bench-goertzel dtmf plots plots-opt plots-cases plots-libs plots-bigint plots-dtmf clean


