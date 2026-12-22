CXX ?= g++
# x86-64-v3 = AVX2; override ARCH for older machines.
ARCH ?= x86-64-v3
CXXFLAGS ?= -O3 -march=$(ARCH)
FLAGS = -std=c++17 -fopenmp -Wall -Wextra

cluster_augment: $(wildcard src/*.cpp) src/common.hpp Makefile
	$(CXX) $(CXXFLAGS) $(FLAGS) -o $@ $(filter %.cpp,$^)

# Test methods are independent; run them side by side.
TESTS = definition_0 definition_1 definition_2 definition_3 \
        large_cluster_many_batches ties_are_random_and_reproducible reuse_and_errors
test: cluster_augment
	@printf '%s\n' $(TESTS) | xargs -P 7 -I{} python3 tests/test_cluster_augment.py Tests.test_{}

clean:
	rm -f cluster_augment

.PHONY: test clean
