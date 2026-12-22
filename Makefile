CXX ?= g++
# x86-64-v3 = AVX2; override ARCH for older machines (run `make clean` first).
ARCH ?= x86-64-v3
CXXFLAGS ?= -O3 -march=$(ARCH)
FLAGS = -std=c++17 -fopenmp -Wall -Wextra

OBJECTS = $(patsubst src/%.cpp,build/%.o,$(wildcard src/*.cpp))

cluster_augment: $(OBJECTS)
	$(CXX) $(CXXFLAGS) $(FLAGS) -o $@ $^

build/%.o: src/%.cpp Makefile
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(FLAGS) -Ithird_party -MMD -MP -c -o $@ $<

-include $(OBJECTS:.o=.d)

# Test methods are independent; run them side by side.
TESTS = definition_0 definition_1 definition_2 definition_3 \
        large_cluster_many_batches ties_are_random_and_reproducible reuse_and_errors cli_and_ids
test: cluster_augment test-api
	@printf '%s\n' $(TESTS) | xargs -P 7 -I{} python3 tests/test_cluster_augment.py Tests.test_{}

clean:
	rm -rf cluster_augment build

.PHONY: test clean

LIB_OBJECTS = $(filter-out build/main.o build/%_command.o,$(OBJECTS))

build/libaugment.a: $(LIB_OBJECTS)
	ar rcs $@ $^

build/test_api: tests/test_api.cpp src/augment.hpp build/libaugment.a
	$(CXX) $(CXXFLAGS) $(FLAGS) -Isrc -o $@ $< build/libaugment.a

.PHONY: test-api
test-api: cluster_augment build/test_api
	@mkdir -p build/api
	@printf '%s\n' '-5,11' '33,44' '-5,33' '99,11' '99,44' > build/api/edges
	@printf '%s\n' '-5,100' '11,100' '33,200' '44,200' '99,300' > build/api/clusters
	./cluster_augment dist --threads 2 --force --edgelist build/api/edges --clustering build/api/clusters --stats-dir build/api
	OMP_NUM_THREADS=2 ./build/test_api build/api
