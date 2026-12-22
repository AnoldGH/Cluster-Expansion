CXX ?= g++
# x86-64-v3 = AVX2; override ARCH for older machines (run `make clean` first).
ARCH ?= x86-64-v3
CXXFLAGS ?= -O3 -march=$(ARCH)
FLAGS = -std=c++17 -fopenmp -Wall -Wextra

# Use pkg-config when available, otherwise look for HDF5 in Conda.
ifeq ($(shell pkg-config --exists hdf5 2>/dev/null && echo yes),)
CONDA_BASE := $(patsubst %/bin/conda,%,$(CONDA_EXE))
CONDA_HEADERS := $(wildcard $(addsuffix /include/H5Cpp.h,$(CONDA_PREFIX) $(CONDA_BASE)))
HDF5_PREFIX ?= $(patsubst %/include/H5Cpp.h,%,$(firstword $(CONDA_HEADERS)))
endif

ifneq ($(HDF5_PREFIX),)
HDF5_CFLAGS ?= -isystem $(HDF5_PREFIX)/include
HDF5_LIBS ?= -L$(HDF5_PREFIX)/lib -Wl,-rpath,$(HDF5_PREFIX)/lib -lhdf5_cpp -lhdf5
else
HDF5_CFLAGS ?= $(shell pkg-config --cflags hdf5)
HDF5_LIBS ?= -lhdf5_cpp $(shell pkg-config --libs hdf5)
endif

OBJECTS = $(patsubst src/%.cpp,build/%.o,$(wildcard src/*.cpp src/*/*.cpp))

cluster_augment: $(OBJECTS)
	$(CXX) $(CXXFLAGS) $(FLAGS) -o $@ $^ $(HDF5_LIBS)

build/io/cache.o: FLAGS += $(HDF5_CFLAGS)
build/%.o: src/%.cpp Makefile
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(FLAGS) -Iinclude -Isrc -Ithird_party -MMD -MP -c -o $@ $<

-include $(OBJECTS:.o=.d)

# Test methods are independent; run them side by side.
TESTS = definition_0 definition_1 definition_2 definition_3 \
        large_cluster_many_batches ties_are_random_and_reproducible reuse_and_errors cli_and_ids empty_and_recovery baseline_cli
test: cluster_augment test-api test-unit
	@printf '%s\n' $(TESTS) | xargs -P 7 -I{} python3 tests/integration/test_cluster_augment.py Tests.test_{}

clean:
	rm -rf cluster_augment build

.PHONY: test clean

LIB_OBJECTS = $(filter-out build/cli/%,$(OBJECTS))

build/libaugment.a: $(LIB_OBJECTS)
	ar rcs $@.tmp $^
	mv $@.tmp $@

build/test_api: tests/integration/test_api.cpp include/cluster_augment/augment.hpp build/libaugment.a
	$(CXX) $(CXXFLAGS) $(FLAGS) -Iinclude -o $@ $< build/libaugment.a $(HDF5_LIBS)

.PHONY: test-api
test-api: cluster_augment build/test_api
	@mkdir -p build/api
	@printf '%s\n' '-5,11' '33,44' '-5,33' '99,11' '99,44' > build/api/edges
	@printf '%s\n' '-5,100' '11,100' '33,200' '44,200' '99,300' > build/api/clusters
	./cluster_augment dist --threads 2 --force --edgelist build/api/edges --clustering build/api/clusters --stats-dir build/api
	OMP_NUM_THREADS=2 ./build/test_api build/api

PYTHON ?= python3
.PHONY: test-hdf5 hdf5-libs
test-hdf5: test-api
	$(PYTHON) tests/integration/test_hdf5.py

hdf5-libs:
	@echo $(HDF5_LIBS)

UNIT_TESTS = $(patsubst tests/unit/%.cpp,build/unit/%,$(wildcard tests/unit/*.cpp))
.PHONY: test-unit
test-unit: $(UNIT_TESTS)
	@set -e; for test in $^; do echo "Running $$test"; OMP_NUM_THREADS=2 ./$$test; done

build/unit/%: tests/unit/%.cpp build/libaugment.a
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $(FLAGS) -UNDEBUG -Iinclude -Isrc -MMD -MP -o $@ $< build/libaugment.a

-include $(UNIT_TESTS:%=%.d)

.PHONY: benchmark-bfs
benchmark-bfs: build/benchmark-bfs
	./build/benchmark-bfs

build/benchmark-bfs: benchmarks/bfs.cpp build/bfs/bfs.o
	$(CXX) $(CXXFLAGS) $(FLAGS) -Isrc -o $@ $^
