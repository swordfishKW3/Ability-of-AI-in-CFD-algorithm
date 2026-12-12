CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra -Wpedantic -fno-math-errno -fopenmp-simd
PYTHON ?= python3
CASES := wedge naca0012 flatplate rae2822
HEADERS := gas.hpp linear.hpp transport.hpp mix.hpp
REF ?= results/reference
REPEAT ?= 3

.PHONY: all test run benchmark reference plots
all: build/flow

build/flow: solver.cpp $(HEADERS)
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@

build/tests: tests.cpp $(HEADERS)
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@

build/%.mesh: mesh.py $(wildcard ../cases/*/*.su2 ../cases/*/*.cfg)
	$(PYTHON) mesh.py $*

run: build/flow $(CASES:%=build/%.mesh)
	set -e; for c in $(CASES); do build/flow build/$$c.mesh build/$$c; done

test: build/tests build/flow
	build/tests
	$(PYTHON) regression.py

reference:
	$(PYTHON) reference.py --repeat $(REPEAT) --out build/reference

benchmark: build/flow
	$(PYTHON) benchmark.py --repeat $(REPEAT) --reference $(REF)
	$(PYTHON) compare.py --source build/solver --reference $(REF)
	$(PYTHON) figures.py --source build/solver --reference $(REF)

plots:
	$(PYTHON) compare.py
	$(PYTHON) figures.py
