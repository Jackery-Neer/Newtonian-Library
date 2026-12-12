CXX      ?= clang++
COMMON_FLAGS := -std=c++17 -Wall -Wextra -Wpedantic -I include
CXXFLAGS := $(COMMON_FLAGS) -O2
BUILD_DIR := build

PREFIX ?= /usr/local
INCLUDE_DIR = $(if $(strip $(PREFIX)),$(PREFIX)/include,$(error PREFIX cannot be empty))

EXAMPLE_SRCS := $(wildcard examples/*.cpp)
EXAMPLE_BINS := $(patsubst examples/%.cpp,$(BUILD_DIR)/%,$(EXAMPLE_SRCS))
TEST_SRCS    := $(wildcard tests/*.cpp)
TEST_BINS    := $(patsubst tests/%.cpp,$(BUILD_DIR)/tests/%,$(TEST_SRCS))

# Every binary depends on every header (header-only library).
HEADERS := $(shell find include -name '*.hpp')

.PHONY: all examples tests check clean debug install uninstall

all: examples

examples: $(EXAMPLE_BINS)
tests:    $(TEST_BINS)

$(BUILD_DIR)/%: examples/%.cpp $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD_DIR)/tests/%: tests/%.cpp tests/test_util.hpp $(HEADERS) | $(BUILD_DIR)/tests
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD_DIR) $(BUILD_DIR)/tests:
	mkdir -p $@

check: tests
	@for t in $(TEST_BINS); do "$$t" || exit 1; done
	@echo "All tests passed."

clean:
	rm -rf build

# Keep sanitizer builds separate from optimized binaries and generated CSVs.
debug:
	$(MAKE) BUILD_DIR="$(BUILD_DIR)/debug" CXXFLAGS="$(COMMON_FLAGS) -g -O0 -fsanitize=address,undefined" examples check

install:
	mkdir -p "$(INCLUDE_DIR)"
	cp -R include/newton "$(INCLUDE_DIR)/"

uninstall:
	rm -rf "$(INCLUDE_DIR)/newton"
