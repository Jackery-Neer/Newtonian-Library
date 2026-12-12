#!/usr/bin/env bash
# Compile examples and tests, then run all test suites. Override the compiler with CXX.

set -euo pipefail

cd "$(dirname "$0")"

CXX="${CXX:-clang++}"

CXXFLAGS=(-std=c++17 -Wall -Wextra -Wpedantic -O2 -I include)

mkdir -p build/tests

echo "== compiling examples =="
for src in examples/*.cpp; do
  [ -e "$src" ] || continue

  out="build/$(basename "${src%.cpp}")"

  echo "  $src -> $out"
  "$CXX" "${CXXFLAGS[@]}" "$src" -o "$out"
done

echo "== compiling and running tests =="
status=0
# Run all tests even if one fails; the exit status reports any failure.
for src in tests/*.cpp; do
  [ -e "$src" ] || continue
  out="build/tests/$(basename "${src%.cpp}")"
  echo "  $src -> $out"
  "$CXX" "${CXXFLAGS[@]}" "$src" -o "$out"
  "$out" || status=1
done

exit "$status"
