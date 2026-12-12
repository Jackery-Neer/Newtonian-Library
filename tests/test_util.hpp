#pragma once
// A failed check is recorded and printed. report() gives the exit code.

#include <newton/core/vec3.hpp>

#include <cmath>
#include <cstdio>

namespace newton_test {

inline int checks_run = 0;
inline int failures = 0;

// Rotate the planar velocity by 90 degrees. The force does no work since F·v = 0.
[[nodiscard]] inline newton::Vec3 perpendicular_force(double, const newton::Vec3&, const newton::Vec3& v) {
    return {v.y, -v.x, 0.0};
}

/// True if a and b agree to `tol`, absolutely (diff <= tol, needed near 0) or
/// relatively (diff <= tol * max(|a|,|b|), needed for large values).
[[nodiscard]] inline bool close(double a, double b, double tol) {
    if (!std::isfinite(a) || !std::isfinite(b)) return a == b;
    const double diff = std::fabs(a - b);
    if (diff <= tol) return true;  // absolute test
    const double scale = std::fmax(std::fabs(a), std::fabs(b));
    return diff <= tol * scale;  // relative test
}

/// Component-wise close() for any type with public .x/.y/.z members.
template <class V>
[[nodiscard]] inline bool close_vec3(const V& a, const V& b, double tol) {
    return close(a.x, b.x, tol) && close(a.y, b.y, tol) && close(a.z, b.z, tol);
}

inline void record(bool ok, const char* expr, const char* file, int line) {
    ++checks_run;
    if (!ok) {
        ++failures;
        std::printf("  FAIL %s:%d  %s\n", file, line, expr);
    }
}

/// Call at the end of main() and return its value: 0 iff every check passed.
[[nodiscard]] inline int report(const char* suite) {
    std::printf("%s: %d checks, %d failed\n", suite, checks_run, failures);
    return failures == 0 ? 0 : 1;
}

}  // namespace newton_test

// NT_CHECK(cond): record cond, printing its source text on failure. Non-fatal, so one run reports
// every failure. NT_CLOSE / NT_CLOSE_VEC3 do the same with close() / close_vec3().
#define NT_CHECK(...) ::newton_test::record((__VA_ARGS__), #__VA_ARGS__, __FILE__, __LINE__)

#define NT_CLOSE(a, b, tol)                                                       \
    ::newton_test::record(::newton_test::close((a), (b), (tol)), #a " ~= " #b, __FILE__, \
                          __LINE__)

#define NT_CLOSE_VEC3(a, b, tol)                                                       \
    ::newton_test::record(::newton_test::close_vec3((a), (b), (tol)), #a " ~= " #b, __FILE__, \
                          __LINE__)
