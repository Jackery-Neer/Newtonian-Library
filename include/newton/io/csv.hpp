#pragma once
// newton/io/csv.hpp — plain-text CSV export for trajectories and generic data.
// Values are written with printf "%.12g".

#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include <newton/core/particle.hpp>
#include <newton/core/trajectory.hpp>

namespace newton::io {

/// Write a Trajectory to CSV: header "t,x,y,z,vx,vy,vz", one row per sample.
/// @param path path to the file to create/overwrite
/// @param traj trajectory to write
/// @returns false if the file could not be opened or closed cleanly; true on success
[[nodiscard]] inline bool write_csv(const std::string& path, const Trajectory& traj) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (f == nullptr) return false;

    std::fprintf(f, "t,x,y,z,vx,vy,vz\n");
    for (const State& s : traj.states) {
        std::fprintf(f, "%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
                     s.t, s.r.x, s.r.y, s.r.z, s.v.x, s.v.y, s.v.z);
    }

    return std::fclose(f) == 0;
}

/// Generic column-oriented CSV: header row from column_names, then one row per entry
/// of `rows` (each should have as many values as there are columns; a mismatch is
/// written as is, not truncated).
/// @param path          path to the file to create/overwrite
/// @param column_names  CSV header, one entry per column
/// @param rows          one inner vector per output row
/// @returns false if the file could not be opened or closed cleanly; true on success
[[nodiscard]] inline bool write_csv(const std::string& path,
                                    const std::vector<std::string>& column_names,
                                    const std::vector<std::vector<double>>& rows) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (f == nullptr) return false;

    for (std::size_t i = 0; i < column_names.size(); ++i) {
        std::fprintf(f, "%s%s", column_names[i].c_str(),
                     (i + 1 < column_names.size()) ? "," : "\n");
    }
    for (const std::vector<double>& row : rows) {
        for (std::size_t i = 0; i < row.size(); ++i) {
            std::fprintf(f, "%.12g%s", row[i], (i + 1 < row.size()) ? "," : "\n");
        }
    }

    return std::fclose(f) == 0;
}

}  // namespace newton::io
