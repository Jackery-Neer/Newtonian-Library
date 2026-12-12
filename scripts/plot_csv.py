#!/usr/bin/env python3
"""scripts/plot_csv.py: quick-look plotting for newton's CSV output.

Usage:
    python3 scripts/plot_csv.py build/foo.csv [xcol ycol...]

With no column names, plot the remaining columns against the first column.
When a "series" column is present and is not an axis, draw each series separately.

    python3 scripts/plot_csv.py build/projectile_drag.csv x y

If matplotlib is not installed, prints the available column names and exits cleanly.
"""

import csv
import sys


def main() -> int:
    if len(sys.argv) < 2:
        print("usage: python3 scripts/plot_csv.py <path.csv> [xcol ycol...]", file=sys.stderr)
        return 1

    path = sys.argv[1]
    extra_cols = sys.argv[2:]

    try:
        with open(path, newline="") as f:
            reader = csv.reader(f)
            header = next(reader)
            rows = [[float(v) for v in row] for row in reader if row]
    except FileNotFoundError:
        print(f"error: no such file: {path}", file=sys.stderr)
        return 1
    except (StopIteration, ValueError) as exc:
        print(f"error: could not parse {path} as a newton CSV: {exc}", file=sys.stderr)
        return 1

    if not header or not rows:
        print(f"{path}: no data to plot", file=sys.stderr)
        return 1

    if any(len(row) != len(header) for row in rows):
        print(f"{path}: row length does not match the header", file=sys.stderr)
        return 1

    if extra_cols:
        xcol, *ycols = extra_cols
    else:
        xcol, ycols = header[0], header[1:]

    for name in [xcol, *ycols]:
        if name not in header:
            print(f"error: no column named '{name}' in {path} (have: {', '.join(header)})", file=sys.stderr)
            return 1
    if not ycols:
        print(f"error: need at least one y column (have: {', '.join(header)})", file=sys.stderr)
        return 1

    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed -- skipping the plot.")
        print("install it with: pip install matplotlib")
        print(f"columns available in {path}: {', '.join(header)}")
        return 0

    groups = {None: rows}
    if "series" in header and "series" not in [xcol, *ycols]:
        series_index = header.index("series")
        groups = {}
        for row in rows:
            groups.setdefault(row[series_index], []).append(row)

    fig, ax = plt.subplots()
    x_index = header.index(xcol)
    for series, points in groups.items():
        x = [row[x_index] for row in points]
        for name in ycols:
            y_index = header.index(name)
            label = name if series is None else f"{name} (series {series:g})"
            ax.plot(x, [row[y_index] for row in points], label=label)
    ax.set_xlabel(xcol)
    ax.set_ylabel(ycols[0] if len(ycols) == 1 else "value")
    ax.set_title(path)
    ax.legend()
    ax.grid(True, alpha=0.3)
    plt.show()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
