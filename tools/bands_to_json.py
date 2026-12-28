"""Turn Sentinel-2 band grids into the JSON pixel records that the workflow reads.

    python tools/bands_to_json.py b11.npy b12.npy                      # one scene, writes bands.json
    python tools/bands_to_json.py b11.npy b12.npy b11_ref.npy b12_ref.npy site.json

The inputs are two-dimensional NumPy arrays of top-of-atmosphere reflectance on the same 20 m grid, cut to the site, or CSV files with one grid row per line. The optional third and fourth arrays are the bands of a plume-free reference date. The result is a list of records ``{"row": 0, "col": 0, "b11": 0.251, "b12": 0.223, "b11_ref": 0.250, "b12_ref": 0.224}``. Arrays are read with ``allow_pickle=False``, so a file cannot run code. The script needs Python and NumPy alone.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

NAMES = ("b11", "b12", "b11_ref", "b12_ref")


def read_grid(path: Path) -> np.ndarray:
    if path.suffix.lower() == ".npy":
        grid = np.load(path, allow_pickle=False)
    else:
        grid = np.loadtxt(path, delimiter=",", ndmin=2)
    if grid.ndim != 2:
        raise SystemExit(f"{path} holds an array of {grid.ndim} dimensions, and a band is a grid of two.")
    return grid.astype(float)


def main(arguments: list[str]) -> None:
    inputs = [Path(a) for a in arguments if not a.lower().endswith(".json")]
    outputs = [Path(a) for a in arguments if a.lower().endswith(".json")]
    if len(inputs) not in (2, 4) or len(outputs) > 1:
        raise SystemExit(__doc__)
    target = outputs[0] if outputs else Path("bands.json")
    grids = [read_grid(p) for p in inputs]
    if len({g.shape for g in grids}) > 1:
        raise SystemExit(f"The grids differ in size: {', '.join(str(g.shape) for g in grids)}.")
    if grids[0].size > 1_000_000:
        raise SystemExit(f"The grids hold {grids[0].size:,} pixels, and the workflow reads 1,000,000 at most. Cut them to the site.")
    if np.nanmax(grids[0]) > 2:
        raise SystemExit("The values look like digital numbers. Divide Sentinel-2 L1C values by 10,000 to get reflectance.")
    lines = []
    ny, nx = grids[0].shape
    for r in range(ny):
        for c in range(nx):
            record = {"row": r, "col": c}
            for name, g in zip(NAMES, grids):
                v = float(g[r, c])
                record[name] = round(v, 6) if np.isfinite(v) else None
            lines.append(json.dumps(record))
    target.write_text("[\n" + ",\n".join(lines) + "\n]\n", encoding="utf-8")
    print(f"{target}: {ny * nx:,} pixels, {ny} rows by {nx} columns, bands {', '.join(NAMES[: len(grids)])}")


if __name__ == "__main__":
    main(sys.argv[1:])
