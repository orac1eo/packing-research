"""Test polygon-compatible subsets and both printed grid charts."""

import time

from cover43 import generate
from proof43 import BALL
from sweep43 import RUNS, SOURCES, load, save, start

from semipack.geometry import min_enclosing_circle

CENTER = RUNS / "r43b_centers"
OUT = RUNS / "r43b_area"
GRIDS = {
    "40": SOURCES["12"].parent / "round40_official.json",
    "41": RUNS / "r41d_s4113/rejected.json",
}
FILES = {**SOURCES, **{k: CENTER / f"{k}.json" for k in GRIDS}}


def centers():
    t, cpu = time.perf_counter(), time.process_time()
    start(
        CENTER,
        10,
        "The conflict graph can be tested at the numerical centers of both printed grids.",
        "Continuous minimum enclosing disk with stored decimal center",
        GRIDS.values(),
    )
    result = {}
    for k, path in GRIDS.items():
        z = load(path)
        x, y, r = min_enclosing_circle(z[:, :2], z[:, 2])
        save(CENTER / f"{k}.json", {"placements": z.tolist(), "center": [float(x), float(y)]})
        result[k] = {"center": [float(x), float(y)], "radius": float(r)}
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - t)
    save(CENTER / "result.json", result)


if __name__ == "__main__":
    centers()
    generate(OUT, FILES, BALL, 9, 11, 50)
