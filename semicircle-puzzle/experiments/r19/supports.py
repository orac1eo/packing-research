"""Check which coordinates are genuinely mobile in the existing winning frame."""

import json
import time

from pilot import BASE, POOL
from slices import Slices, np

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle


def main():
    start, cpu = time.perf_counter(), time.process_time()
    g = Slices(450, 0.008, 900)
    poses = np.array([list(p.values()) for p in json.loads(BASE.read_bytes())])
    results = []
    for bound in (2.948526932, 2.948526945, 2.948526965, 2.948526985):
        target = (bound - g.model.state.radius) * 1e6
        seen = set()
        stats = []
        for branch, n, raw, trials in g.candidates(np.load(POOL)[37611], target, 0.088, 1500000, 3):
            accepted = 0
            for y in trials:
                areas = ContactPatches(y, g.model.pairs, 1e-7).areas(y)
                if areas.max() > 1e-6:
                    continue
                r = min_enclosing_circle(y[:, :2], y[:, 2])[2]
                if r > bound:
                    continue
                k = tuple(np.rint((y[5, :2] - poses[5, :2]) * 1e6).astype(int).tolist())
                seen.add(k)
                accepted += 1
            stats.append([branch, n, raw, len(trials), accepted])
        results.append({"target": bound, "center5_offsets": sorted(seen), "branches": stats})
    print(
        json.dumps(
            {
                "frames": results,
                "cpu_s": time.process_time() - cpu,
                "wall_s": time.perf_counter() - start,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
