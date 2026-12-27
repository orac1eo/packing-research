"""Check absolute width seven via an enlarged relative-coordinate box."""

import gzip
import time
from hashlib import sha256

import numpy as np
from branch41 import LEADER, ROOT, begin, model, save, timing
from prove41 import Tree

OUT = ROOT / "r41a_absolute"


def translated(a, b, k, width):
    """Return rows after changing origins to preserve the split byte range."""
    assert 4 <= width <= 7
    caps = k.clip(max=width)
    caps.reshape(-1, 3)[:, :2] *= 2
    offset = np.maximum(0, caps - 7)
    rhs = b + a @ offset
    assert (10**6 + len(rhs)) * int(np.max(abs(rhs) + 21 * abs(a).sum(axis=1))) < 2**63
    return rhs, offset - caps, offset + caps


def main():
    start, cpu = time.perf_counter(), timing()
    begin(
        OUT,
        130,
        "Wider relative domain enclosing an absolute box",
        "The verified dual trees can close the seven-step absolute box.",
        fallback_width=4,
    )
    a, b, k = model(LEADER)
    results = []
    for width, budget in [(7, 96), (4, 126)]:
        rhs, lo, hi = translated(a, b, k, width)
        search = Tree(a, rhs, cpu + budget)
        record = {"width": width, "label": f"absolute{width}"}
        try:
            search.visit(lo, hi)
            blob = gzip.compress(search.tape, compresslevel=2, mtime=0)
            (OUT / f"absolute{width}.bin.gz").write_bytes(blob)
            record.update(status="excluded", sha256=sha256(blob).hexdigest(), bytes=len(blob))
        except TimeoutError:
            record.update(status="timeout")
        except ValueError as exc:
            record.update(status="admitted", shifted_witness=exc.args[0])
        record.update(nodes=search.nodes, cumulative_cpu=timing() - cpu)
        print(record, flush=True)
        results.append(record)
        save(OUT / f"absolute{width}.json", record)
        if record["status"] == "excluded":
            break
    save(
        OUT / "result.json",
        {"cases": results, "cpu_s": timing() - cpu, "wall_s": time.perf_counter() - start},
    )


if __name__ == "__main__":
    main()
