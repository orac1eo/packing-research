"""Write replayable binary trees of integer bound splits and Farkas multipliers."""

import gzip
import time
from hashlib import sha256

import numpy as np
from box import CONTROL
from branch41 import LEADER, ROOT, Relaxation, begin, model, save, timing

OUT = ROOT / "r41a_proof"


class Tree(Relaxation):
    def __init__(self, a, b, deadline):
        super().__init__(a, b)
        self.deadline = deadline
        self.weight = np.ones(45)
        self.weight[[5]] = 25
        self.weight[[6, 7, 24, 25, 27, 28, 29, 33, 34]] = 4
        self.weight[[0, 1, 15, 16]] = 1.6
        self.tape = bytearray()

    def visit(self, lo, hi):
        if self.nodes % 128 == 0 and timing() > self.deadline:
            raise TimeoutError
        x, w = self.optimum(lo, hi)
        if w is not None:
            self.tape.append(255)
            self.tape.extend(w.astype("<i4").tobytes())
            return
        frac = np.abs(x[:-1] - np.rint(x[:-1]))
        if frac.max() < 1e-7:
            v = np.rint(x[:-1]).astype(np.int64)
            if (self.a @ v <= self.b).all():
                raise ValueError(v.tolist())
            if np.array_equal(lo, hi):
                self.tape.append(254)
                return
            j = np.argmax(hi - lo)
            pivot = (lo[j] + hi[j]) // 2
        else:
            j = (frac * self.weight).argmax()
            pivot = int(np.floor(x[j]))
        assert lo[j] <= pivot < hi[j]
        self.tape.extend([int(j), int(pivot + 7)])
        left = hi.copy()
        left[j] = pivot
        self.visit(lo, left)
        right = lo.copy()
        right[j] = pivot + 1
        self.visit(right, hi)


def prove(a, b, k, deadline, label):
    cpu = timing()
    search = Tree(a, b, deadline)
    r = {"widths": k.tolist(), "label": label}
    try:
        search.visit(-k, k)
        tree = OUT / f"{label}.bin.gz"
        data = gzip.compress(search.tape, compresslevel=2, mtime=0)
        tree.write_bytes(data)
        r.update(status="excluded", sha256=sha256(data).hexdigest(), bytes=len(data))
    except TimeoutError:
        r["status"] = "timeout"
    except ValueError as exc:
        r.update(status="admitted", witness=exc.args[0])
    r.update(nodes=search.nodes, cpu_s=timing() - cpu)
    save(OUT / f"{label}.json", r)
    print(label, r["status"], search.nodes, r["cpu_s"], flush=True)
    return r


def main():
    start, cpu = time.perf_counter(), timing()
    begin(
        OUT,
        163,
        "Exhaustive integer splits with exact dual sums",
        "Integer branching excludes every shell at the anchored centers and extends to unanchored centers.",
        window=7,
    )
    a, b, k = model(LEADER)
    c, d, _ = model(CONTROL)
    assert np.max(-d) <= 0 and np.array_equal(a, c)
    anchored = k.copy()
    anchored[[5, 6, 7, 33, 34]] = 0
    profiles = [
        ("anchored7", anchored, 35),
        ("relative5", k.clip(max=5), 42),
        ("relative6", k.clip(max=6), 53),
        ("relative7", k, 155),
    ]
    results = []
    for label, caps, limit in profiles:
        results.append(prove(a, b, caps, min(cpu + 160, timing() + limit), label))
        if results[-1]["status"] != "excluded":
            break
    save(
        OUT / "result.json",
        {"cases": results, "cpu_s": timing() - cpu, "wall_s": time.perf_counter() - start},
    )


if __name__ == "__main__":
    main()
