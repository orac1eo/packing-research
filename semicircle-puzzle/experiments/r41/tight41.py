"""Test the larger relative box at a radius just below the actual support."""

import gzip
import json
import time
from hashlib import sha256
from pathlib import Path

import tilt34
from _ledger import now_utc
from box import poses
from branch41 import CUTS, OLD, ROOT, SLOPES, digest, model, save, timing
from check41 import validate
from prove41 import Tree

OUT = ROOT / "r41d_tight"
TARGETS = ["2.94852693159900", "2.94852693150"]


def recheck(target, blob):
    a, b, k = model(target, verify=True)
    p = poses(OLD)
    for i, j, g, rhs, minimum, _ in json.loads(SLOPES.read_bytes())["cases"]["0"]:
        assert (i, j) == (0, 3)
        assert tilt34.check(p[i], p[j], g, rhs) == minimum > 2 * 10**46
    return validate(gzip.decompress(blob), a.tolist(), b.tolist(), k.tolist())


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    if OUT.exists():
        r = json.loads((OUT / "result.json").read_bytes())
        if "sha256" not in r:
            print("No exclusion certificate", r["cases"])
            return
        blob = (OUT / "tight.bin.gz").read_bytes()
        assert sha256(blob).hexdigest() == r["sha256"]
        assert recheck(r["target"], blob) == r["nodes"]
        print("Verified", r["target"], r["nodes"])
        return
    OUT.mkdir()
    start, cpu = time.perf_counter(), timing()
    files = [
        OLD,
        CUTS,
        SLOPES,
        Path("experiments/r41/tight41.py"),
        *sorted(Path("experiments/r41a").glob("*.py")),
    ]
    save(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "targets": TARGETS,
            "budget_cpu_s": 90,
            "method": "Parametric relative seven support bound",
            "hypothesis": "The local exclusion persists almost up to the true incumbent radius.",
            "inputs": {str(p): digest(p) for p in files},
        },
    )
    result = {"cases": []}
    for target in TARGETS:
        a, b, k = model(target)
        tree = Tree(a, b, cpu + 62)
        case = {"radius": target}
        result["cases"].append(case)
        try:
            tree.visit(-k, k)
        except TimeoutError:
            case.update(nodes=tree.nodes, status="timeout")
            break
        except ValueError as e:
            case.update(nodes=tree.nodes, status="relaxation witness", vector=e.args[0])
            continue
        blob = gzip.compress(tree.tape, compresslevel=2, mtime=0)
        (OUT / "tight.bin.gz").write_bytes(blob)
        case.update(nodes=tree.nodes, status="excluded")
        result.update(target=target, sha256=sha256(blob).hexdigest(), nodes=tree.nodes)
        print("Replaying", target, tree.nodes, timing() - cpu, flush=True)
        assert recheck(target, blob) == tree.nodes
        break
    result.update(cpu_s=timing() - cpu, wall_s=time.perf_counter() - start)
    save(OUT / "result.json", result)
    print(result)


if __name__ == "__main__":
    main()
