"""Basin hopping in the official-tolerance landscape (post-hoc round-1 addition).

The search objective is the radius of a state after the tolerance polish of
:mod:`semipack.tolerance` with a fixed number of rounds and no judge call.
Every new best is re-polished with judge verification, and only officially
valid six-decimal candidates are checkpointed.
"""

from __future__ import annotations

import json
import math
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from .geometry import PairTable
from .io import state_from_placements, to_placements, write_candidate
from .lattice import refine_official, repair_official
from .model import unpack
from .search import SearchConfig, move_kick
from .tolerance import AREA_TOL, DEFAULT_TARGET, official_score, tolerance_polish


@dataclass(frozen=True)
class ToleranceHopConfig:
    """Configuration of a tolerance-landscape hop."""

    seed: int
    budget_s: float
    rounds: int = 14  # fast proxy polish, no judge call
    verify_rounds: int = 26  # checkpoint polish with judge verification
    temperature: float = 1e-5
    kick_sigma: float = 0.2
    kick_angle: float = 0.5
    kick_max_shapes: int = 2
    target: float = DEFAULT_TARGET  # official area target of every polish
    repair_sweeps: int = 12  # grid repair of a state whose rounding broke the tolerance
    refine_sweeps: int = 20  # grid descent after a successful repair
    log_every: int = 10


def tolerance_hop(
    x0: np.ndarray,
    pairs: PairTable,
    cfg: ToleranceHopConfig,
    out_dir: str | Path,
    log: Callable[[str], None] = print,
) -> dict[str, object]:
    """Hop between tolerance-polished local minima; checkpoint valid candidates."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(cfg.seed)
    kick_cfg = SearchConfig(
        seed=cfg.seed,
        budget_s=cfg.budget_s,
        kick_sigma=cfg.kick_sigma,
        kick_angle=cfg.kick_angle,
        kick_max_shapes=cfg.kick_max_shapes,
    )
    t0 = time.perf_counter()
    res = tolerance_polish(x0, pairs, target=cfg.target, rounds=cfg.rounds, verify=False)
    x = res.state
    cur = res.radius
    best_proxy = cur
    best_official = math.inf
    best_sha = ""
    trials = 0
    accepted = 0
    checkpoints = 0

    def checkpoint(state: np.ndarray) -> None:
        nonlocal best_official, best_sha, checkpoints
        checked = tolerance_polish(state, pairs, target=cfg.target, rounds=cfg.verify_rounds, verify=True)
        placements, score = checked.placements, checked.score
        if placements is None:
            # Six-decimal rounding pushed a pair over the tolerance: project the last polished
            # state onto the grid and descend under the official criterion.
            repaired, info = repair_official(to_placements(checked.state), max_sweeps=cfg.repair_sweeps, seed=0)
            if float(info["max_official_area"]) <= AREA_TOL:
                refined, _ = refine_official(repaired, max_sweeps=cfg.refine_sweeps, seed=0)
                result = official_score(refined)
                if result.valid and result.score is not None:
                    placements, score = refined, float(result.score)
        if placements is None or score >= best_official:
            return
        tmp = out / "candidate.tmp.json"
        digest = write_candidate(tmp, placements)
        tmp.replace(out / "candidate.json")
        best_official, best_sha, checkpoints = score, digest, checkpoints + 1
        (out / "score.json").write_text(
            json.dumps(
                {
                    "valid": True,
                    "score": score,
                    "candidate_sha256": digest,
                    "trial": trials,
                    "max_official_area": float(checked.areas.max()),
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        log(f"trial {trials:4d}  proxy {cur:.9f}  official {best_official:.9f}  t {time.perf_counter() - t0:.1f}s")

    checkpoint(x)
    while time.perf_counter() - t0 < cfg.budget_s:
        trials += 1
        P, TH, R = unpack(x)
        P2, TH2, R2 = move_kick(rng, P, TH, R, kick_cfg)
        trial = np.concatenate([P2[:, 0], P2[:, 1], TH2, [R2]])
        res = tolerance_polish(trial, pairs, rounds=cfg.rounds, verify=False)
        r = res.radius
        if r < cur or rng.random() < math.exp((cur - r) / cfg.temperature):
            x, cur = res.state, r
            accepted += 1
        if r < best_proxy - 1e-7:
            best_proxy = r
            checkpoint(res.state)
        if cfg.log_every and trials % cfg.log_every == 0:
            official = f"{best_official:.9f}" if checkpoints else "-"
            log(
                f"trial {trials:4d}  cur {cur:.9f}  best proxy {best_proxy:.9f}"
                f"  official {official}  accepted {accepted}  t {time.perf_counter() - t0:.1f}s"
            )

    summary = {
        "config": asdict(cfg),
        "trials": trials,
        "accepted": accepted,
        "checkpoints": checkpoints,
        "best_proxy_radius": best_proxy,
        "best_official_radius": best_official if checkpoints else None,
        "best_candidate_sha256": best_sha,
        "wall_s": time.perf_counter() - t0,
        "cpu_s": time.process_time(),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def state_from_candidate(path: str | Path) -> np.ndarray:
    """Load a six-decimal candidate as a centred state."""
    return state_from_placements(json.loads(Path(path).read_text(encoding="utf-8")))
