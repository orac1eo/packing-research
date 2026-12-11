"""Global search: basin hopping over local minima of the soft penalty model.

A move perturbs the current packing; the perturbed state is relaxed with the
penalty schedule of :mod:`semipack.relax`; the exact minimum-enclosing-circle
radius of the relaxed state is the search objective.  Every new best is
polished to strict feasibility, rounded to six decimals, scored with the frozen
official judge and checkpointed.
"""

from __future__ import annotations

import json
import math
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from . import fast
from .fast import candidate_clearance_c
from .geometry import PairTable, min_enclosing_circle
from .io import round_placements, state_from_placements, to_placements, write_candidate
from .model import N_SHAPES, pack, unpack
from .official import score_file
from .relax import al_polish, recenter, soft_relax

MOVES = ("kick", "reinsert", "flip", "shift")


@dataclass(frozen=True)
class SearchConfig:
    """Predeclared search configuration."""

    seed: int
    budget_s: float
    margin: float = 5e-6  # strict clearance margin of checkpointed candidates
    schedule: tuple[float, ...] = (1.0, 10.0, 100.0, 1000.0)
    maxiter: int = 100
    temperature: float = 0.004
    move_weights: tuple[float, ...] = (0.3, 0.4, 0.15, 0.15)  # kick, reinsert, flip, shift
    kick_max_shapes: int = 3
    kick_sigma: float = 0.35
    kick_angle: float = 0.8
    reinsert_candidates: int = 64
    reinsert_orientations: int = 24
    restart_after: int = 300  # non-improving steps before returning to the best
    polish_mu: float = 1e5
    polish_outer: int = 30
    polish_maxiter: int = 300
    init: str = "random"  # "random" or a path to a candidate JSON
    log_every: int = 100


@dataclass
class SearchState:
    """Mutable bookkeeping of one search run."""

    step: int = 0
    relaxations: int = 0
    evaluations: int = 0
    accepted: int = 0
    checkpoints: int = 0
    best_proxy: float = math.inf
    best_official: float = math.inf
    best_sha256: str = ""
    history: list[dict[str, object]] = field(default_factory=list)


def random_state(rng: np.random.Generator, n: int = N_SHAPES, radius: float = 2.6) -> np.ndarray:
    """Uniform random centres in a disk with random orientations."""
    r = radius * np.sqrt(rng.uniform(0.0, 1.0, n))
    a = rng.uniform(0.0, 2.0 * math.pi, n)
    P = np.column_stack([r * np.cos(a), r * np.sin(a)])
    TH = rng.uniform(-math.pi, math.pi, n)
    return pack(P, TH, radius + 0.6)


def proxy_radius(x: np.ndarray) -> float:
    """Exact enclosing-circle radius of a relaxed state."""
    P, TH, _ = unpack(x)
    return float(min_enclosing_circle(P, TH)[2])


# ---------------------------------------------------------------------------
# Moves
# ---------------------------------------------------------------------------


def move_kick(rng: np.random.Generator, P: np.ndarray, TH: np.ndarray, R: float, cfg: SearchConfig):
    """Displace and rotate one to three shapes."""
    k = int(rng.integers(1, cfg.kick_max_shapes + 1))
    idx = rng.choice(len(P), size=k, replace=False)
    P = P.copy()
    TH = TH.copy()
    P[idx] += rng.normal(0.0, cfg.kick_sigma, size=(k, 2))
    TH[idx] += rng.normal(0.0, cfg.kick_angle, size=k)
    return P, TH, R + 0.2


def move_flip(rng: np.random.Generator, P: np.ndarray, TH: np.ndarray, R: float, cfg: SearchConfig):
    """Turn one or two shapes by a half turn and nudge them."""
    k = int(rng.integers(1, 3))
    idx = rng.choice(len(P), size=k, replace=False)
    P = P.copy()
    TH = TH.copy()
    TH[idx] += math.pi * rng.choice([-1.0, 1.0], size=k)
    P[idx] += rng.normal(0.0, 0.1, size=(k, 2))
    return P, TH, R + 0.2


def move_shift(rng: np.random.Generator, P: np.ndarray, TH: np.ndarray, R: float, cfg: SearchConfig):
    """Exchange the centres of two shapes, keeping their orientations."""
    i, j = rng.choice(len(P), size=2, replace=False)
    P = P.copy()
    P[[i, j]] = P[[j, i]]
    return P, TH.copy(), R + 0.2


def move_reinsert(rng: np.random.Generator, P: np.ndarray, TH: np.ndarray, R: float, cfg: SearchConfig):
    """Move one shape into the largest void found by random sampling.

    Candidate centres are sampled in the container; for the best few centres a
    fan of orientations is scanned; the placement with the largest smallest
    clearance against the other shapes wins.
    """
    n = len(P)
    i = int(rng.integers(n))
    k = cfg.reinsert_candidates
    r = (R - 0.3) * np.sqrt(rng.uniform(0.0, 1.0, k))
    a = rng.uniform(0.0, 2.0 * math.pi, k)
    cand_P = np.column_stack([r * np.cos(a), r * np.sin(a)])
    cand_TH = rng.uniform(-math.pi, math.pi, k)
    clear = candidate_clearance_c(P, TH, i, cand_P, cand_TH)
    top = np.argsort(clear)[-3:]
    fan = np.linspace(-math.pi, math.pi, cfg.reinsert_orientations, endpoint=False)
    P2 = np.repeat(cand_P[top], len(fan), axis=0)
    TH2 = np.tile(fan, len(top))
    clear2 = candidate_clearance_c(P, TH, i, P2, TH2)
    best = int(np.argmax(clear2))
    Pn = P.copy()
    THn = TH.copy()
    Pn[i] = P2[best]
    THn[i] = TH2[best]
    return Pn, THn, R + 0.2


MOVE_FUNCS: dict[str, Callable] = {
    "kick": move_kick,
    "reinsert": move_reinsert,
    "flip": move_flip,
    "shift": move_shift,
}


def apply_move(rng: np.random.Generator, x: np.ndarray, cfg: SearchConfig) -> tuple[np.ndarray, str]:
    """Draw a move according to the configured weights and apply it."""
    P, TH, R = unpack(x)
    weights = np.asarray(cfg.move_weights, dtype=float)
    name = MOVES[int(rng.choice(len(MOVES), p=weights / weights.sum()))]
    P2, TH2, R2 = MOVE_FUNCS[name](rng, P, TH, R, cfg)
    return pack(P2, TH2, R2), name


# ---------------------------------------------------------------------------
# Checkpointing
# ---------------------------------------------------------------------------


def strict_candidate(x: np.ndarray, pairs: PairTable, cfg: SearchConfig) -> tuple[list[dict[str, float]], float]:
    """Polish a relaxed state to strict feasibility; return rounded placements."""
    xp, _ = al_polish(
        x, pairs, cfg.margin, mu=cfg.polish_mu, outer=cfg.polish_outer, maxiter=cfg.polish_maxiter, backend="c"
    )
    xr = recenter(xp)
    P, TH, _ = unpack(xr)
    placements = round_placements(to_placements(xr))
    radius = float(min_enclosing_circle(P, TH)[2])
    return placements, radius


def checkpoint(x: np.ndarray, pairs: PairTable, cfg: SearchConfig, state: SearchState, out_dir: Path) -> bool:
    """Polish, round, officially score and store a new incumbent.

    The polished state is first measured with the exact enclosing circle; the
    official judge is only invoked when that radius improves on the incumbent,
    which keeps the judge out of the inner loop.
    """
    placements, radius = strict_candidate(x, pairs, cfg)
    if radius >= state.best_official - 5e-10:
        return False
    tmp = out_dir / "candidate.tmp.json"
    digest = write_candidate(tmp, placements)
    result = score_file(tmp)
    if not result.valid or result.score is None or result.score >= state.best_official:
        tmp.unlink(missing_ok=True)
        return False
    tmp.replace(out_dir / "candidate.json")
    state.best_official = float(result.score)
    state.best_sha256 = digest
    state.checkpoints += 1
    (out_dir / "score.json").write_text(
        json.dumps(
            {
                "valid": bool(result.valid),
                "score": result.score,
                "mec": list(result.mec) if result.mec else None,
                "errors": list(result.errors),
                "candidate_sha256": digest,
                "step": state.step,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return True


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------


def run_search(cfg: SearchConfig, out_dir: str | Path, log: Callable[[str], None] = print) -> dict[str, object]:
    """Run one bounded basin-hopping search and return a summary."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(cfg.seed)
    pairs = PairTable.upper(N_SHAPES)
    state = SearchState()
    t0 = time.perf_counter()
    cpu0 = time.process_time()

    if cfg.init == "random":
        x = random_state(rng)
    else:
        x = state_from_placements(json.loads(Path(cfg.init).read_text(encoding="utf-8")))
    x, nfev = soft_relax(x, pairs, cfg.margin, cfg.schedule, cfg.maxiter, backend="c")
    state.evaluations += nfev
    state.relaxations += 1
    cur = proxy_radius(x)
    best_x = x.copy()
    state.best_proxy = cur
    stale = 0
    if checkpoint(x, pairs, cfg, state, out):
        log(f"step {0:5d}  proxy {cur:.6f}  official {state.best_official:.9f}  (initial)")

    while time.perf_counter() - t0 < cfg.budget_s:
        state.step += 1
        trial, move = apply_move(rng, x, cfg)
        trial, nfev = soft_relax(trial, pairs, cfg.margin, cfg.schedule, cfg.maxiter, backend="c")
        state.evaluations += nfev
        state.relaxations += 1
        r = proxy_radius(trial)
        if r < cur or rng.random() < math.exp((cur - r) / cfg.temperature):
            x = trial
            cur = r
            state.accepted += 1
        if r < state.best_proxy - 1e-7:
            state.best_proxy = r
            best_x = trial.copy()
            stale = 0
            if checkpoint(trial, pairs, cfg, state, out):
                log(
                    f"step {state.step:5d}  proxy {r:.6f}  official {state.best_official:.9f}"
                    f"  move {move}  t {time.perf_counter() - t0:.1f}s"
                )
        else:
            stale += 1
            if stale >= cfg.restart_after:
                x = best_x.copy()
                cur = state.best_proxy
                stale = 0
                log(f"step {state.step:5d}  restart from best proxy {cur:.6f}")
        if cfg.log_every and state.step % cfg.log_every == 0:
            official = f"{state.best_official:.9f}" if state.checkpoints else "-"
            log(
                f"step {state.step:5d}  cur {cur:.6f}  best proxy {state.best_proxy:.6f}"
                f"  official {official}  accepted {state.accepted}  t {time.perf_counter() - t0:.1f}s"
            )

    summary = {
        "config": asdict(cfg),
        "kernel": fast.kernel_name(),
        "steps": state.step,
        "relaxations": state.relaxations,
        "evaluations": state.evaluations,
        "accepted": state.accepted,
        "checkpoints": state.checkpoints,
        "best_proxy_radius": state.best_proxy,
        "best_official_radius": state.best_official if state.checkpoints else None,
        "best_candidate_sha256": state.best_sha256,
        "wall_s": time.perf_counter() - t0,
        "cpu_s": time.process_time() - cpu0,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
