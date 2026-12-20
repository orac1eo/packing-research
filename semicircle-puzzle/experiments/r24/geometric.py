"""Recheck every relaxed leaf in physical coordinates before radius testing."""

from collections import Counter

from corner import Corner, np

from semipack.caps import ContactPatches


def check_angles(trial, pairs):
    """Try adjacent signed angle choices if only contacts of body 8 fail."""
    patches = ContactPatches(trial, pairs, 0.000006)
    areas = patches.areas(trial)
    if areas.max() <= 1e-6:
        return trial, areas, 0
    other = (pairs.i != 8) & (pairs.j != 8)
    if np.any(areas[other] > 1e-6):
        return None, areas, 0
    for dt in (1, -1, 2, -2, 3, -3):
        variant = trial.copy()
        variant[8, 2] += dt * 1e-6
        if abs(variant[8, 2]) > np.pi:
            continue
        adjusted = patches.areas(variant)
        if adjusted.max() <= 1e-6:
            return variant, adjusted, dt
    return None, areas, None


class Geometric(Corner):
    def __init__(self, *args):
        super().__init__(*args)
        self.rechecks = Counter()
        self.nearest = None

    def select(self, slack, tolerance):
        self.predicted = super().select(slack, tolerance)
        return np.ones(len(slack), dtype=bool)

    def candidates(self, anchor, *args, **kwargs):
        for branch, n, raw, trials in super().candidates(anchor, *args, **kwargs):
            feasible = []
            for j, p in enumerate(trials):
                q, areas, change = check_angles(p, self.model.pairs)
                self.rechecks["checked"] += 1
                self.rechecks["predicted"] += int(self.predicted[j])
                if change != 0:
                    self.rechecks["angular_trials"] += 1
                if q is None:
                    self.rechecks[f"worst_{areas.argmax()}"] += 1
                    gap = float(areas.max() - 1e-6)
                    if self.nearest is None or gap < self.nearest["excess_area"]:
                        self.nearest = {
                            "anchor": anchor.tolist(),
                            "branch": branch,
                            "excess_area": gap,
                            "worst_pair": int(areas.argmax()),
                        }
                    continue
                self.rechecks["recovered"] += int(not self.predicted[j])
                self.rechecks["angle_repairs"] += int(change != 0)
                feasible.append(q)
            yield branch, n, raw, feasible

    def diagnostics(self):
        return super().diagnostics() | {
            "rechecks": dict(self.rechecks),
            "nearest_rejection": self.nearest,
        }
