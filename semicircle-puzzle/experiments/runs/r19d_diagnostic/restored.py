"""Repeat the phase diagnostic after displacement in the two soft modes."""

import time

from r14a import mode_basis, restore
from tilt import constraints, make_model, np, scan, stresses

start = time.process_time()
m, _ = restore(make_model(), mode_basis(), np.array([450, 110, 0, 0]) * 1e-6)
a, _ = constraints(m, np.zeros(45))
w = stresses(a)
for k in [0, 21]:
    scan(k, m, a, w)
print("CPU", time.process_time() - start)
