"""Print angle derivatives of pressure-normalized active pairs."""

import time

from r13c_stress import constraints, make_model, np, stresses

t = time.process_time()
m = make_model()
P, factors = constraints(m, np.zeros(45))
w = stresses(P)
for k, (i, j) in enumerate(m.edges):
    print(
        k,
        i,
        j,
        "scale",
        round(float(factors[k]), 8),
        "tilts",
        round(float(P[k, 3 * i + 2]), 8),
        round(float(P[k, 3 * j + 2]), 8),
        "stress",
        round(float(w[k]), 5),
    )
print("CPU", time.process_time() - t)
