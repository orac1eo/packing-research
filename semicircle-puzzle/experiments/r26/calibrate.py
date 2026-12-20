import time

from bounds26 import F, np, system
from scipy.optimize import linprog

start = time.process_time()
for f in (0, 172, 229, 345):
    a, b, k = system(f)
    k[5] = 0
    widths = []
    for i in np.flatnonzero(k):
        w = sum(
            -linprog(s * np.eye(45)[i], a / F, b / F, bounds=list(zip(-k, k))).fun for s in [1, -1]
        )
        widths.append((round(w, 4), i))
    print(f, sorted(widths)[:15])
print(time.process_time() - start)
