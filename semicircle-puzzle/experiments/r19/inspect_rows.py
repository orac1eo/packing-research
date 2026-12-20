"""Display the fixed and moving rows of the integer correction."""

from pose import FREE
from project import Profile, np

g = Profile(300, 0.5, 0.008, 700)
print(g.model.state.radius)
for i, row in enumerate(g.a):
    label = g.model.edges[i] if i < 30 else g.model.wall_ids[i - 30]
    free = [(int(z), round(float(row[z]), 6)) for z in FREE if abs(row[z]) > 1e-9]
    print(i, label, round(g.w[i], 5), np.round(g.coef[:, i] * 1e6, 4), free)
print("sing", np.linalg.svd(g.fit[:, FREE], compute_uv=False))
