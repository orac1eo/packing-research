"""Map a nonnegative core slack budget back to relative center offsets."""

from project import Profile, np

ROWS = [3, 4, 5, 7, 21, 23, 30, 31, 33, 38, 39]
COLS = [6, 7, 24, 25, 27, 28, 29, 33, 34, 45, 46]


def vertices(g, radius, budget):
    P = np.linalg.inv(g.a[ROWS][:, COLS])
    b = g.b[ROWS]
    b[6:] += radius
    V = (P @ b)[:, None] - P / g.w[ROWS] * budget
    return V


if __name__ == "__main__":
    V = vertices(Profile(320, 0.54, 0.007, 825), 0.374, 0.15)
    print(np.round(V, 3))
    normal = np.array([[0.942313865, 0.334730608], [0.334730608, -0.942313865]])
    print("p9c", np.round(normal @ V[4:6], 3))
    for i in [0, 2, 7]:
        print(i, "relative to p9", np.round(V[i : i + 2] - V[4:6], 2))
