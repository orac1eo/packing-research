"""Check the rational comparisons used in the angular occupancy proof."""

from fractions import Fraction as Q


def check(condition: bool) -> None:
    if not condition:
        raise ArithmeticError("Failed rational bound")


def check_bounds() -> None:
    rho, upper = Q("1.738"), Q("1.78")
    h_min, h_max = Q(".140"), Q(".144")
    check(1 / (4 * rho) < h_max and 1 / (4 * upper) > h_min)
    check(Q("1.856") ** 3 > 2 * Q("5.42") ** 2 * Q(".329") ** 2)
    check(2 * Q(".28256") * rho / (rho - Q(".04")) < Q(".58"))
    check(Q(".58") ** 3 < Q(".50") ** 2)
    check(Q(".09") ** 2 < Q(".28") * Q(".175") ** 2)
    check(upper / (1 + upper) < Q(".641") < Q(".801") ** 2)
    check(Q(".641") ** 2 < Q(".411") and h_max < Q(".38") ** 2)
    check((Q(".38") * Q(".411")) ** 2 < 8 * (Q(".46") - Q(".4005")) ** 2)
    check(upper < Q("1.335") ** 2 and Q(".3535") ** 2 < Q(1, 8))
    check(1 < 18 * (Q(".07") + Q(1, 6)) ** 2)
    check(3 * Q("1.335") * Q(".07") < Q(".5") * Q("1.6") * Q(".3535"))

    r, u, d = Q("2.043"), Q("2.045"), Q("1.698")
    check(4 < rho**2 + 1 < upper**2 + 1 < r**2)
    check(upper**2 < Q(".872") ** 2 * (1 + upper**2))
    check(Q(".872") + Q(".04") ** 2 / (4 * d) < Q(".87224"))
    check((u**2 - d**2 + 1) / (8 * d) < Q(".17"))
    check((Q(22, 7) / 8190) ** 2 / 2 < Q("1e-7"))
    check((1 - (1 - Q("1e-7")) ** 2) / (4 * d) < Q("3e-8"))
    a, b = Q(".510"), Q(".0152")
    check(1 - a**2 / 2 + a**4 / 24 - a**6 / 720 > Q(".87224") + Q(".17") * Q(".002") + Q("3e-8"))
    check(1 / (r + upper) - r * b**2 / 2 > Q(".2607"))
    check(u * b < Q(".12") * Q(".2607"))
    check(2 * Q(".002") * (12 * (a + b) - Q(44, 7)) > Q("66e-6"))
    check(Q("7.5") * 10 / (6 * 4095**2) + Q("105e-6") / Q("3.14") < Q(".000035"))
    check(Q("6.1") / Q("3.14") < Q("1.943"))
    low = Q("2.738")
    check(low**2 < Q("7.499965"))
    for row in [
        (".288", ".537", "7.6995", "2.7747"),
        (".282", ".5311", "7.70899", "2.7765"),
        (".2815", ".5306", "7.70978", "2.77661"),
    ]:
        ratio, root, square, target = map(Q, row)
        check(Q(".5") < (low - 1) * ratio and ratio < root**2)
        check(8 - Q("1.943") * ratio * root > square > target**2 + Q(".000035"))
        low = target
    check(low - Q("1e-9") > Q("2.7766"))


if __name__ == "__main__":
    check_bounds()
    print("All rational comparisons passed.")
