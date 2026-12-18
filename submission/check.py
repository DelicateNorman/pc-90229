"""Exact sign tests for the illustrative restart radii and horizons."""

from fractions import Fraction as F


def bracket(x, m):
    v = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(m))
    return sorted((v, v + (-1) ** m * x ** (2 * m + 1) / (2 * m + 1)))


# Machin formula with alternating remainders
p, q = bracket(F(1, 5), 15)
u, v = bracket(F(1, 239), 5)
lo, hi = 16 * p - 4 * v, 16 * q - 4 * u


def margin(s, force, M, pi, extra=0):
    # Strict sign after moving a required extra drop to the other side.
    x = M * M - force * s - extra
    assert x > 0
    return x**4 - (4 * pi / 27) ** 2 * s**6 * (M * M + 3 * s * s / 4) ** 3


def roots():
    for y, low in [
        ("1", "1.656"),
        ("2.035", "5.812"),
        ("3", "14.406"),
        ("10", "466.091"),
    ]:
        a, b = F(y), F(low)
        assert margin(a, a, b, lo) < 0 < margin(a, a, b + F(1, 1000), hi)
        print(
            "force",
            y,
            "root strictly between",
            low,
            "and",
            f"{float(b + F(1, 1000)):.3f}",
        )


def horizon():
    # At (16,3), six time units of decay, seventeen of averaging,
    # and two for the enstrophy drop.
    from math import factorial

    s = F(31, 10)
    assert sum(F(6**j, factorial(j)) for j in range(8)) > 256
    assert 10 + 17 * 9 < 17 * s * s
    assert margin(s, 3, F(16), hi, 3) > 0
    assert 2 * 2 * 3 > s * s
    assert margin(s, 3, F(15), lo, 0) < 0
    assert margin(F(32, 10), 3, F(16), lo, 0) < 0
    print("25-unit horizon; two invalid alternatives rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    roots()
    horizon()
