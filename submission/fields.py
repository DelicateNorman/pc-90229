"""Integer-valued Fourier triads compared to determinants on an 11^3 grid."""

import numpy as np
from itertools import product

rng = np.random.default_rng(2015)


def test(shell):
    modes = {}
    for k in product(range(-1, 2), repeat=3):
        if max(k) == min(k) == 0 or tuple(-u for u in k) in modes:
            continue
        if shell and sum(u * u for u in k) != 1:
            continue
        a, b = rng.integers(-3, 4, size=(2, 3))
        v = np.cross(k, a) + 1j * np.cross(k, b)
        assert np.dot(k, v) == 0
        modes[k] = v
        modes[tuple(-u for u in k)] = v.conj()

    X = D = adv = odd = 0
    N = 11
    G = np.zeros((N, N, N, 3, 3), dtype=complex)
    for k, v in modes.items():
        w = np.dot(k, k)
        X += w * np.vdot(v, v).real
        D += w**2 * np.vdot(v, v).real
        odd += w * np.vdot(v, -k[2] * np.cross(k, v))
        G[k] = 1j * np.outer(v, k)
        for p, u in modes.items():
            q = tuple(x - y for x, y in zip(k, p))
            if q in modes:
                adv -= w * 1j * np.dot(u, q) * np.vdot(v, modes[q])
    assert odd == 0 and adv.imag == 0
    # No alias into the zero frequency. Reconstruct the spatial derivatives.
    G = np.fft.ifftn(G, axes=(0, 1, 2), norm="forward")
    assert np.max(abs(G.imag)) < 1e-9
    S = (G.real + G.real.swapaxes(-1, -2)) / 2
    det = -4 * np.mean(np.linalg.det(S))
    assert abs(2 * np.mean((S * S).sum(axis=(-1, -2))) - X) < 1e-8
    cap = np.sqrt(4 * np.pi / 27) * X**0.75 * (D + 0.75 * X) ** 0.75
    assert abs(adv.real) <= cap and abs(det - adv.real) < 1e-8
    if shell:
        assert adv == 0
    return abs(det - adv.real), adv != 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    a = [test(k >= 48) for k in range(60)]
    assert sum(t for _, t in a) >= 40
    print(
        "60 fields, 12 first-shell cases, nonzero sign controls", sum(t for _, t in a)
    )
    print("maximum absolute determinant discrepancy", float(max(e for e, _ in a)))
