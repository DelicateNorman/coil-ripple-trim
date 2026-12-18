"""Independent checks of the kernel, normalization, and current requirements."""

import numpy as np
from scipy.integrate import quad
from scipy.special import iv, kv
from flint import arb, arb_mat, ctx

ctx.prec = 256
ncoils = 31
m = 15


def currents(alternate):
    x = []
    for j in range(-m, m + 1):
        shift = arb(1) / 25 if j else arb(0)
        if j < 0:
            shift = -shift
        if alternate and (j % 2):
            shift = -shift
        x.append((j + shift) * 2 * arb.pi() / ncoils)
    rows = [[arb(1)] * ncoils]
    for n in range(1, m + 1):
        rows.append([(n * u).sin() for u in x])
        rows.append([(n * u).cos() for u in x])
    a = arb_mat(rows)
    rhs = arb_mat(ncoils, 1, [ncoils] + [0] * (2 * m))
    w = a.solve(rhs)
    assert (a * w).contains(rhs)
    vals = w.entries()
    lo, hi = min(vals), max(vals)
    print("alternating" if alternate else "outward", lo.str(14), hi.str(14))
    if alternate:
        assert arb("0.69726") < w[m, 0] < arb("0.69727")
    else:
        assert all(arb("0.946") < u < arb("1.057") for u in vals)


def ring():
    # Axial Fourier transform of the Biot-Savart radial field, angular integral.
    for n in [1, 2, 7, 15, 31, 64]:

        def angular(th):
            c = np.cos(th)
            return c * kv(0, n * np.sqrt(1.25 - c))

        val = n / np.pi * quad(angular, 0, np.pi, epsabs=1e-32, epsrel=1e-12)[0]
        expected = n * kv(1, n) * iv(1, n / 2)
        err = abs(1 - val / expected)
        print("ring", n, f"{val:.11g}", f"relative difference {err:.1e}")
        assert err < 1e-11


def kernel(N, R):
    # Evaluate the odd Fourier series via periodized coefficients.
    m = N // 2
    theta = 2 * np.pi * np.fft.fftfreq(N)
    freq = np.sign(theta) * np.minimum(abs(theta), (R - 1) * (np.pi - abs(theta)))
    target = np.fft.ifft(1j * freq)
    h = np.arange(-m, m + 1)
    js = np.arange(-140, 141)[:, None] * N + h
    a = np.where(js % 2, -1, 1) * np.sinc(js / R) / np.where(js, js, 1)
    a[js == 0] = 0
    delta = np.max(abs(a.sum(axis=0) - target[h]))
    # Two tails bounded by integral test with |d_k| <= R/(pi k^2).
    assert delta < 2 * R / (np.pi * N * N * 139) + 1e-13
    print("periodized", N, R, f"{delta:.2e}")
    # Check frequency support in the many-center obstruction.
    width = R // 32
    K = (N * (R - 1)) // (2 * R)
    gap = abs(np.angle(np.exp(1j * (np.pi + 8 * width * theta[h[abs(h) > K]]))))
    assert min(gap) >= 0.75 * np.pi - 1e-11


if __name__ == "__main__":
    currents(False)
    currents(True)
    ring()
    for N, R in [(513, 96), (1025, 160), (3889, 256), (8193, 1024)]:
        kernel(N, R)
