"""Diagnostics on finite arrays and checks of the interval implementation."""

import math

import numpy as np
import verify
from flint import arb as R


def sites(N):
    J = math.floor(math.pi * math.sqrt(N) / 8)
    out = []
    for sign in (1, -1):
        count = 0
        for j in range(1, J + 1):
            target = N * math.sin(math.pi * j / (4 * J)) ** 2
            endpoint = math.ceil(target - 0.5)
            if j == 1:
                endpoint = 5
            if j == J:
                endpoint = N // 2 if sign == 1 else N - N // 2
            b = 1 - (count + endpoint) / N
            z = b + (4 * b / 3 + 2 * b * (1 - b * b)) / N
            if j == 1:
                z = 1 - 3.6 / N
            if j == 2:
                z = 1 - 20.2 / N
            assert 1 - 2 * endpoint / N < z < 1 - 2 * count / N
            out.append((sign * z, endpoint - count))
            count = endpoint
    z, m = zip(*sorted(out, reverse=True))
    assert sum(m) == N and min(m) >= 5 and len(set(z)) == 2 * J
    return np.array(z), np.array(m)


def means(z, m, t):
    J = (
        ((1 - t) / (1 + t)) ** 2
        * ((3 * t * t + 12 * t + 15) * z * z + 4 * (t + 4) * z + 3 - 4 * t - t * t)
        / 8
    )
    d = np.maximum(z - t, 0) / (1 - t * t)
    J += -4 * d + 12 * t * d * d
    B = (1 + t * z) ** 2 / 4 + (1 - z * z) * (1 - t * t) / 8
    return m @ J, m @ (B - 1 / 3)


def direct(z, m, t, phi):
    # Cartesian projection of each individual antenna.
    p = np.repeat(z, m)
    a = (np.arange(len(p)) - np.repeat(np.cumsum(m) - m, m)) * 2 * np.pi / np.repeat(
        m, m
    ) - phi
    X = np.sqrt(1 - p * p) * np.cos(a)
    Y = np.sqrt(1 - p * p) * np.sin(a)
    q = np.sqrt(1 - t * t)
    v = t * X - q * p + 1j * Y
    F = (v / np.abs(v)) ** 2 * (1 + q * X + t * p) / 2
    return np.sum(F**2), np.sum(np.abs(F) ** 2 - 1 / 3)


def fourier(z, m, t, phi):
    sign = np.where(t >= z, 1, -1)
    x = sign * (np.arctanh(t) - np.arctanh(z))
    ind = x > 0
    q = np.exp(-m * (x + 1j * sign * phi))
    q = q[ind]
    x = x[ind]
    e = 4 * m[ind] * np.sinh(x) ** 2 * (1 - z[ind] ** 2) / (1 - t * t) * q / (1 - q)
    return np.sum(e * (m[ind] / (1 - q) - 1 / np.tanh(x) - 2 * sign[ind] * t))


def antennas():
    worst = 0
    count = 0
    for N in (4097, 16000, 65001, 160002):
        z, m = sites(N)
        for t in (0.12, 0.5, 0.91, z[2], z[1] - 1e-6, z[0] + 1e-6, 1 - 1e-6):
            for phi in (0.012871, 1.2456):
                h, trace = means(z, m, t)
                a, b = direct(z, m, t, phi)
                worst = max(worst, abs(a - h - fourier(z, m, t, phi)), abs(b - trace))
                count += 1
    assert worst < 1e-7
    print(count, "direct comparisons below 1e-7")


def limits():
    for N in (10**5 + 3, 10**7 + 1, 10**9 + 7):
        z, m = sites(N)
        errs = np.zeros(3)
        for Y in (0.5, 5, 11, 25, 30, 61):
            t = 1 - 2 * Y / N
            h, T = means(z, m, t)
            d = np.array([1.8, 10.1, 76 / 3, 148 / 3, 244 / 3])
            u = np.minimum(1, d / Y)
            H = np.array([5, 11, 20, 28, 36]) @ ((1 - u) * (1 - 3 * u))
            errs[0] = max(errs[0], abs(H - h))
            errs[1] = max(errs[1], abs(T - (3 * t * t - 1) / 15))
        for index in (int(N**0.25), len(m) // 5, len(m) // 2 - 1):
            for v in (0, 0.3, 0.5, 0.77, 1):
                t = (1 - v) * z[index] + v * z[index + 1]
                if t < 0:
                    t = -t
                h, T = means(z, m, t)
                errs[1] = max(errs[1], abs(T - (3 * t * t - 1) / 15))
                errs[2] = max(errs[2], abs(h - (16 * (v - 0.5) ** 2 - 4 / 3)))
        print("N", N, "polar, trace, bulk errors", *[round(v, 6) for v in errs])
    assert max(errs) < 0.05


def intervals():
    for n in (16, 17, 20, 40, 64, 91):
        for v in (R(0), R(1) / 5, R(1) / 2, R(1)):
            y = R(1) / n
            Y = verify.pos(n) + v * (verify.pos(n + 1) - verify.pos(n))
            c = sum(
                verify.mass(j) * (1 - verify.pos(j) / Y) * (1 - 3 * verify.pos(j) / Y)
                for j in range(1, n + 1)
            )
            r = R(0)
            for j in range(n - 4, n + 5):
                x = (verify.pos(j) / Y).log() / 2
                a, b = verify.disk(x, verify.mass(j) * abs(x))
                c += a
                r += b
            assert abs(verify.large(v, y) - (abs(c) + r)) < R("1e-18")
    print("24 prefix comparisons below 1e-18")


if __name__ == "__main__":
    antennas()
    limits()
    intervals()
