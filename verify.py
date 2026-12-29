"""Cover the polar and bulk limits by Arb intervals."""

from flint import arb as R
from flint import ctx

ctx.prec = 112


def require(ok):
    if not ok:
        raise ArithmeticError("unverified inequality")


def monotone(x, fn):
    low, high = x.abs_lower(), x.abs_upper()
    return (fn(low) if low > 0 else R(1)).union(fn(high) if high > 0 else R(1))


def H(x):
    return monotone(x, lambda r: r.sinh() / r)


def D(x):
    return monotone(x, lambda r: r / r.tanh())


def G(x):
    return monotone(x, lambda r: r.atanh() / r)


def disk(x, s):
    # signed x, nonnegative s
    t = H(s)
    a = (x.exp() * H(x) / t) ** 2
    u = D(x) + 2 * x
    return a * (1 - 2 * u * t * (-s).exp()), a * (1 + 2 * abs(s.cosh() - u * t))


def mass(j):
    return 5 if j == 1 else 11 if j == 2 else 8 * j - 4


def pos(j):
    return R(9) / 5 if j == 1 else R(101) / 10 if j == 2 else 4 * (j * j - j + R(1) / 3)


def small(n, v):
    if n == 0:
        # v = log(d_1/Y)/2
        center = R(0)

        def offset(j):
            return v + (pos(j) / pos(1)).log() / 2
    else:
        Y = pos(n) + v * (pos(n + 1) - pos(n))
        center = sum(
            mass(j) * (1 - pos(j) / Y) * (1 - 3 * pos(j) / Y) for j in range(1, n + 1)
        )

        def offset(j):
            return (pos(j) / Y).log() / 2

    radius = R(0)
    for j in range(1, n + 5):
        x = offset(j)
        c, r = disk(x, x * mass(j) * (1 if j > n else -1))
        center += c
        radius += r
    return abs(center) + radius


def large(v, y):
    u = 1 + y * (2 * v - 1) + y * y / 3
    center = (
        16 * (v - R(1) / 2) ** 2
        - R(4) / 3
        + y
        * (
            (32 * v - 16) / 3
            + y * (-R(1) / 10 + y * (R(83) / 30 - 83 * v / 15 + y * R(218557) / 14400))
        )
    ) / u**2
    radius = R(0)
    for k in range(-4, 5):
        w = 2 * (k - v) + (k * k - k) * y
        a = w / (2 * u + y * w)
        z = y * a
        if not abs(z) < 1:
            return R.nan()
        x = z.atanh()
        s = (8 + (8 * k - 4) * y) * a * G(z) * (1 if k > 0 else -1)
        c, r = disk(x, s)
        center += c
        radius += r
    return abs(center) + radius


class InsufficientBound(ArithmeticError):
    pass


def cover(n, bound=None):
    # n = -1 for bulk, n = 16 for fixed indices >=16
    if bound is None:
        bound = R(78) / 25 if n == -1 else R(83) / 25
    stack = [(R(0), R(20 if n == 0 else 1), R(0), R(1) / 16 if n == 16 else R(0), 0)]
    count = depth = 0
    while stack:
        a, b, c, d, l = stack.pop()
        v, y = a.union(b), c.union(d)
        ans = large(v, y) if n in (-1, 16) else small(n, v)
        if ans.is_finite() and ans < bound:
            count += 1
            depth = max(depth, l)
        elif l >= 40:
            raise InsufficientBound((n, v, y, ans))
        elif d - c > b - a:
            e = (c + d) / 2
            stack.extend([(a, b, c, e, l + 1), (a, b, e, d, l + 1)])
        else:
            e = (a + b) / 2
            stack.extend([(a, e, c, d, l + 1), (e, b, c, d, l + 1)])
    print(n, count, depth, flush=True)


def tails():
    def cost(s, rate):
        return 8 * s**2 * (-s * rate).exp()

    # Omitted rings of larger index and both tails of the bulk limit.
    outer = cost(R(28), R(4) / 5)
    require(cost(R(36), R(4) / 5) < outer / 2)
    # Fixed polar limit with n >= 16 and omitted smaller indices.
    require(5 * (R(31) / 2 / ((R(9) / 5).sqrt() / 2)).log() > 15)
    require(11 * (R(31) / 2 / ((R(101) / 10).sqrt() / 2)).log() > 24)
    require(R(1).exp() ** 2 > 7)
    w = R(5) / 2
    before = cost(R(15), 1) + cost(R(24), 1) + R(3200) / 7 * (1 + 3 * w / 17) / w**18
    require(4 * outer + before < R(1) / 1000)
    # In the innermost cap beyond the tested size, retain the same budget.
    require(4 * cost(R(100), R(1) / 5) < R(83) / 25)
    for x in (R(78) / 25 + R(1) / 15, R(83) / 25 - R(2) / 15):
        require((x + R(1) / 1000) / 2 < R(797) / 500)
    print("Tail and final comparisons passed")


if __name__ == "__main__":
    for n in (-1, 16, *range(16)):
        cover(n)
    tails()
    for n in (-1, 3):
        try:
            cover(n, R(3))
        except InsufficientBound:
            continue
        raise ArithmeticError("inadequate target passed")
    print("Rejected a retained bound of 3 in two cases")
