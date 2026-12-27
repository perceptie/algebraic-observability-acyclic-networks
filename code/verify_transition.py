"""Check the first nonzero terms in both windows at realized integer coordinates.

All input counts are integers. Decimal is used only for normalization and limits.
The samples illustrate the Taylor expansion in S3. They do not prove uniformity.
"""

from decimal import Decimal as D, localcontext
from math import comb

from exact_split import maximum, saddle_floor
from window_errors import normal

if not __debug__:
    raise RuntimeError("Run without -O")


def check():
    with localcontext() as ctx:
        ctx.prec = 80
        pi = D("3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986")
        rho = D(3) ** (D(1) / 3)
        q, p = 1 / rho, 1 - 1 / rho
        c, u = 1 / p, p / q
        A = q.sqrt() / ((2 * q - 1) * (2 * pi).sqrt())
        a0 = p * p / (2 * q)
        third = (2 * c - 1) / (c * c * (c - 1) ** 2)
        print("r, target, realized z, scaled error, linear + cubic, r * remainder")
        for m in (1, 2, 3):
            first = last = None
            for r in (512, 2048, 8192, 32768):
                root = D(r).sqrt()
                b = round(c * r - m * root)
                z = (b - c * r) / root
                val, t = maximum(b, r)
                assert t == (b - 3,)
                ratio = D(val) * root * u**r / (A * rho**b)
                scaled = (ratio * (a0 * z * z).exp() - 1) * root
                poly = (5 * a0 - u * u / (1 - u)) * z + third * z**3 / 6
                last = abs(scaled - poly)
                if first is None:
                    first = last
                print(f"{r}, {-m}, {z:.9f}, {scaled:.9f}, {poly:.9f}, {(scaled - poly) * root:.9f}")
            assert last < first and last < abs(poly)
        # At the center with even N, the exact error is half the central mass.
        for n in (64, 256, 1024, 4096, 16384):
            val, t = maximum(n + 2, n // 2)
            assert t == (n,) and val - (1 << n) == comb(n, n // 2)
        print("Even central identities: 5/5")

        # The floor of the saddle is inside every fixed first window eventually.
        target = -6 * a0 - (q + u) / 12 - u * u * (3 * u - 1) / (1 - u) ** 2
        print("Budget window at floor(cr): r, scaled residual, B(-3), difference")
        for r in (32, 128, 512, 2048, 8192):
            b = saddle_floor(r)
            root = D(r).sqrt()
            y = (b - c * r) / root
            count, opt = maximum(b, r)
            assert opt == (b - 3,)
            val = D(count) * root * u**r / (A * rho**b)
            pol = (5 * a0 - u * u / (1 - u)) * y + third * y**3 / 6
            scaled = r * (val - (-a0 * y * y).exp() * (1 + pol / root))
            print(f"{r}, {scaled:.10f}, {target:.10f}, {scaled - target:.10f}")
            assert scaled < 0 and abs((scaled - target) * r) < 4

        # The center itself would miss the nonzero next term. Use both parities near x=1.
        print("Central window near one: N, x, N * residual, G(x), scaled next error")
        for n in (128, 129, 512, 513, 2048, 2049, 8192, 8193):
            root = D(n).sqrt()
            r = round((n + root) / 2)
            count, opt = maximum(n + 2, r)
            assert opt == (n,)
            x = (2 * r - n) / root
            cdf, density = normal(x)
            scaled = n * (D(count) / D(1 << (n + 1)) - cdf - density / root)
            target = x * (x * x - 7) * density / 12
            delta = root * (scaled - target)
            print(f"{n}, {x:.10f}, {scaled:.10f}, {target:.10f}, {delta:.10f}")
            assert scaled < 0 and abs(delta) < D("0.1")


if __name__ == "__main__":
    check()
