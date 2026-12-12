"""有理系数多项式 / 有理函数 —— 符号化 MNA 与极点零点的底座。

系数一律用 ``Fraction``：元件值本来就是有限小数，``limit_denominator`` 一过
就变成干净的有理数（1k -> 1000，1u -> 1/1000000），后面消元全是精确运算，
不会出现 1.0000000000000002 这种脏系数。
"""
from __future__ import annotations

import cmath
import math
from decimal import Decimal
from fractions import Fraction

__all__ = ["Poly", "Rat", "roots", "det", "solve", "gcd", "cancel"]

_MAX_DEN = 10 ** 9


def frac(x):
    """float -> Fraction：按 12 位有效数字取十进制，得到干净的系数。

    ``limit_denominator`` 会把 1e-11 这种小数直接舍成 0，不能用。
    改走十进制字符串：1e-06 就是 1/1000000，1/C 也算得 1000 而不是 1000.0000000000001。
    """
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    x = float(x)
    if x != x or x in (float("inf"), float("-inf")):
        raise ValueError(f"非有限数值不能进符号运算: {x}")
    return Fraction(Decimal(f"{x:.12g}"))


def _as_poly(v):
    return v if isinstance(v, Poly) else Poly([v])


_MAX_BITS = 200          # 超过这个位宽就当"爆了"，重新量化


def _small(p, bits=_MAX_BITS):
    return all(max(c.numerator.bit_length(), c.denominator.bit_length()) <= bits
               for c in p.c)


def _requant_pair(n, d, bits=_MAX_BITS):
    """有理消元会让系数位数指数增长；超阈值就按 1e-15 相对精度重整一次。

    分子分母必须用**同一个**缩放因子，否则比值就变了。
    小电路（RC、RLC、单管）系数一直是干净整数，不会被碰到。
    """
    if _small(n, bits) and _small(d, bits):
        return n, d
    m = max(max(abs(c) for c in n.c), max(abs(c) for c in d.c))
    if m == 0:
        return n, d

    def q(p):
        out = []
        for c in p.c:
            if c == 0:
                out.append(Fraction(0))
                continue
            try:
                r = Fraction(float(c / m)).limit_denominator(10 ** 15)
                out.append(c / m if r == 0 else r)
            except (OverflowError, ValueError):
                out.append(c / m)
        return Poly(out)

    return q(n), q(d)


class Poly:
    """升幂系数表：``Poly([1, 2])`` 表示 1 + 2s。"""

    __slots__ = ("c",)

    def __init__(self, coeffs=()):
        cs = [frac(v) for v in coeffs]
        if not cs:
            cs = [Fraction(0)]
        while len(cs) > 1 and cs[-1] == 0:
            cs.pop()
        self.c = cs

    # ---- 基本属性 ----
    @property
    def is_zero(self):
        return len(self.c) == 1 and self.c[0] == 0

    @property
    def degree(self):
        return -1 if self.is_zero else len(self.c) - 1

    def __len__(self):
        return len(self.c)

    def __getitem__(self, i):
        if i < 0:
            i += len(self.c)
        return self.c[i] if 0 <= i < len(self.c) else Fraction(0)

    def __iter__(self):
        return iter(self.c)

    def __repr__(self):
        return f"Poly({[str(v) for v in self.c]})"

    def __eq__(self, other):
        if isinstance(other, Poly):
            return self.c == other.c
        if isinstance(other, (int, float, Fraction)) and not isinstance(other, bool):
            return len(self.c) == 1 and self.c[0] == frac(other)
        return NotImplemented

    __hash__ = None

    # ---- 算术 ----
    def __add__(self, other):
        o = _as_poly(other)
        n = max(len(self.c), len(o.c))
        return Poly([self[i] + o[i] for i in range(n)])

    __radd__ = __add__

    def __neg__(self):
        return Poly([-v for v in self.c])

    def __sub__(self, other):
        return self + (-_as_poly(other))

    def __rsub__(self, other):
        return _as_poly(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, (int, float, Fraction)) and not isinstance(other, bool):
            return Poly([v * frac(other) for v in self.c])
        o = _as_poly(other)
        if self.is_zero or o.is_zero:
            return Poly([0])
        out = [Fraction(0)] * (len(self.c) + len(o.c) - 1)
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            for j, b in enumerate(o.c):
                out[i + j] += a * b
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, (int, float, Fraction)) and not isinstance(other, bool):
            d = frac(other)
            if d == 0:
                raise ZeroDivisionError("多项式除以零")
            return Poly([v / d for v in self.c])
        return Rat(self, _as_poly(other))

    # ---- 除法 / 求值 / 导数 ----
    def divmod(self, other):
        o = _as_poly(other)
        if o.is_zero:
            raise ZeroDivisionError("多项式除以零")
        a = self.c[:]
        q = [Fraction(0)] * max(1, len(a) - len(o.c) + 1)
        while len(a) >= len(o.c):
            k = len(a) - len(o.c)
            f = a[-1] / o.c[-1]
            q[k] = f
            for i, c in enumerate(o.c):
                a[k + i] -= f * c
            while len(a) > 1 and a[-1] == 0:
                a.pop()
            if len(a) == 1 and a[0] == 0:
                break
        return Poly(q), Poly(a)

    def __floordiv__(self, other):
        return self.divmod(other)[0]

    def __mod__(self, other):
        return self.divmod(other)[1]

    def __call__(self, s):
        acc = 0
        for v in reversed(self.c):
            acc = acc * s + v
        return acc

    def deriv(self):
        return Poly([k * self.c[k] for k in range(1, len(self.c))] or [0])

    def monic(self):
        if self.is_zero:
            return self
        lead = self.c[-1]
        return self / lead


class Rat:
    """有理函数 num/den，构造时把分母化成首一，并消掉公因子 s^k。"""

    __slots__ = ("n", "d")

    def __init__(self, n, d=None):
        n = _as_poly(n)
        d = Poly([1]) if d is None else _as_poly(d)
        if d.is_zero:
            raise ZeroDivisionError("有理函数分母为零")
        if n.is_zero:
            self.n, self.d = Poly([0]), Poly([1])
            return
        n, d = _requant_pair(n, d)
        if n.degree > 0 and d.degree > 0:
            k = 0
            top = min(n.degree, d.degree)
            while k <= top and n[k] == 0 and d[k] == 0:
                k += 1
            if k:
                n = Poly(n.c[k:])
                d = Poly(d.c[k:])
        lead = d.c[-1]
        if lead != 1:
            inv = Fraction(1) / lead
            n = n * inv
            d = d * inv
        self.n, self.d = n, d

    @staticmethod
    def const(v):
        return Rat(Poly([v]))

    @property
    def is_zero(self):
        return self.n.is_zero

    def __add__(self, other):
        o = other if isinstance(other, Rat) else Rat(_as_poly(other))
        return Rat(self.n * o.d + o.n * self.d, self.d * o.d)

    __radd__ = __add__

    def __neg__(self):
        return Rat(-self.n, self.d)

    def __sub__(self, other):
        return self + (-(other if isinstance(other, Rat) else Rat(_as_poly(other))))

    def __rsub__(self, other):
        return (other if isinstance(other, Rat) else Rat(_as_poly(other))) + (-self)

    def __mul__(self, other):
        o = other if isinstance(other, Rat) else Rat(_as_poly(other))
        return Rat(self.n * o.n, self.d * o.d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = other if isinstance(other, Rat) else Rat(_as_poly(other))
        if o.is_zero:
            raise ZeroDivisionError("除以零有理函数")
        return Rat(self.n * o.d, self.d * o.n)

    def __eq__(self, other):
        if not isinstance(other, Rat):
            other = Rat(_as_poly(other))
        return self.n == other.n and self.d == other.d

    def __repr__(self):
        return f"Rat({self.n}/{self.d})"

    def __str__(self):
        return f"({self.n})/({self.d})"


def _exact_div(num, den):
    """Bareiss 里的除法理论上是精确的；万一有余数就退回分子，别把结果搞坏。"""
    q, r = num.divmod(den)
    return num if not r.is_zero else q


def det(M):
    """Bareiss 无分数消元：中间量始终是原矩阵的子式，阶数不会被抬虚。

    普通有理消元每步都做一次除法，中间结果的分母会指数膨胀，
    既算不快，算出来的传递函数还带着一堆可约的公因子。
    """
    A = [[_as_poly(v) for v in row] for row in M]
    n = len(A)
    if n == 0:
        return Poly([1])
    sign = 1
    prev = Poly([1])
    for k in range(n - 1):
        if A[k][k].is_zero:
            for r in range(k + 1, n):
                if not A[r][k].is_zero:
                    A[k], A[r] = A[r], A[k]
                    sign = -sign
                    break
            else:
                return Poly([0])
        Ak = A[k]
        for i in range(k + 1, n):
            Ai = A[i]
            aik = Ai[k]
            for j in range(k + 1, n):
                cur = Ai[j] * Ak[k] - aik * Ak[j]
                Ai[j] = cur if k == 0 else _exact_div(cur, prev)
        prev = A[k][k]
    return A[n - 1][n - 1] * sign


def solve(M, b):
    """Cramer 法则解 M·x = b；分子分母都是子式，阶数天然最简。"""
    A = [[_as_poly(v) for v in row] for row in M]
    n = len(A)
    if n == 0:
        return []
    d = det(A)
    if d.is_zero:
        raise ZeroDivisionError("符号方程组奇异")
    out = []
    for k in range(n):
        Mk = [row[:] for row in A]
        for i in range(n):
            Mk[i][k] = _as_poly(b[i])
        out.append(Rat(*cancel(det(Mk), d)))
    return out


# ---------------------------------------------------------------- 求根
def gcd(a, b):
    """多项式最大公因式（首一化），用于把消元产生的公因子约掉。"""
    a = _as_poly(a).monic()
    b = _as_poly(b).monic()
    while not b.is_zero:
        r = a % b
        a, b = b, (r.monic() if not r.is_zero else r)
    return a.monic() if not a.is_zero else Poly([1])


def cancel(num, den):
    """约掉分子分母的公因式。"""
    num, den = _as_poly(num), _as_poly(den)
    if num.is_zero or den.degree == 0:
        return num, den
    g = gcd(num, den)
    if g.degree > 0:
        return num // g, den // g
    return num, den


def _dk(coeffs):
    """Durand-Kerner 求复根，coeffs 升幂。"""
    n = len(coeffs) - 1
    a = [complex(c) for c in coeffs]
    lead = a[-1]
    a = [c / lead for c in a]
    radius = 1.0 + max(abs(c) for c in a[:-1])
    two_pi = 2 * math.pi
    z = [radius * cmath.exp(1j * (two_pi * k / n + 0.5)) for k in range(n)]

    def ev(x):
        acc = 0j
        for v in reversed(a):
            acc = acc * x + v
        return acc

    for _ in range(600):
        worst = 0.0
        for i in range(n):
            num = ev(z[i])
            den = 1.0 + 0j
            for j in range(n):
                if j != i:
                    den *= (z[i] - z[j])
            if den == 0:
                z[i] += 1e-6 * (1 + abs(z[i]))
                continue
            d = num / den
            z[i] -= d
            worst = max(worst, abs(d) / (1.0 + abs(z[i])))
        if worst < 1e-15:
            break

    # 牛顿抛光
    da = [k * a[k] for k in range(1, len(a))] or [0j]

    def evd(x):
        acc = 0j
        for v in reversed(da):
            acc = acc * x + v
        return acc

    for i in range(n):
        for _ in range(6):
            f = ev(z[i])
            df = evd(z[i])
            if df == 0:
                break
            step = f / df
            z[i] -= step
            if abs(step) < 1e-16 * (1 + abs(z[i])):
                break
    return z


def roots(p):
    """多项式（Poly）的全部复根，按实部/虚部排序。"""
    p = p if isinstance(p, Poly) else _as_poly(p)
    if p.is_zero:
        return []
    c = [float(v) for v in p.c]
    n = len(c) - 1
    if n <= 0:
        return []
    if n == 1:
        out = [complex(-c[0] / c[1])]
    elif n == 2:
        a, b, cc = c[2], c[1], c[0]
        disc = b * b - 4 * a * cc
        if disc >= 0:
            sq = math.sqrt(disc)
            out = [complex((-b + sq) / (2 * a)), complex((-b - sq) / (2 * a))]
        else:
            sq = math.sqrt(-disc)
            out = [complex(-b / (2 * a), sq / (2 * a)), complex(-b / (2 * a), -sq / (2 * a))]
    else:
        out = _dk(c)
    out.sort(key=lambda z: (round(z.real, 9), round(z.imag, 9)))
    return [_clean(z) for z in out]


def _clean(z, tol=1e-11):
    re = 0.0 if abs(z.real) < tol * max(1.0, abs(z)) else z.real
    im = 0.0 if abs(z.imag) < tol * max(1.0, abs(z)) else z.imag
    return complex(re, im)
