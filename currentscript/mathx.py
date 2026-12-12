"""``math`` 命名空间：常量 + 基础/三角/双曲/电路专用函数。

用法：``from currentscript import math``，然后 ``math.parallel("1k", "1k")``。
"""
import math as _m
import random as _random

from .units import parse

pi = _m.pi
e = _m.e
tau = 2 * _m.pi

ceil = _m.ceil
floor = _m.floor
sqrt = _m.sqrt
exp = _m.exp
abs = abs
pow = pow


def round(x, n=0):
    return _m.floor(x + 0.5)


def max(*a):
    return max(_flatten(a))


def min(*a):
    return min(_flatten(a))


def random():
    return _random.random()


def lg(x):
    return _m.log10(x)


def ln(x):
    return _m.log(x)


def log(a, x):
    """以 a 为底 x 的对数。"""
    return _m.log(x) / _m.log(a)


sin = _m.sin
cos = _m.cos
tan = _m.tan


def cot(x):
    return 1.0 / _m.tan(x)


def sec(x):
    return 1.0 / _m.cos(x)


def csc(x):
    return 1.0 / _m.sin(x)


asin = _m.asin
acos = _m.acos
atan = _m.atan


def acot(x):
    return _m.atan2(1.0, x)


def asec(x):
    return _m.acos(1.0 / x)


def acsc(x):
    return _m.asin(1.0 / x)


sinh = _m.sinh
cosh = _m.cosh
tanh = _m.tanh


def coth(x):
    return 1.0 / _m.tanh(x)


def sech(x):
    return 1.0 / _m.cosh(x)


def csch(x):
    return 1.0 / _m.sinh(x)


asinh = _m.asinh
acosh = _m.acosh
atanh = _m.atanh


def acoth(x):
    return 0.5 * _m.log((x + 1) / (x - 1))


def asech(x):
    return _m.acosh(1.0 / x)


def acsch(x):
    return _m.asinh(1.0 / x)


def parallel(*a):
    """并联：1 / Σ(1/Ri)。支持 "1k" 这种带单位字符串。"""
    vals = [_num(v) for v in _flatten(a)]
    if any(v == 0 for v in vals):
        return 0.0
    return 1.0 / sum(1.0 / v for v in vals)


def average(*a):
    vals = [_num(v) for v in _flatten(a)]
    return sum(vals) / len(vals)


def mean(seq, k=1.0):
    """幂平均。k=1 算术平均，k→0 几何平均，k=-1 调和平均。"""
    vals = [_num(v) for v in seq]
    n = len(vals)
    if n == 0:
        raise ValueError("mean 需要非空数组")
    if abs(k) < 1e-12:
        return _m.exp(sum(_m.log(v) for v in vals) / n)
    return (sum(v ** k for v in vals) / n) ** (1.0 / k)


def _flatten(a):
    if len(a) == 1 and isinstance(a[0], (list, tuple)):
        return list(a[0])
    return list(a)


def _num(v):
    return parse(v) if isinstance(v, str) else float(v)
