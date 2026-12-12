"""符号化线性网络：把 MNA 写成 G + s·C，求传递函数、极点、零点。

关键技巧：交流小信号矩阵在 ω=1 时天然是 ``G + jC``，
所以只用**一次** AC stamp 就能把 s 多项式矩阵拆出来，不需要给每个器件
单独写一套 s 域 stamp；非线性器件在直流工作点处线性化，同样适用。

系数用 Fraction 精确表示，传递函数的分子分母是干净的整系数多项式。
"""
from __future__ import annotations

from .poly import Poly, Rat, cancel, det, roots, solve
from .solver import Ctx, ISource, Netlist, System, _newton

__all__ = ["Tf", "linear_model", "transfer", "poles", "zeros"]


class Tf:
    """传递函数 H(s) = num(s)/den(s)，分母已首一化。"""

    def __init__(self, num, den):
        num = num if isinstance(num, Poly) else Poly([num])
        den = den if isinstance(den, Poly) else Poly([den])
        if den.is_zero:
            raise ZeroDivisionError("传递函数分母为零")
        num, den = cancel(num, den)      # 消元会留公因子，这里约掉才不虚高阶
        lead = den.c[-1]
        self.num = num if lead == 1 else num * (1 / _frac(lead))
        self.den = den if lead == 1 else den * (1 / _frac(lead))

    def __call__(self, s):
        return complex(self.num(s)) / complex(self.den(s))

    @property
    def order(self):
        return self.den.degree

    @property
    def poles(self):
        return _unique(roots(self.den), [])

    @property
    def zeros(self):
        return _unique(roots(self.num), roots(self.den))

    @property
    def dc_gain(self):
        if self.den[0] == 0:
            return float("inf")
        return float(self.num[0] / self.den[0])

    @property
    def hf_gain(self):
        if self.den.degree != self.num.degree:
            return 0.0
        return float(self.num[-1] / self.den[-1])

    def __repr__(self):
        return f"Tf({self.num}, {self.den})"

    def __str__(self):
        return f"H(s) = ({_fmt(self.num)}) / ({_fmt(self.den)})"


def _frac(v):
    from .poly import frac
    return frac(v)


def _fmt(p):
    if p.is_zero:
        return "0"
    out = []
    for k in range(p.degree, -1, -1):
        c = float(p[k])
        if c == 0:
            continue
        if k == 0:
            body = f"{abs(c):.6g}"
        elif abs(abs(c) - 1.0) < 1e-12:
            body = "s" if k == 1 else f"s^{k}"
        elif k == 1:
            body = f"{abs(c):.6g}·s"
        else:
            body = f"{abs(c):.6g}·s^{k}"
        if not out:
            out.append(("-" if c < 0 else "") + body)
        else:
            out.append((" - " if c < 0 else " + ") + body)
    return "".join(out)


def _unique(items, exclude, tol=1e-7):
    """去掉与 exclude 重合的根（没有做多项式 gcd，只能这样收尾）。"""
    out = []
    for z in items:
        if any(abs(z - e) <= tol * max(1.0, abs(e)) for e in exclude):
            continue
        if any(abs(z - o) <= tol * max(1.0, abs(o)) for o in out):
            continue
        out.append(z)
    return out


def linear_model(circuit, xop=None):
    """返回 (net, idx, P, b_factory)。

    P 是 s 的多项式矩阵（已去掉地行列），b_factory(元件名) 给单位激励向量。
    """
    net = Netlist(circuit)
    if xop is None:
        xop = _newton(net, Ctx("dc"))
    ctx = Ctx("ac", omega=1.0, quiet=True)
    st = System(net.n + 1, net.m)
    for d in net.devices:
        d.stamp(st, xop, "ac", ctx)
    idx = list(range(1, st.size))
    pos = {orig: k for k, orig in enumerate(idx)}
    n = len(idx)
    P = [[None] * n for _ in range(n)]
    for i, ri in enumerate(idx):
        for j, cj in enumerate(idx):
            v = st.A[ri][cj]
            P[i][j] = Poly([complex(v).real, complex(v).imag])
    return net, pos, P


def _excite(net, pos, src):
    n = len(pos)
    b = [Poly([0])] * n
    dev = net.by_name.get(src)
    if dev is None:
        raise KeyError(f"没有元件 {src!r}，无法作为激励源")
    bn = getattr(dev, "bn", None)
    if bn is not None and bn in pos:
        b[pos[bn]] = Poly([1])
    elif isinstance(dev, ISource):
        p, nn = dev.ni
        if p in pos:
            b[pos[p]] = Poly([1])
        if nn in pos:
            b[pos[nn]] = Poly([-1])
    else:
        raise ValueError(f"{src} 不是可以加激励的独立源")
    return b, dev


def transfer(circuit, out, src):
    """节点 out 对激励源 src 的传递函数 H(s) = V_out(s) / X_src(s)。"""
    net, pos, P = linear_model(circuit)
    b, _ = _excite(net, pos, src)
    x = solve(P, b)
    root = circuit._root(out) if out in circuit._parent else out
    if root not in net.index:
        raise KeyError(f"没有节点 {out!r}")
    k = net.index[root]
    if k == 0:
        return Tf(Poly([0]), Poly([1]))
    r = x[pos[k]]
    return Tf(r.n, r.d)


def poles(circuit, src=None):
    """网络的极点（det(G+sC) 的根）。src 参数仅为兼容，可省略。"""
    net, pos, P = linear_model(circuit)
    return roots(det(P))


def zeros(circuit, out, src):
    """传递函数的零点。"""
    tf = transfer(circuit, out, src)
    return tf.zeros
