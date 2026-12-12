"""网表编译 + 改进节点法（MNA）求解 + 器件模型。

全部用 complex 表示矩阵元素，直流/瞬态取实部即可，交流直接是相量。
无 numpy，高斯消元手写。
"""
from __future__ import annotations

import math

from . import catalog
from .units import fmt

VT = 0.025852          # 热电压 300K
GMIN = 1e-12
SQRT2 = math.sqrt(2.0)

# 噪声常数
KB = 1.380649e-23      # 玻尔兹曼
QE = 1.602176634e-19   # 电子电荷
TNOISE = 300.0         # 噪声温度 K


def thermal(conductance):
    """电阻热噪声电流谱密度 4kT·G。"""
    return 4.0 * KB * TNOISE * conductance


def shot(current):
    """散粒噪声 2qI。"""
    return 2.0 * QE * abs(current)


class ConvergenceError(RuntimeError):
    pass


class SingularMatrix(RuntimeError):
    pass


# ---------------------------------------------------------------- 线性代数
def solve_linear(A, z):
    n = len(z)
    M = [list(A[i]) + [z[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-20:
            raise SingularMatrix(
                f"矩阵奇异（第 {col} 列），通常是有节点悬空或电压源成环")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        row = M[col]
        for r in range(col + 1, n):
            f = M[r][col] / pv
            if f != 0:
                mr = M[r]
                for k in range(col, n + 1):
                    mr[k] -= f * row[k]
    x = [0j] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n] - sum(M[r][k] * x[k] for k in range(r + 1, n))
        x[r] = s / M[r][r]
    return x


class System:
    """MNA 方程 A·x = z。节点行在前，支路电流行在后。"""

    __slots__ = ("n", "size", "A", "z")

    def __init__(self, n_nodes, n_branch):
        self.n = n_nodes                       # 含地（索引 0）
        self.size = n_nodes + n_branch
        self.A = [[0j] * self.size for _ in range(self.size)]
        self.z = [0j] * self.size

    def cond(self, p, n, g):
        A = self.A
        if p:
            A[p][p] += g
        if n:
            A[n][n] += g
        if p and n:
            A[p][n] -= g
            A[n][p] -= g

    def cur(self, p, n, i):
        """电流 i 从 p 经器件流向 n（离开 p）。"""
        if p:
            self.z[p] -= i
        if n:
            self.z[n] += i

    def vrow(self, bn, p, n, value):
        A = self.A
        if p:
            A[bn][p] += 1
            A[p][bn] += 1
        if n:
            A[bn][n] -= 1
            A[n][bn] -= 1
        self.z[bn] += value

    def gmin(self, value=GMIN):
        for i in range(1, self.n):
            self.A[i][i] += value

    def reduced(self):
        """去掉地节点（第 0 行/列），返回可直接消元的方程组。"""
        idx = [i for i in range(1, self.size)]
        A = [[self.A[i][j] for j in idx] for i in idx]
        z = [self.z[i] for i in idx]
        return A, z, idx


# ---------------------------------------------------------------- 器件
def pnjlim(vnew, vold, vt, vcrit):
    """PN 结电压限幅，防止牛顿迭代把指数项打到天上。"""
    if vnew > vcrit and abs(vnew - vold) > 2 * vt:
        if vold > 0:
            arg = 1 + (vnew - vold) / vt
            vnew = vold + vt * math.log(arg) if arg > 0 else vcrit
        else:
            vnew = vt * math.log(vnew / vt)
    return vnew


class Dev:
    kind = "dev"

    def __init__(self, net, el, ni):
        self.net = net
        self.el = el
        self.name = el.name
        self.ni = ni
        self.bn = None

    def stamp(self, st, x, mode, ctx):
        raise NotImplementedError

    def current(self, x, mode, ctx):
        return 0j

    def reset(self):
        pass

    def prestep(self, x):
        pass

    def commit(self, x, ctx):
        pass

    def noise(self, x, ctx):
        """返回 [(节点p, 节点n, 功率谱密度 A²/Hz)]，默认无噪声。"""
        return []

    def __repr__(self):
        return f"<{self.kind} {self.name}>"


class Resistor(Dev):
    kind = "R"
    default_r = 1000.0

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.r = el.num("r", self.default_r)
        if self.r <= 0:
            raise ValueError(f"{el.name}: 电阻必须 > 0")

    def stamp(self, st, x, mode, ctx):
        st.cond(self.ni[0], self.ni[1], 1.0 / self.r)

    def current(self, x, mode, ctx):
        return (x[self.ni[0]] - x[self.ni[1]]) / self.r

    def noise(self, x, ctx):
        return [(self.ni[0], self.ni[1], thermal(1.0 / self.r))]


class WireIdeal(Resistor):
    """理想电线：1µΩ 近似短接，保留支路便于测电流。"""

    default_r = 1e-6


class Varistor(Dev):
    """压敏电阻：超过击穿电压后串联电阻骤降。简化为两段线性。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.r = el.num("r", 1000.0)
        self.vb = el.num("v_break", 10.0)

    def _g(self, v):
        if abs(v) > self.vb:
            extra = (abs(v) - self.vb) / max(self.vb, 1e-9)
            return 1.0 / self.r * (1 + 1000 * extra)
        return 1.0 / self.r

    def stamp(self, st, x, mode, ctx):
        v = x[self.ni[0]] - x[self.ni[1]]
        g = self._g(v)
        st.cond(self.ni[0], self.ni[1], g)

    def current(self, x, mode, ctx):
        v = x[self.ni[0]] - x[self.ni[1]]
        return v * self._g(v)


class Thermistor(Dev):
    """热敏电阻：R(T) = R25 * exp(B*(1/T - 1/298.15))，B 固定 3950。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.r25 = el.num("r", 10000.0)
        self.temp = el.num("temp", 25.0)

    @property
    def r(self):
        t = self.temp + 273.15
        return self.r25 * math.exp(3950 * (1 / t - 1 / 298.15))

    def stamp(self, st, x, mode, ctx):
        st.cond(self.ni[0], self.ni[1], 1.0 / self.r)

    def current(self, x, mode, ctx):
        return (x[self.ni[0]] - x[self.ni[1]]) / self.r


class Potentiometer(Dev):
    """三端电位器：1-2 阻值 r*pos，2-3 阻值 r*(1-pos)。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.r = el.num("r", 10000.0)
        pos = min(0.9999, max(0.0001, el.num("pos", 0.5)))
        self.r1 = self.r * pos
        self.r2 = self.r * (1 - pos)

    def stamp(self, st, x, mode, ctx):
        st.cond(self.ni[0], self.ni[1], 1.0 / self.r1)
        st.cond(self.ni[1], self.ni[2], 1.0 / self.r2)


class Capacitor(Dev):
    kind = "C"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.c = el.num("c", 1e-6)
        self.vprev = 0j

    def reset(self):
        self.vprev = 0j

    def stamp(self, st, x, mode, ctx):
        p, n = self.ni
        if mode == "dc":
            return
        if mode == "ac":
            st.cond(p, n, 1j * ctx.omega * self.c)
            return
        g = self.c / ctx.h
        st.cond(p, n, g)
        st.cur(p, n, -g * self.vprev)

    def current(self, x, mode, ctx):
        p, n = self.ni
        v = x[p] - x[n]
        if mode == "ac":
            return v * 1j * ctx.omega * self.c
        if mode == "dc":
            return 0j
        return (v - self.vprev) * self.c / ctx.h

    def commit(self, x, ctx):
        self.vprev = x[self.ni[0]] - x[self.ni[1]]


class Inductor(Dev):
    kind = "L"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.l = el.num("l", 1e-4)
        self.iprev = 0j
        self.bn = net.branch()

    def reset(self):
        self.iprev = 0j

    def stamp(self, st, x, mode, ctx):
        p, n = self.ni
        if mode == "ac":
            st.vrow(self.bn, p, n, 0)
            st.A[self.bn][self.bn] -= 1j * ctx.omega * self.l
        elif mode == "dc":
            st.vrow(self.bn, p, n, 0)
        else:
            g = self.l / ctx.h
            st.vrow(self.bn, p, n, -g * self.iprev)
            st.A[self.bn][self.bn] -= g

    def current(self, x, mode, ctx):
        return x[self.bn]

    def commit(self, x, ctx):
        self.iprev = x[self.bn]


class Transformer(Dev):
    """理想变压器：k=1 耦合电感。ratio = 初级/次级匝比（ratio>1 为降压）。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        ratio = el.num("ratio", 1.0)
        if ratio <= 0:
            raise ValueError(f"{el.name}: 匝数比必须 > 0")
        l2 = el.num("l", 1e-3)
        # 匝数多的一侧电感大：L1 = l·ratio²，L2 = l，M = l·ratio
        self.l1 = l2 * ratio * ratio
        self.l2 = l2
        self.m = ratio * l2
        self.i1p = 0j
        self.i2p = 0j
        self.b1 = net.branch()
        self.b2 = net.branch()

    def reset(self):
        self.i1p = self.i2p = 0j

    def stamp(self, st, x, mode, ctx):
        p1, n1, p2, n2 = self.ni
        k = ctx.omega if mode == "ac" else 0.0
        if mode == "ac":
            st.vrow(self.b1, p1, n1, 0)
            st.vrow(self.b2, p2, n2, 0)
            st.A[self.b1][self.b1] -= 1j * k * self.l1
            st.A[self.b1][self.b2] -= 1j * k * self.m
            st.A[self.b2][self.b1] -= 1j * k * self.m
            st.A[self.b2][self.b2] -= 1j * k * self.l2
        elif mode == "dc":
            st.vrow(self.b1, p1, n1, 0)
            st.vrow(self.b2, p2, n2, 0)
        else:
            h = ctx.h
            st.vrow(self.b1, p1, n1, -(self.l1 * self.i1p + self.m * self.i2p) / h)
            st.vrow(self.b2, p2, n2, -(self.m * self.i1p + self.l2 * self.i2p) / h)
            st.A[self.b1][self.b1] -= self.l1 / h
            st.A[self.b1][self.b2] -= self.m / h
            st.A[self.b2][self.b1] -= self.m / h
            st.A[self.b2][self.b2] -= self.l2 / h

    def commit(self, x, ctx):
        self.i1p = x[self.b1]
        self.i2p = x[self.b2]


# ---------------------------------------------------------------- 电源
def sq_wave(t, freq, duty):
    if freq <= 0:
        return 1.0
    ph = (t * freq) % 1.0
    return 1.0 if ph < duty else 0.0


def pulse_wave(t, v1, v2, td, tr, tw, tf, period):
    if t < td:
        return v1
    tt = t - td
    if period > 0:
        tt %= period
    if tt < tr:
        return v1 + (v2 - v1) * (tt / tr if tr > 0 else 1.0)
    if tt < tr + tw:
        return v2
    if tt < tr + tw + tf:
        return v2 + (v1 - v2) * ((tt - tr - tw) / tf if tf > 0 else 1.0)
    return v1


class VSource(Dev):
    kind = "V"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.t2 = el.type2
        self.bn = net.branch()
        p = lambda k, d=0.0: el.num(k, d)
        self.v = p("v", 5.0)
        self.voff = p("voff", 0.0)
        self.vamp = p("vamp", 1.0)
        self.freq = p("freq", 1000.0)
        self.duty = min(0.999, max(0.001, p("duty", 0.5)))
        self.v1 = p("v1", 0.0)
        self.v2 = p("v2", 5.0)
        self.td = p("td", 0.0)
        self.tr = max(p("tr", 1e-6), 1e-12)
        self.tw = p("tw", 1e-3)
        self.tf = max(p("tf", 1e-6), 1e-12)
        self.period = p("period", 2e-3)

    def value(self, mode, ctx):
        if mode == "ac":
            return 0j if ctx.quiet else (self.vamp if self.t2.startswith("ac_") else 0j)
        if mode == "tran":
            t = ctx.t
            if self.t2 == "ac_sin":
                return self.voff + self.vamp * math.sin(2 * math.pi * self.freq * t)
            if self.t2 == "ac_pulse":
                return pulse_wave(t, self.v1, self.v2, self.td, self.tr,
                                  self.tw, self.tf, self.period)
            if self.t2 == "ac_square":
                return self.voff + self.vamp * sq_wave(t, self.freq, self.duty)
            if self.t2 == "ac_sawtooth":
                ph = (t * self.freq) % 1.0
                return self.voff + self.vamp * (2 * ph - 1)
            if self.t2 == "ac_triangle":
                ph = (t * self.freq) % 1.0
                return self.voff + self.vamp * (2 * abs(2 * ph - 1) - 1)
            return self.v
        if self.t2.startswith("ac_"):
            return self.voff
        return self.v

    def stamp(self, st, x, mode, ctx):
        st.vrow(self.bn, self.ni[0], self.ni[1], self.value(mode, ctx))

    def current(self, x, mode, ctx):
        return x[self.bn]


class Battery(VSource):
    """带内阻的电池：内部理想源 + 串联电阻。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.r = el.num("r", 0.5)
        self.intn = net.index["#" + el.name]

    def stamp(self, st, x, mode, ctx):
        st.vrow(self.bn, self.intn, self.ni[1], self.value(mode, ctx))
        st.cond(self.intn, self.ni[0], 1.0 / self.r)

    def current(self, x, mode, ctx):
        return (x[self.intn] - x[self.ni[0]]) / self.r


class ISource(Dev):
    kind = "I"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.i = el.num("i", 0.1)

    def stamp(self, st, x, mode, ctx):
        val = 0j if mode == "ac" else self.i
        st.cur(self.ni[0], self.ni[1], val)

    def current(self, x, mode, ctx):
        return self.i


# ---------------------------------------------------------------- 受控源
def _couple(st, ctrl, row, k, sign=1.0):
    """把 k·I_ctrl 加进第 row 行（row 是支路方程行）。

    控制量优先用支路电流（电压源/电感/VCVS 都有 bn），
    否则按电阻的 (Vp-Vn)/R 展开成节点电压的线性组合。
    """
    bn = getattr(ctrl, "bn", None)
    if bn is not None:
        st.A[row][bn] += sign * k
        return
    if isinstance(ctrl, Resistor):
        g = k / ctrl.r
        p, n = ctrl.ni
        if p:
            st.A[row][p] += sign * g
        if n:
            st.A[row][n] -= sign * g
        return
    raise NotImplementedError(f"控制元件 {ctrl.name} 的电流不能写成线性组合")


def _inject(st, ctrl, p, n, k):
    """把 k·I_ctrl 当作从 p 流向 n 的电流注入。"""
    bn = getattr(ctrl, "bn", None)
    if bn is not None:
        if p:
            st.A[p][bn] += k
        if n:
            st.A[n][bn] -= k
        return
    if isinstance(ctrl, Resistor):
        g = k / ctrl.r
        a, b = ctrl.ni
        for node, sgn in ((p, 1.0), (n, -1.0)):
            if not node:
                continue
            if a:
                st.A[node][a] += sgn * g
            if b:
                st.A[node][b] -= sgn * g
        return
    raise NotImplementedError(f"控制元件 {ctrl.name} 的电流不能写成线性组合")


class VCVS(Dev):
    """电压控制电压源（SPICE 的 E）：V(o+) - V(o-) = gain·(V(c+) - V(c-))。"""

    kind = "E"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.gain = el.num("gain", 10.0)
        self.bn = net.branch()

    def stamp(self, st, x, mode, ctx):
        cp, cn, op_, on_ = self.ni
        st.vrow(self.bn, op_, on_, 0)
        if cp:
            st.A[self.bn][cp] -= self.gain
        if cn:
            st.A[self.bn][cn] += self.gain

    def current(self, x, mode, ctx):
        return x[self.bn]


class VCCS(Dev):
    """电压控制电流源（SPICE 的 G）：I(o+→o-) = gm·(V(c+) - V(c-))。"""

    kind = "G"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.gm = el.num("gm", 0.01)

    def stamp(self, st, x, mode, ctx):
        cp, cn, op_, on_ = self.ni
        g = self.gm
        if op_:
            if cp:
                st.A[op_][cp] += g
            if cn:
                st.A[op_][cn] -= g
        if on_:
            if cp:
                st.A[on_][cp] -= g
            if cn:
                st.A[on_][cn] += g

    def current(self, x, mode, ctx):
        cp, cn = self.ni[0], self.ni[1]
        return self.gm * (x[cp] - x[cn])


class _CtrlByElement(Dev):
    """用另一个元件的电流作控制量的受控源。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.ctrl_name = el.text("ctrl")
        self.gain = el.num("gain", 1.0)
        self.ctrl = None

    def link(self, net):
        if not self.ctrl_name:
            raise ValueError(f"{self.name}: 受控源必须用 ctrl= 指定控制元件")
        if self.ctrl_name not in net.by_name:
            raise KeyError(f"{self.name}: 找不到控制元件 {self.ctrl_name!r}")
        self.ctrl = net.by_name[self.ctrl_name]

    def current(self, x, mode, ctx):
        return self.gain * self.ctrl.current(x, mode, ctx)


class CCCS(_CtrlByElement):
    """电流控制电流源（SPICE 的 F）：I(o+→o-) = gain·I_ctrl。"""

    kind = "F"

    def stamp(self, st, x, mode, ctx):
        op_, on_ = self.ni
        _inject(st, self.ctrl, op_, on_, self.gain)


class CCVS(_CtrlByElement):
    """电流控制电压源（SPICE 的 H）：V(o+) - V(o-) = gain·I_ctrl。"""

    kind = "H"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.bn = net.branch()

    def stamp(self, st, x, mode, ctx):
        op_, on_ = self.ni
        st.vrow(self.bn, op_, on_, 0)
        _couple(st, self.ctrl, self.bn, self.gain, sign=-1.0)

    def current(self, x, mode, ctx):
        return x[self.bn]


# ---------------------------------------------------------------- 二极管
DIODE_MODELS = {
    "default_diode": dict(isat=1e-14, n=1.0, vz=0.0),
    "default_led": dict(isat=1e-20, n=1.8, vz=0.0),
    "default_zener": dict(isat=1e-14, n=1.0, vz=0.0),
    "default_schottky": dict(isat=1e-9, n=1.05, vz=0.0),
    "default_varactor": dict(isat=1e-14, n=1.0, vz=0.0),
}

LED_VF = {"red": 1.8, "green": 2.1, "blue": 3.0, "yellow": 2.0, "white": 3.2}


class Diode(Dev):
    kind = "D"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        model = DIODE_MODELS.get(el.text("model"), DIODE_MODELS["default_diode"])
        self.isat = model["isat"]
        self.n = model["n"]
        self.vz = 0.0
        self.isatz = 0.0
        self.rz = 1.0
        t2 = el.type2
        if t2 == "led":
            vf = LED_VF.get(el.text("color", "red"), 1.8)
            self.n = model["n"]
            self.isat = 0.02 / math.exp(vf / (self.n * VT))
        elif t2 == "zener":
            self.vz = el.num("vz", 5.1)
            self.rz = 1.0
        elif t2 == "schottky":
            self.isat = 1e-9
            self.n = 1.05
        self.vt = self.n * VT
        self.vcrit = self.vt * math.log(self.vt / (SQRT2 * self.isat)) if self.isat > 0 else 1.0
        self.vlim = 0.0

    def reset(self):
        self.vlim = 0.0

    def _id(self, v):
        i = self.isat * (math.exp(min(v / self.vt, 80.0)) - 1)
        if self.vz > 0:
            i -= self._zener(v)
        return i

    def _g(self, v):
        g = self.isat / self.vt * math.exp(min(v / self.vt, 80.0))
        if self.vz > 0:
            g += self._zener_g(v)
        return g

    def _zener(self, v):
        """反向击穿用软化的折线模型，避免指数在 5.1V 附近太陡导致牛顿振荡。"""
        u = (-v - self.vz) / 0.05
        sp = max(u, 0.0) + math.log1p(math.exp(-abs(u)))
        return sp * 0.05 / self.rz

    def _zener_g(self, v):
        u = (-v - self.vz) / 0.05
        s = 1.0 / (1.0 + math.exp(-max(-60.0, min(60.0, u))))
        return s / self.rz

    def stamp(self, st, x, mode, ctx):
        p, n = self.ni
        v = (x[p] - x[n]).real
        vl = pnjlim(v, self.vlim, self.vt, self.vcrit)
        self.hit_limit = abs(vl - v) > 1e-12
        self.vlim = vl
        i = self._id(vl)
        g = self._g(vl)
        st.cond(p, n, g)
        if mode != "ac":
            st.cur(p, n, i - g * vl)

    def current(self, x, mode, ctx):
        p, n = self.ni
        return self._id(min((x[p] - x[n]).real, 80 * self.vt))

    def noise(self, x, ctx):
        p, n = self.ni
        v = (x[p] - x[n]).real
        i = self._id(v)
        g = self._g(v)
        return [(p, n, thermal(g) + shot(i))]

    def commit(self, x, ctx):
        self.vlim = (x[self.ni[0]] - x[self.ni[1]]).real


# ---------------------------------------------------------------- 三极管
def _stamp_multi(st, ni, f, x, linear=False):
    """多端器件数值雅可比：I(v) ≈ I0 + J·(v-v0)。linear=True 只出电导（交流小信号）。"""
    v0 = [x[i].real for i in ni]
    i0 = f(v0)
    k = len(ni)
    J = [[0.0] * k for _ in range(k)]
    d = 1e-5
    for j in range(k):
        if ni[j] == 0:
            continue
        vp = list(v0)
        vm = list(v0)
        vp[j] += d
        vm[j] -= d
        ip = f(vp)
        im = f(vm)
        for i in range(k):
            J[i][j] = (ip[i] - im[i]) / (2 * d)
    for i, pi in enumerate(ni):
        if pi == 0:
            continue
        if not linear:
            st.z[pi] -= i0[i] - sum(J[i][j] * v0[j] for j in range(k))
        for j, pj in enumerate(ni):
            if pj:
                st.A[pi][pj] += J[i][j]


class BJT(Dev):
    kind = "Q"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        t2 = el.type2
        self.pol = 1.0 if "npn" in t2 else -1.0
        self.isat = 1e-14
        self.bf = 10000.0 if "darlington" in t2 else 100.0
        self.br = 1.0
        self.vt = VT
        self.vcrit = VT * math.log(VT / (SQRT2 * self.isat))
        self.it_vbe = 0.0
        self.it_vbc = 0.0

    def reset(self):
        self.it_vbe = self.it_vbc = 0.0

    def stamp(self, st, x, mode, ctx):
        c, b, e = self.ni
        s = self.pol
        vc, vb, ve = x[c].real, x[b].real, x[e].real
        vbe = pnjlim(s * (vb - ve), self.it_vbe, self.vt, self.vcrit)
        vbc = pnjlim(s * (vb - vc), self.it_vbc, self.vt, self.vcrit)
        self.hit_limit = (abs(vbe - s * (vb - ve)) > 1e-12
                          or abs(vbc - s * (vb - vc)) > 1e-12)
        self.it_vbe, self.it_vbc = vbe, vbc
        ef = math.exp(min(vbe / self.vt, 80.0))
        er = math.exp(min(vbc / self.vt, 80.0))
        IF = self.isat * (ef - 1)
        IR = self.isat * (er - 1)
        gif = self.isat / self.vt * ef
        gir = self.isat / self.vt * er

        Ic = (IF - IR * (1 + 1 / self.br)) * s
        Ib = (IF / self.bf + IR / self.br) * s
        Ie = -(Ic + Ib)

        # d/d(vc, vb, ve)，s² = 1，所以极性不影响电导
        k = 1.0 + 1 / self.br
        Jcc, Jcb, Jce = gir * k, gif - gir * k, -gif
        Jbc, Jbb, Jbe = -gir / self.br, gif / self.bf + gir / self.br, -gif / self.bf
        Jec, Jeb, Jee = -(Jcc + Jbc), -(Jcb + Jbb), -(Jce + Jbe)
        J = [[Jcc, Jcb, Jce], [Jbc, Jbb, Jbe], [Jec, Jeb, Jee]]
        I0 = [Ic, Ib, Ie]
        # 线性化点必须与限幅后的结电压一致，否则牛顿步会被拉回原始节点电压
        vb_m = vbe + ve
        vc_m = vb_m - vbc
        v0 = [vc_m, vb_m, ve]
        for i, pi in enumerate(self.ni):
            if not pi:
                continue
            if mode != "ac":
                st.z[pi] -= I0[i] - sum(J[i][j] * v0[j] for j in range(3))
            for j, pj in enumerate(self.ni):
                if pj:
                    st.A[pi][pj] += J[i][j]

    def _cur(self, v):
        vc, vb, ve = v
        s = self.pol
        vbe = s * (vb - ve)
        vbc = s * (vb - vc)
        IF = self.isat * (math.exp(min(vbe / self.vt, 80.0)) - 1)
        IR = self.isat * (math.exp(min(vbc / self.vt, 80.0)) - 1)
        ic = (IF - IR * (1 + 1 / self.br)) * s
        ib = (IF / self.bf + IR / self.br) * s
        return [ic, ib, -(ic + ib)]

    def current(self, x, mode, ctx):
        return self._cur([x[i].real for i in self.ni])[0]

    def noise(self, x, ctx):
        c, b, e = self.ni
        ic, ib, _ = self._cur([x[i].real for i in self.ni])
        out = []
        if abs(ic) > 1e-15:
            out.append((c, e, shot(ic)))
        if abs(ib) > 1e-15:
            out.append((b, e, shot(ib)))
        return out

    def commit(self, x, ctx):
        vc, vb, ve = [x[i].real for i in self.ni]
        self.it_vbe = self.pol * (vb - ve)
        self.it_vbc = self.pol * (vb - vc)


class MOSFET(Dev):
    kind = "M"

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.pol = 1.0 if el.type2 == "n" else -1.0
        self.vth = 2.0
        self.k = 0.01
        self.lam = 0.02

    def _cur(self, v):
        vd, vg, vs = v
        s = self.pol
        vgs = s * (vg - vs)
        vds = s * (vd - vs)
        if vgs <= self.vth:
            ids = 0.0
        else:
            vov = vgs - self.vth
            if vds < vov:
                ids = self.k * (vov * vds - 0.5 * vds * vds)
            else:
                ids = 0.5 * self.k * vov * vov * (1 + self.lam * vds)
            ids = max(ids, 0.0)
        ids *= s
        return [ids, 0.0, -ids]

    def stamp(self, st, x, mode, ctx):
        _stamp_multi(st, self.ni, self._cur, x, linear=(mode == "ac"))

    def current(self, x, mode, ctx):
        return self._cur([x[i].real for i in self.ni])[0]

    def noise(self, x, ctx):
        d, g, s = self.ni
        v = [x[i].real for i in self.ni]
        base = self._cur(v)[0]
        h = 1e-4
        vp = [v[0], v[1] + h, v[2]]
        vm = [v[0], v[1] - h, v[2]]
        gm = abs((self._cur(vp)[0] - self._cur(vm)[0]) / (2 * h))
        psd = 4.0 * KB * TNOISE * (2.0 / 3.0) * gm
        return [(d, s, psd)] if psd > 0 else []


# ---------------------------------------------------------------- 行为级器件
class Behavioral(Dev):
    """内部节点 + 串联输出电阻 + 电压源，函数值由输入节点电压决定。"""

    rout = 10.0
    gain = 1.0

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.out = ni[-1]
        self.intn = net.index["#" + el.name]
        self.bn = net.branch()
        self.src_in = ni[:-1]

    def func(self, x):
        raise NotImplementedError

    def extra_stamp(self, st, x, mode, ctx):
        """行为源之外的附加元件（比如 555 的放电管）。"""

    def stamp(self, st, x, mode, ctx):
        grad = {}
        for j in self.src_in:
            if j == 0:
                continue
            d = 1e-4
            xp = list(x)
            xm = list(x)
            xp[j] += d
            xm[j] -= d
            grad[j] = (self.func(xp) - self.func(xm)) / (2 * d)
        if mode == "ac":
            zval = 0j
        else:
            f0 = self.func(x)
            zval = f0 - sum(g * x[j] for j, g in grad.items())
        st.vrow(self.bn, self.intn, 0, zval)
        for j, g in grad.items():
            st.A[self.bn][j] -= g
        st.cond(self.intn, self.out, 1.0 / self.rout)
        self.extra_stamp(st, x, mode, ctx)

    def current(self, x, mode, ctx):
        return (x[self.intn] - x[self.out]) / self.rout


class Opamp(Behavioral):
    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.vs = el.num("vs", 15.0)
        self.vn = el.num("vs_neg", -15.0)
        self.rout = el.num("rout", 75.0)
        self.gain = el.num("gain", 1e5)

    def func(self, x):
        vd = x[self.ni[0]].real - x[self.ni[1]].real
        mid = 0.5 * (self.vs + self.vn)
        span = self.vs - self.vn
        return mid + 0.5 * span * math.tanh(self.gain * vd / (0.5 * span))


VOH, VOL, VTH = 5.0, 0.0, 2.5
SLEW = 0.08


def _logic(v):
    return 1.0 / (1.0 + math.exp(-(v - VTH) / SLEW))


class Gate(Behavioral):
    def __init__(self, net, el, ni, kind=None):
        super().__init__(net, el, ni)
        self.rout = 20.0
        self.gkind = kind or el.type2
        self.voh = el.num("voh", VOH)
        self.vol = el.num("vol", VOL)
        self.vth = el.num("vth", VTH)
        self.slew = el.num("slew", SLEW)
        self.src_in = ni[:-1]

    def _l(self, v):
        return 1.0 / (1.0 + math.exp(-(v - self.vth) / self.slew))

    def func(self, x):
        ls = [self._l(x[j].real) for j in self.src_in]
        if self.gkind in ("and", "nand"):
            out = min(ls)
            if self.gkind == "nand":
                out = 1 - out
        elif self.gkind in ("or", "nor"):
            out = max(ls)
            if self.gkind == "nor":
                out = 1 - out
        elif self.gkind in ("xor", "xnor"):
            out = 0.0
            for l in ls:
                out = out * (1 - l) + (1 - out) * l
            if self.gkind == "xnor":
                out = 1 - out
        elif self.gkind == "not":
            out = 1 - ls[0]
        else:
            raise ValueError(f"未知门类型 {self.gkind}")
        return self.vol + (self.voh - self.vol) * out


def _softmin(a, b, k=0.05):
    """平滑取小：结果略低于 min(a,b)，两头都不过冲。"""
    m = min(a, b)
    return m - k * math.log(math.exp(-(a - m) / k) + math.exp(-(b - m) / k))


class Regulator(Behavioral):
    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.vnom = el.num("vout", 5.0)
        self.rout = 0.5

    def func(self, x):
        vin = x[self.ni[0]].real
        return _softmin(self.vnom, vin - 0.4)


class DAC(Behavioral):
    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.bits = int(el.num("bits", 8))
        self.rout = 100.0
        self.vref = el.num("vref", 5.0)
        self.src_in = ni[:self.bits]
        self.out = ni[-1]

    def func(self, x):
        code = 0
        for i, j in enumerate(self.src_in):
            if x[j].real > 2.5:
                code |= 1 << i
        return self.vref * code / (1 << self.bits)


class ADC(Dev):
    """并行比较型 ADC：bits 个输出脚，各自一个行为电压源。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.bits = int(el.num("bits", 8))
        self.vref = el.num("vref", 5.0)
        self.ain = ni[0]
        self.outs = ni[1:]
        self.branches = []
        self.ints = []
        for k in range(self.bits):
            self.ints.append(net.index[f"#{el.name}_{k}"])
            self.branches.append(net.branch())

    def stamp(self, st, x, mode, ctx):
        vin = x[self.ain].real
        for k in range(self.bits):
            thr = (k + 0.5) * self.vref / (1 << self.bits)
            val = 5.0 * (1.0 / (1.0 + math.exp(-(vin - thr) / 0.02)))
            if mode == "ac":
                val = 0.0
            st.vrow(self.branches[k], self.ints[k], 0, val)
            st.cond(self.ints[k], self.outs[k], 1.0 / 100.0)

    def current(self, x, mode, ctx):
        return 0j


class Timer555(Behavioral):
    """行为级 555：比较器 + RS 锁存 + 放电管，只在瞬态里有意义。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.rout = 10.0
        self.q = 0
        self.out = ni[2]           # 555 的输出是 3 脚，不是最后一个引脚

    def reset(self):
        self.q = 0

    def prestep(self, x):
        gnd = 0.0
        vcc = x[self.ni[7]].real
        if x[self.ni[3]].real < 0.7:
            self.q = 0
        elif vcc > 0.5:
            if x[self.ni[1]].real < vcc / 3:
                self.q = 1
            elif x[self.ni[5]].real > 2 * vcc / 3:
                self.q = 0

    def func(self, x):
        return x[self.ni[7]].real if self.q else 0.0

    def extra_stamp(self, st, x, mode, ctx):
        # 放电脚：输出低时导通（对地 10Ω），高时高阻
        st.cond(self.ni[6], 0, 10.0 if not self.q else 1e-7)


# ---------------------------------------------------------------- 晶闸管类
class Thyristor(Dev):
    """单向晶闸管：门极触发后自锁导通，电流过零释放。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.vf = 1.0
        self.on = False
        self.vt = VT

    def reset(self):
        self.on = False

    def prestep(self, x):
        vg = x[self.ni[2]].real
        va = x[self.ni[0]].real
        vk = x[self.ni[1]].real
        if not self.on and (vg > 0.7 or (va - vk) > 20):
            self.on = True
        elif self.on and (va - vk) < 0:
            self.on = False

    def stamp(self, st, x, mode, ctx):
        a, k, g = self.ni
        on = self.on or (mode == "dc" and x[g].real > 0.7)
        if not on:
            st.cond(a, k, 1e-9)
            return
        v = (x[a] - x[k]).real
        i = 0.05 * (math.exp(min((v - self.vf) / (0.1), 20.0)) - 1)
        gd = 0.5 * math.exp(min((v - self.vf) / 0.1, 20.0))
        st.cond(a, k, gd)
        if mode != "ac":
            st.cur(a, k, i - gd * v)

    def current(self, x, mode, ctx):
        on = self.on or (mode == "dc" and abs(x[self.ni[2]].real) > 0.7)
        if not on:
            return (x[self.ni[0]] - x[self.ni[1]]) * 1e-9
        v = (x[self.ni[0]] - x[self.ni[1]]).real
        return 0.05 * (math.exp(min((v - self.vf) / 0.1, 20.0)) - 1)


class Triac(Thyristor):
    """双向晶闸管：正反向都导通。"""

    def stamp(self, st, x, mode, ctx):
        a, k, g = self.ni
        on = self.on or (mode == "dc" and abs(x[g].real) > 0.7)
        if not on:
            st.cond(a, k, 1e-9)
            return
        v = (x[a] - x[k]).real
        av = abs(v)
        i = 0.05 * (math.exp(min((av - self.vf) / 0.1, 20.0)) - 1) * (1 if v >= 0 else -1)
        gd = 0.5 * math.exp(min((av - self.vf) / 0.1, 20.0))
        st.cond(a, k, gd)
        if mode != "ac":
            st.cur(a, k, i - gd * v)

    def prestep(self, x):
        vg = x[self.ni[2]].real
        v = x[self.ni[0]].real - x[self.ni[1]].real
        if not self.on and (abs(vg) > 0.7 or abs(v) > 20):
            self.on = True
        elif self.on and abs(v) < 0.2:
            self.on = False


class Diac(Dev):
    """双向触发二极管：|v| 超过 vbo 后进入负阻，用双段电阻近似。"""

    def __init__(self, net, el, ni):
        super().__init__(net, el, ni)
        self.vbo = 30.0

    def stamp(self, st, x, mode, ctx):
        v = (x[self.ni[0]] - x[self.ni[1]]).real
        g = 1e-9 if abs(v) < self.vbo else 1.0
        st.cond(self.ni[0], self.ni[1], g)

    def current(self, x, mode, ctx):
        v = (x[self.ni[0]] - x[self.ni[1]]).real
        return v * (1e-9 if abs(v) < self.vbo else 1.0)


# ---------------------------------------------------------------- 网表
INTERNAL_BEHAVIOR = {"opamp", "gate", "regulator", "dac", "timer"}
CHIP_AS_GATE = catalog.CHIP_GATES
GATE_OF_CHIP = {
    "7400": "nand", "7404": "not", "7432": "or", "7440": "nand",
    "741G32": "or", "4068": "nand", "4072": "or",
}


class Netlist:
    def __init__(self, circuit):
        self.c = circuit
        self._collect()
        self._branches = 0
        self.devices = []
        self.by_name = {}
        for name in circuit.order:
            dev = self._build(circuit.elements[name])
            self.devices.append(dev)
            self.by_name[name] = dev
        for dev in self.devices:                     # 受控源要等其他元件都建好
            if hasattr(dev, "link"):
                dev.link(self)
        self.m = self._branches

    # ---- 节点 ----
    def _internals(self, el):
        t1, t2 = el.type1, el.type2
        if t1 == "voltage" and t2 == "battery":
            return ["#" + el.name]
        if t1 in INTERNAL_BEHAVIOR:
            return ["#" + el.name]
        if t1 == "adc":
            bits = int(el.num("bits", 8))
            return [f"#{el.name}_{k}" for k in range(bits)]
        return []

    def _collect(self):
        c = self.c
        names = []
        seen = set()

        def add(raw):
            r = c._root(raw)
            if r not in seen:
                seen.add(r)
                names.append(r)

        for n in list(c.nodes):
            add(n)
        for name in c.order:
            el = c.elements[name]
            for i, pin in enumerate(el.pins):
                if pin is None:
                    raise ValueError(
                        f"元件 {el.name} 第 {i + 1} 脚未连接（用 connect 接上）")
                add(pin)
        if not names:
            raise ValueError("电路里没有任何节点")
        for name in c.order:
            el = c.elements[name]
            for nm in self._internals(el):
                if nm not in seen:
                    seen.add(nm)
                    names.append(nm)

        gnd = None
        for cand in ("gnd", "0"):
            if cand in names:
                gnd = cand
                break
        if gnd is None:
            gnd = names[0]
            c._warnings.append(f"没有名为 gnd/0 的节点，暂用 {gnd!r} 作参考地")
            names.remove(gnd)
            names.insert(0, gnd)
            self.names = names
            self.index = {n: i for i, n in enumerate(names)}
            self.ground = gnd
            return
        names.remove(gnd)
        names.insert(0, gnd)
        self.names = names
        self.index = {n: i for i, n in enumerate(names)}
        self.ground = gnd

    @property
    def n(self):
        return len(self.names) - 1

    def node_of(self, el, i):
        return self.index[self.c._root(el.pins[i])]

    def branch(self):
        b = self._branches
        self._branches += 1
        return (self.n + 1) + b    # 支路行号紧跟在节点行之后（含地行）

    # ---- 器件工厂 ----
    def _build(self, el):
        t1, t2 = el.type1, el.type2
        ni = [self.node_of(el, i) for i in range(len(el.pins))]
        if t1 == "wire":
            if t2 == "ideal":
                return WireIdeal(self, el, ni)
            return Resistor(self, el, ni)
        if t1 == "resistor":
            if t2 == "varistor":
                return Varistor(self, el, ni)
            if t2 == "thermistor":
                return Thermistor(self, el, ni)
            if t2 == "potentiometer":
                return Potentiometer(self, el, ni)
            return Resistor(self, el, ni)
        if t1 == "capacitor":
            return Capacitor(self, el, ni)
        if t1 == "inductor":
            return Inductor(self, el, ni)
        if t1 == "transformer":
            return Transformer(self, el, ni)
        if t1 == "voltage":
            return Battery(self, el, ni) if t2 == "battery" else VSource(self, el, ni)
        if t1 == "current":
            return ISource(self, el, ni)
        if t1 == "controlled":
            return {"vcvs": VCVS, "vccs": VCCS,
                    "cccs": CCCS, "ccvs": CCVS}[t2](self, el, ni)
        if t1 == "diode":
            return Diode(self, el, ni)
        if t1 == "transistor":
            return BJT(self, el, ni)
        if t1 == "mosfet":
            return MOSFET(self, el, ni)
        if t1 == "thyristor":
            return Thyristor(self, el, ni)
        if t1 == "triac":
            return Triac(self, el, ni)
        if t1 == "diac":
            return Diac(self, el, ni)
        if t1 == "opamp":
            return Opamp(self, el, ni)
        if t1 == "gate":
            return Gate(self, el, ni)
        if t1 in ("ic74", "ic4000"):
            g = Gate(self, el, ni, kind=GATE_OF_CHIP[t2])
            g.src_in = ni[:-1]
            return g
        if t1 == "regulator":
            return Regulator(self, el, ni)
        if t1 == "dac":
            return DAC(self, el, ni)
        if t1 == "adc":
            return ADC(self, el, ni)
        if t1 == "timer":
            return Timer555(self, el, ni)
        raise NotImplementedError(f"{t1}.{t2} 还没有可用的仿真模型")

    # ---- 采样 ----
    def sample(self, x, mode, ctx, probes=None):
        out = {}
        c = self.c
        for pr in (c._probes if probes is None else probes):
            if pr.kind == "V":
                out[pr.name] = x[self.index[c._root(pr.target)]]
            else:
                dev = self.by_name[pr.target]
                out[pr.name] = dev.current(x, mode, ctx)
        return out

    def currents(self, x, mode, ctx):
        res = {}
        for name, dev in self.by_name.items():
            try:
                res[name] = dev.current(x, mode, ctx)
            except Exception:
                res[name] = 0j
        return res


class Ctx:
    """求解上下文。quiet=True 时把所有独立源按 0 处理（噪声/符号分析用）。"""

    __slots__ = ("mode", "omega", "h", "t", "quiet")

    def __init__(self, mode="dc", omega=0.0, h=1.0, t=0.0, quiet=False):
        self.mode = mode
        self.omega = omega
        self.h = h
        self.t = t
        self.quiet = quiet


def lu_factor(A):
    """带部分主元的 LU 分解，噪声分析里一处分解、多次回代。"""
    n = len(A)
    LU = [[complex(v) for v in row] for row in A]
    perm = list(range(n))
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(LU[r][col]))
        if abs(LU[piv][col]) < 1e-30:
            raise SingularMatrix(f"矩阵奇异（第 {col} 列），噪声分析无法进行")
        if piv != col:
            LU[col], LU[piv] = LU[piv], LU[col]
            perm[col], perm[piv] = perm[piv], perm[col]
        pv = LU[col][col]
        for r in range(col + 1, n):
            f = LU[r][col] / pv
            LU[r][col] = f
            if f != 0:
                nr = LU[r]
                pr = LU[col]
                for k in range(col + 1, n):
                    nr[k] -= f * pr[k]
    return LU, perm


def lu_solve(LU, perm, b):
    n = len(LU)
    y = [b[perm[i]] for i in range(n)]
    for i in range(n):
        s = y[i]
        ri = LU[i]
        for k in range(i):
            s -= ri[k] * y[k]
        y[i] = s
    x = [0j] * n
    for i in range(n - 1, -1, -1):
        s = y[i]
        ri = LU[i]
        for k in range(i + 1, n):
            s -= ri[k] * x[k]
        x[i] = s / ri[i]
    return x


def _solve_ac(net, ctx, xop):
    """交流小信号：在工作点处**一次**线性化求解。

    不能用牛顿迭代从 0 开始跑 —— 那样三极管是在 v=0（截止）处线性化的，
    算出来的增益会差好几个数量级。交流模式下器件只出电导，系统是线性的，
    一次求解就是精确解。
    """
    st = System(net.n + 1, net.m)
    for dev in net.devices:
        dev.stamp(st, xop, "ac", ctx)
    st.gmin()
    A, z, idx = st.reduced()
    try:
        sol = solve_linear(A, z)
    except SingularMatrix as e:
        raise SingularMatrix(f"{e}（交流分析, f={ctx.omega / (2 * math.pi):g}Hz）") from None
    x = [0j] * (net.n + 1 + net.m)
    for k, row in enumerate(idx):
        x[row] = sol[k]
    return x


def _newton(net, ctx, x0=None, damping=1.0, maxit=150):
    n = net.n
    size = n + 1 + net.m
    x = list(x0) if x0 is not None else [0j] * size
    if len(x) < size:
        x = x + [0j] * (size - len(x))
    for it in range(maxit):
        st = System(n + 1, net.m)
        for dev in net.devices:
            dev.stamp(st, x, ctx.mode, ctx)
        st.gmin()
        try:
            A, z, idx = st.reduced()
            sol = solve_linear(A, z)
        except SingularMatrix as e:
            raise SingularMatrix(f"{e}（分析模式 {ctx.mode}, t={ctx.t:g}）") from None
        xn = [0j] * size
        for k, row in enumerate(idx):
            xn[row] = sol[k]
        dx = 0.0
        for i in range(1, n + 1):
            d = abs(xn[i] - x[i])
            if d > dx:
                dx = d
        if damping != 1.0:
            xn = [x[i] + damping * (xn[i] - x[i]) for i in range(len(xn))]
        x = xn
        if it >= 1 and dx < 1e-9:
            if not any(getattr(d, "hit_limit", False) for d in net.devices):
                return x
    raise ConvergenceError(f"牛顿迭代 {maxit} 次未收敛（模式 {ctx.mode}, t={ctx.t:g}）")
