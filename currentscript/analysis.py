"""分析驱动：直流 / 直流扫描 / 交流扫描 / 瞬态 / 噪声 / 傅里叶。"""
from __future__ import annotations

import cmath
import math

from .solver import (Ctx, Netlist, _newton, _solve_ac, lu_factor, lu_solve,
                     ConvergenceError, SingularMatrix, System)

__all__ = ["Results", "NoiseResult", "FourierResult",
           "run_dc", "run_dc_scan", "run_ac_scan", "run_tran",
           "run_noise", "run_fourier"]


class Results:
    def __init__(self, circuit, kind, x, net, ctx):
        self.circuit = circuit
        self.kind = kind
        self.x = x
        self.net = net
        self.ctx = ctx
        self.node_names = [n for n in net.names if not n.startswith("#")]
        self.v = {n: x[net.index[n]] for n in self.node_names}
        self.i = net.currents(x, ctx.mode, ctx)
        self.series = []

    def _idx(self, node):
        if not isinstance(node, str):
            raise TypeError("节点名必须是字符串")
        root = self.circuit._root(node) if node in self.circuit._parent else node
        if root not in self.net.index:
            raise KeyError(f"没有节点 {node!r}")
        return self.net.index[root]

    def voltage(self, node):
        return self.x[self._idx(node)]

    def current(self, element):
        if element not in self.net.by_name:
            raise KeyError(f"没有元件 {element!r}")
        return self.net.by_name[element].current(self.x, self.ctx.mode, self.ctx)

    def magnitude(self, node):
        return abs(self.voltage(node))

    def phase(self, node):
        return math.degrees(_phase(self.voltage(node)))

    def __repr__(self):
        return f"<Results {self.kind}: {len(self.node_names)} 节点>"


def _phase(z):
    try:
        return math.atan2(z.imag, z.real)
    except AttributeError:
        return 0.0 if z >= 0 else math.pi


def _probes(circuit):
    if circuit._probes:
        return list(circuit._probes)
    return [type("P", (), {"name": n, "kind": "V", "target": n})()
            for n in circuit.nodes]


def _linear_only(net):
    from . import solver
    linear = (solver.Resistor, solver.WireIdeal, solver.Capacitor, solver.Inductor,
              solver.Transformer, solver.VSource, solver.ISource, solver.Battery,
              solver.VCVS, solver.VCCS, solver.CCCS, solver.CCVS)
    for d in net.devices:
        if not isinstance(d, linear):
            return False
    return True


def run_dc(circuit, linear_only=False, damping=1.0):
    net = Netlist(circuit)
    if linear_only and not _linear_only(net):
        raise ValueError("dc_kcl 只适用于纯线性电路；含二极管/三极管/门电路请用 dc_sim()")
    ctx = Ctx("dc")
    x = _newton(net, ctx, damping=damping)
    for d in net.devices:
        d.commit(x, ctx)
    res = Results(circuit, "直流分析", x, net, ctx)
    circuit._res = res
    return res


def _set_source(circuit, name, value):
    """扫描时改一个元件的首个可扫参数：电源扫电压/电流，无源件扫主参数。"""
    el = circuit.elements.get(name)
    if el is None:
        raise KeyError(f"没有元件 {name!r}")
    order = ("v", "voff", "i", "r", "c", "l", "vz", "vout")
    if el.group != "source":
        order = ("r", "c", "l", "vz", "vout")
    for key in order:
        if key in el.params:
            el.params[key] = float(value)
            return el
    raise ValueError(f"{name} 没有可扫描的参数")


def run_dc_scan(circuit, source, start, stop, step):
    from .units import parse
    a, b, d = parse(start), parse(stop), abs(parse(step))
    if d == 0:
        raise ValueError("步长不能为 0")
    pts = int(round((b - a) / d)) + 1
    probes = _probes(circuit)
    xs = []
    data = {p.name: [] for p in probes}
    for k in range(pts):
        val = a + k * d
        _set_source(circuit, source, val)
        net = Netlist(circuit)
        ctx = Ctx("dc")
        x = _newton(net, ctx)
        xs.append(val)
        for p in probes:
            data[p.name].append(net.sample(x, "dc", ctx, probes)[p.name].real)
    net = Netlist(circuit)
    ctx = Ctx("dc")
    x = _newton(net, ctx)
    res = Results(circuit, "直流扫描", x, net, ctx)
    res.series = [(name, xs, ys) for name, ys in data.items()]
    circuit._res = res
    return res


def _freqs(kind, f1, f2, points):
    kind = kind.lower()
    if f1 <= 0 or f2 <= 0:
        raise ValueError("频率必须 > 0")
    out = []
    if kind in ("dec", "log"):
        per = max(1, points)
        n = int(round(math.log10(f2 / f1) * per))
        for i in range(n + 1):
            out.append(f1 * 10 ** (i / per))
    elif kind in ("lin", "linear"):
        n = max(1, points)
        for i in range(n + 1):
            out.append(f1 + (f2 - f1) * i / n)
    elif kind == "oct":
        per = max(1, points)
        n = int(round(math.log2(f2 / f1) * per))
        for i in range(n + 1):
            out.append(f1 * 2 ** (i / per))
    else:
        raise ValueError("ac_scan 类型只能是 dec / lin / oct")
    return out


def run_ac_scan(circuit, kind, fstart, fstop, points):
    from .units import parse
    f1, f2 = parse(fstart), parse(fstop)
    net = Netlist(circuit)
    op_ctx = Ctx("dc")
    try:
        xop = _newton(net, op_ctx)
    except (ConvergenceError, SingularMatrix) as exc:
        # 理想变压器/电感在直流下就是短路，会把交流源短掉；退化成零偏置线性化
        xop = [0j] * (net.n + 1 + net.m)
        circuit._warnings.append(f"交流分析：直流工作点未求出，改用零偏置（{exc}）")
    for d in net.devices:
        d.commit(xop, op_ctx)

    probes = _probes(circuit)
    fs = _freqs(kind, f1, f2, points)
    data = {p.name: [] for p in probes}
    for f in fs:
        ctx = Ctx("ac", omega=2 * math.pi * f)
        x = _solve_ac(net, ctx, xop)
        for p in probes:
            data[p.name].append(net.sample(x, "ac", ctx, probes)[p.name])
    ctx = Ctx("ac", omega=2 * math.pi * fs[-1])
    x = _solve_ac(net, ctx, xop)
    res = Results(circuit, "交流扫描", x, net, ctx)
    res.series = [(name, fs, [complex(v) for v in ys]) for name, ys in data.items()]
    res.freqs = fs
    circuit._res = res
    return res


def run_tran(circuit, step, stop):
    from .units import parse
    h = abs(parse(step))
    tstop = abs(parse(stop))
    if h <= 0:
        raise ValueError("时间步长必须 > 0")
    steps = int(round(tstop / h))
    if steps <= 0:
        raise ValueError("终止时间必须大于步长")

    net = Netlist(circuit)
    for d in net.devices:
        d.reset()
    op_ctx = Ctx("dc", t=0.0)
    x = _newton(net, op_ctx)
    for d in net.devices:
        d.commit(x, op_ctx)

    probes = _probes(circuit)
    ts = [0.0]
    data = {p.name: [net.sample(x, "dc", op_ctx, probes)[p.name].real] for p in probes}

    ctx = Ctx("tran", h=h)
    for k in range(steps):
        ctx.t = (k + 1) * h
        for d in net.devices:
            d.prestep(x)
        x = _newton(net, ctx, x0=x)
        for d in net.devices:
            d.commit(x, ctx)
        ts.append(ctx.t)
        sample = net.sample(x, "tran", ctx, probes)
        for p in probes:
            data[p.name].append(sample[p.name].real)

    res = Results(circuit, "瞬态分析", x, net, ctx)
    res.series = [(name, ts, ys) for name, ys in data.items()]
    circuit._res = res
    return res


# ---------------------------------------------------------------- 噪声
class NoiseResult:
    """输出噪声：每个频点的功率谱密度（V²/Hz）与积分后的总有效值。"""

    def __init__(self, node, freqs, psd, sources):
        self.node = node
        self.freqs = freqs
        self.psd = psd
        self.sources = sources          # [(元件名, 类型, A²/Hz)]

    def at(self, f):
        i = min(range(len(self.freqs)), key=lambda k: abs(self.freqs[k] - f))
        return math.sqrt(max(self.psd[i], 0.0))

    @property
    def rms(self):
        """对频率积分再开方，单位 V（假定 1Hz~fstop 全收）。"""
        total = 0.0
        for k in range(1, len(self.freqs)):
            df = self.freqs[k] - self.freqs[k - 1]
            total += 0.5 * (self.psd[k] + self.psd[k - 1]) * df
        return math.sqrt(max(total, 0.0))

    @property
    def density(self):
        """谱密度曲线（V/√Hz）。"""
        return [math.sqrt(max(v, 0.0)) for v in self.psd]

    def __repr__(self):
        return f"<Noise {self.node}: {self.sources.__len__()} 个噪声源, {self.rms:.4g} Vrms>"


def run_noise(circuit, node, fstart, fstop, points=10, kind="dec"):
    """小信号噪声分析：把每个器件的噪声电流注入网络，看它跑到输出端多大。"""
    from .units import parse
    f1, f2 = parse(fstart), parse(fstop)
    net = Netlist(circuit)
    op = Ctx("dc")
    xop = _newton(net, op)
    for d in net.devices:
        d.commit(xop, op)

    srcs = []
    for d in net.devices:
        for p, n, psd in d.noise(xop, op):
            if psd > 0:
                srcs.append((d.name, p, n, psd))

    root = circuit._root(node) if node in circuit._parent else node
    if root not in net.index:
        raise KeyError(f"没有节点 {node!r}")
    outn = net.index[root]

    fs = _freqs(kind, f1, f2, points)
    psd_out = []
    for f in fs:
        ctx = Ctx("ac", omega=2 * math.pi * f, quiet=True)
        st = System(net.n + 1, net.m)
        for d in net.devices:
            d.stamp(st, xop, "ac", ctx)
        A, _z, idx = st.reduced()
        LU, perm = lu_factor(A)
        pos = {orig: k for k, orig in enumerate(idx)}
        acc = 0.0
        for _name, p, n, psd in srcs:
            b = [0j] * len(idx)
            if p:
                b[pos[p]] += 1.0
            if n:
                b[pos[n]] -= 1.0
            sol = lu_solve(LU, perm, b)
            v = sol[pos[outn]] if outn else 0j
            acc += abs(v) ** 2 * psd
        psd_out.append(acc)

    summary = [(name, "热噪声" if _is_thermal(net, name) else "散粒/沟道")
               for name, _p, _q, _r in srcs]
    res = NoiseResult(root, fs, psd_out, summary)
    circuit._noise = res
    return res


def _is_thermal(net, name):
    from . import solver
    d = net.by_name.get(name)
    return isinstance(d, (solver.Resistor, solver.WireIdeal))


# ---------------------------------------------------------------- 傅里叶
class FourierResult:
    """瞬态波形的谐波分解。harm[k] 是第 k 次谐波的复振幅（峰值）。"""

    def __init__(self, probe, freq, dc, harm):
        self.probe = probe
        self.freq = freq
        self.dc = dc
        self.harm = harm

    def amp(self, k):
        return abs(self.harm[k]) if k in self.harm else 0.0

    @property
    def thd(self):
        """总谐波失真：sqrt(Σ|Hk|²)/|H1|，k≥2。"""
        base = self.amp(1)
        if base == 0:
            return float("inf")
        acc = sum(self.amp(k) ** 2 for k in self.harm if k >= 2)
        return math.sqrt(acc) / base

    def table(self):
        lines = [f"  谐波  频率(Hz)      幅值(V)     占比"]
        base = self.amp(1) or 1.0
        for k in sorted(self.harm):
            lines.append(f"  {k:>4}  {self.freq * k:>10.4g}  {self.amp(k):>10.5g}"
                         f"  {self.amp(k) / base:>8.3%}")
        lines.append(f"  直流分量 {self.dc:.5g} V，THD = {self.thd:.2%}")
        return "\n".join(lines)

    def __repr__(self):
        return f"<Fourier {self.probe} @{self.freq:g}Hz: THD {self.thd:.2%}>"


def run_fourier(circuit, probe, freq, harmonics=6):
    """对瞬态结果做单频 DFT：取最后整数个周期，避免频谱泄漏。"""
    from .units import parse
    freq = abs(parse(freq))
    if freq <= 0:
        raise ValueError("基频必须 > 0")
    res = circuit._res
    if res is None or not res.series:
        raise ValueError("先跑 tran() 再做傅里叶分析")
    series = {name: (xs, ys) for name, xs, ys in res.series}
    if probe not in series:
        raise KeyError(f"没有探头 {probe!r}，可选: {', '.join(series)}")
    ts, ys = series[probe]
    h = ts[1] - ts[0]
    nper = int(round(1.0 / (freq * h)))
    if nper < 8:
        raise ValueError("瞬态步长太粗，一个周期内不足 8 个点")
    total = len(ys)
    ncyc = total // nper
    if ncyc < 1:
        raise ValueError("仿真时长不足一个周期")
    window = ys[total - ncyc * nper:]
    n = len(window)
    harm = {}
    for k in range(1, harmonics + 1):
        # 窗口里有 ncyc 个周期，第 k 次谐波落在 bin k*ncyc，即按 nper 归一
        acc = 0j
        for i, y in enumerate(window):
            acc += y * cmath.exp(-2j * math.pi * k * i / nper)
        harm[k] = 2 * acc / n
    dc = sum(window) / n
    return FourierResult(probe, freq, dc, harm)
