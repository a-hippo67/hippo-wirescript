"""链式电路描述层。

一行一个动作，每个动作都返回 circuit 本身，所以可以无限往下接：

    ckt = (Circuit("myCircuit")
           .node("Vcc", "gnd", "Vout")
           .source("voltage").dc("V1", "5")
           .element("resistor").fixed("R1", "1k")
           .element("resistor").fixed("R2", "1k")
           .connect("V1.1", "Vcc", "R1.1")
           .connect("R1.2", "Vout", "R2.1")
           .connect("R2.2", "gnd", "V1.2")
           .dc().print_all())

命名空间在 Python 里就是对象本身，不再需要 namespace/using 关键字。
"""
from __future__ import annotations

from . import catalog
from .units import parse, fmt

__all__ = ["Circuit", "Element", "Node", "Probe", "KindSelector"]

# Python 标识符放不下的类型名，给个别名
_ALIAS = {"t555": "555", "five55": "555", "five55_": "555",
          "timer555": "555", "uA741": "general"}


class Node:
    __slots__ = ("name",)

    def __init__(self, name):
        self.name = name

    def __repr__(self):
        return f"Node({self.name!r})"

    def __str__(self):
        return self.name

    def __hash__(self):
        return hash(self.name)

    def __eq__(self, other):
        return isinstance(other, Node) and other.name == self.name


class Element:
    """一个元件实例。引脚是网络名，connect 时才绑定。"""

    __slots__ = ("circuit", "group", "spec", "type1", "type2", "name", "params", "pins")

    def __init__(self, circuit, group, spec, type1, type2, name, params):
        self.circuit = circuit
        self.group = group
        self.spec = spec
        self.type1 = type1
        self.type2 = type2
        self.name = name
        self.params = params                       # 已解析：数字或字符串
        self.pins = [None] * spec.pin_count(params)

    # ---- 参数读取 ----
    def get(self, key, default=None):
        v = self.params.get(key, default)
        return v

    def num(self, key, default=0.0):
        v = self.params.get(key, default)
        if v is None:
            return float(default)
        try:
            return parse(v)
        except (TypeError, ValueError):
            return float(default)

    def text(self, key, default=""):
        v = self.params.get(key, default)
        return default if v is None else str(v)

    # ---- 引脚 ----
    def free_pin(self):
        for i, p in enumerate(self.pins):
            if p is None:
                return i
        raise ValueError(f"元件 {self.name} 的引脚已全部连接")

    def pin(self, index):
        if index < 0 or index >= len(self.pins):
            raise IndexError(f"元件 {self.name} 只有 {len(self.pins)} 个引脚")
        if self.pins[index] is None:
            self.pins[index] = f"_{self.name}_{index + 1}"
            self.circuit._declare(self.pins[index])
        return self.pins[index]

    def __repr__(self):
        return f"<{self.name}: {self.type1}.{self.type2}>"


class Probe:
    """电压表/电流表，分析时采样。"""

    __slots__ = ("name", "kind", "target")

    def __init__(self, name, kind, target):
        self.name = name
        self.kind = kind            # "V" 或 "I"
        self.target = target

    def __repr__(self):
        return f"<Probe {self.name} {self.kind}({self.target})>"


class KindSelector:
    """``ckt.element("resistor")`` 返回它，再点第二级类型。"""

    __slots__ = ("circuit", "group", "type1")

    def __init__(self, circuit, group, type1):
        if type1 not in catalog.CATALOG.get(group, {}):
            raise KeyError(
                f"{group} 下没有 {type1!r}，可选: {', '.join(catalog.type1s(group))}")
        self.circuit = circuit
        self.group = group
        self.type1 = type1

    def __getattr__(self, type2):
        if type2.startswith("_"):
            raise AttributeError(type2)
        real = _ALIAS.get(type2, type2[:-1] if type2.endswith("_") else type2)
        if not catalog.has(self.group, self.type1, real):
            raise AttributeError(
                f"{self.type1} 下没有 {real!r}；可选: {', '.join(catalog.kinds(self.group, self.type1))}")

        def make(name, *params, **kw):
            return self.circuit._make(self.group, self.type1, real, name, params, kw)

        make.__name__ = f"{self.type1}_{real}"
        return make

    def __call__(self, type2, name, *params, **kw):
        return self.circuit._make(self.group, self.type1, type2, name, params, kw)

    def __repr__(self):
        return f"<selector {self.group}.{self.type1}>"


class _NewProxy:
    """``ckt.new.element(...)`` 的兼容入口，语义与顶层方法一致。"""

    __slots__ = ("ckt",)

    def __init__(self, ckt):
        self.ckt = ckt

    def node(self, *names):
        return self.ckt.node(*names)

    def element(self, *a, **k):
        return self.ckt.element(*a, **k)

    def source(self, *a, **k):
        return self.ckt.source(*a, **k)

    def ic(self, *a, **k):
        return self.ckt.ic(*a, **k)

    def voltmeter(self, name, node):
        return self.ckt.voltmeter(name, node)

    def ammeter(self, name, element):
        return self.ckt.ammeter(name, element)


class Circuit:
    """一块电路（就是一个命名空间）。所有构建方法返回 self。"""

    def __init__(self, name="circuit"):
        self.name = name
        self.nodes = {}                 # 声明过的节点名 -> Node
        self.elements = {}              # 元件名 -> Element
        self.order = []                 # 创建顺序
        self._parent = {}               # 并查集：网络名 -> 父
        self._probes = []
        self._res = None
        self._noise = None
        self._warnings = []
        self._seq = 0

    # ------------------------------------------------------------------ 节点
    def _declare(self, name):
        if name not in self._parent:
            self._parent[name] = name
            self.nodes.setdefault(name, Node(name))
        return name

    def _root(self, name):
        p = self._parent
        while p[name] != name:
            p[name] = p[p[name]]
            name = p[name]
        return name

    def _merge(self, a, b):
        ra, rb = self._root(a), self._root(b)
        if ra == rb:
            return ra
        if rb in ("gnd", "0"):
            ra, rb = rb, ra
        # 用户声明的节点名优先于自动生成的引脚名（"_R1_2" 这种）
        if ra.startswith("_") and not rb.startswith("_"):
            ra, rb = rb, ra
        self._parent[rb] = ra
        # 节点对象统一挂到根名上，方便查询
        self.nodes.pop(rb, None)
        return ra

    def node(self, *names):
        for n in names:
            if not isinstance(n, str) or not n:
                raise ValueError("节点名必须是非空字符串")
            self._declare(n)
        return self

    def ground(self, name="gnd"):
        """把某个节点设为参考地（0V）。默认节点名 gnd 自动当地。"""
        if name != "gnd":
            self._declare("gnd")
            self._declare(name)
            self._merge(name, "gnd")
        else:
            self._declare("gnd")
        return self

    # ---------------------------------------------------------------- 元件创建
    def element(self, type1, type2=None, name=None, *params, **kw):
        if type2 is None:
            return KindSelector(self, "element", type1)
        return self._make("element", type1, type2, name, params, kw)

    def source(self, type1, type2=None, name=None, *params, **kw):
        if type2 is None:
            return KindSelector(self, "source", type1)
        return self._make("source", type1, type2, name, params, kw)

    def ic(self, type1, type2=None, name=None, *params, **kw):
        if type2 is None:
            return KindSelector(self, "ic", type1)
        return self._make("ic", type1, type2, name, params, kw)

    @property
    def new(self):
        return _NewProxy(self)

    def _make(self, group, type1, type2, name, args=(), kw=None):
        kw = dict(kw or {})
        spec = catalog.get(group, type1, type2)
        if not isinstance(name, str) or not name:
            raise ValueError("元件名必须是非空字符串")
        if name in self.elements:
            raise ValueError(f"元件名重复: {name}")
        if len(args) == 1 and isinstance(args[0], (list, tuple)) and not kw:
            args = tuple(args[0])
        if len(args) > len(spec.params):
            raise ValueError(
                f"{type1}.{type2} 最多接受 {len(spec.params)} 个参数，收到 {len(args)}")

        params = {}
        for i, key in enumerate(spec.params):
            if i < len(args):
                params[key] = _normalize(args[i])
            elif key in kw:
                params[key] = _normalize(kw.pop(key))
            elif i < len(spec.defaults):
                params[key] = _normalize(spec.defaults[i])
            else:
                params[key] = None
        if kw:
            raise TypeError(f"{type1}.{type2} 不认识参数: {', '.join(kw)}")

        el = Element(self, group, spec, type1, type2, name, params)
        self.elements[name] = el
        self.order.append(name)
        return self

    def define(self, name, *params, **kw):
        """修改已建元件参数（只覆盖给出的项）。"""
        el = self._elem(name)
        if len(params) == 1 and isinstance(params[0], (list, tuple)):
            params = tuple(params[0])
        limit = len(el.spec.params)
        if len(params) > limit:
            raise ValueError(f"{el.name} 最多 {limit} 个参数")
        for i, v in enumerate(params):
            el.params[el.spec.params[i]] = _normalize(v)
        for k, v in kw.items():
            if k not in el.spec.params:
                raise TypeError(f"{el.name} 没有参数 {k!r}")
            el.params[k] = _normalize(v)
        self._res = None
        return self

    # ---------------------------------------------------------------- 连接
    def _elem(self, name):
        try:
            return self.elements[name]
        except KeyError:
            raise KeyError(f"没有元件 {name!r}") from None

    def _endpoint(self, ep):
        if isinstance(ep, Element):
            return self._root(ep.pin(ep.free_pin()))
        if isinstance(ep, str):
            if "." in ep:
                en, pn = ep.rsplit(".", 1)
                if en in self.elements and pn.isdigit():
                    el = self.elements[en]
                    return self._root(el.pin(int(pn) - 1))
            if ep in self.elements:
                el = self.elements[ep]
                return self._root(el.pin(el.free_pin()))
            return self._declare(ep)
        raise TypeError(f"无法识别的连接端点: {ep!r}")

    def connect(self, *endpoints, ohms=None):
        """把端点串成一条链：connect(a, b, c) == a-b 且 b-c。

        ``ohms`` 给出时用有阻电线（wire.resistive）替代理想短接。
        """
        if len(endpoints) < 2:
            raise ValueError("connect 至少需要两个端点")
        nets = [self._endpoint(e) for e in endpoints]
        if ohms is None:
            for a, b in zip(nets, nets[1:]):
                self._merge(a, b)
        else:
            for a, b in zip(nets, nets[1:]):
                self._seq += 1
                wname = f"_w{self._seq}"
                spec = catalog.get("element", "wire", "resistive")
                el = Element(self, "element", spec, "wire", "resistive", wname,
                             {"r": parse(ohms)})
                el.pins = [a, b]
                self.elements[wname] = el
                self.order.append(wname)
        self._res = None
        return self

    def bind(self, a, b):
        """强制两个节点等同（0Ω 合并）。"""
        self._merge(self._endpoint(a), self._endpoint(b))
        self._res = None
        return self

    # ---------------------------------------------------------------- 探头
    def voltmeter(self, name, node):
        if not isinstance(node, str):
            raise TypeError("voltmeter 的节点必须是字符串")
        self._declare(node)
        self._probes.append(Probe(name, "V", node))
        return self

    def ammeter(self, name, element):
        self._elem(element)
        self._probes.append(Probe(name, "I", element))
        return self

    # ---------------------------------------------------------------- 分析
    def _analysis(self):
        from . import analysis
        return analysis

    def dc(self):
        self._analysis().run_dc(self)
        return self

    def dc_kcl(self):
        self._analysis().run_dc(self, linear_only=True)
        return self

    def dc_sim(self, transfer=1.0):
        self._analysis().run_dc(self, damping=float(transfer) or 1.0)
        return self

    def dc_scan(self, source, start, stop, step):
        self._analysis().run_dc_scan(self, source, start, stop, step)
        return self

    def ac_scan(self, kind, fstart, fstop, points):
        self._analysis().run_ac_scan(self, kind, fstart, fstop, int(points))
        return self

    def tran(self, step, stop):
        self._analysis().run_tran(self, step, stop)
        return self

    # ------------------------------------------------------- 符号 / 噪声 / 频谱
    def tf(self, out, src="V1"):
        """传递函数 H(s) = V(out)/X(src)。返回符号多项式对象。"""
        from .symbolic import transfer
        return transfer(self, out, src)

    def poles(self, src="V1"):
        """极点（det(G+sC)=0 的根）。"""
        from .symbolic import poles as _poles
        return _poles(self, src)

    def zeros(self, out, src="V1"):
        """传递函数的零点。"""
        return self.tf(out, src).zeros

    def noise(self, node, fstart, fstop, points=10, kind="dec"):
        """小信号噪声：返回 NoiseResult（.rms / .at(f) / .density）。"""
        return self._analysis().run_noise(self, node, fstart, fstop, points, kind)

    def fourier(self, probe, freq, harmonics=6):
        """对瞬态波形做谐波分解。"""
        return self._analysis().run_fourier(self, probe, freq, harmonics)

    def print_tf(self, out, src="V1"):
        h = self.tf(out, src)
        print(f"[{self.name}] {h}")
        for i, p in enumerate(h.poles or []):
            print(f"  极点 {i + 1}: {p.real:.6g}{p.imag:+.6g}j")
        for i, z in enumerate(h.zeros or []):
            print(f"  零点 {i + 1}: {z.real:.6g}{z.imag:+.6g}j")
        return self

    # ---------------------------------------------------------------- 结果
    def _ensure(self):
        if self._res is None:
            self.dc()
        return self._res

    def get_voltage(self, node):
        return self._ensure().voltage(node)

    def get_current(self, element):
        return self._ensure().current(element)

    def print_voltage(self, *nodes):
        res = self._ensure()
        for n in nodes:
            print(f"  {str(n):<12} {fmt(res.voltage(n), ' V')}")
        return self

    def print_current(self, *elements):
        res = self._ensure()
        for e in elements:
            print(f"  {str(e):<12} {fmt(res.current(e), ' A')}")
        return self

    def print_all(self):
        res = self._ensure()
        print(f"[{self.name}] {res.kind}")
        print("  节点电压:")
        for name in res.node_names:
            print(f"    {name:<12} {fmt(res.v[name], ' V')}")
        print("  元件电流:")
        for name in self.order:
            if name.startswith("_"):
                continue
            if name in res.i:
                print(f"    {name:<12} {fmt(res.i[name], ' A')}")
        return self

    def plot(self, *probes):
        from .plot import Plot
        res = self._ensure()
        return Plot.from_results(res, probes, title=self.name)

    # ---------------------------------------------------------------- 杂项
    def __repr__(self):
        return f"<Circuit {self.name!r}: {len(self.elements)} 元件, {len(self.nodes)} 节点>"

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _normalize(v):
    if v is None:
        return None
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return float(v)
    try:
        return parse(v)
    except (TypeError, ValueError, AttributeError):
        return v
