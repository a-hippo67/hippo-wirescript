"""元件目录：type1 -> type2 -> 规格（引脚数 / 参数名 / 默认值）。

引脚约定（文档里没写死，这里统一）：
- 两端器件：1=A(+)、2=K(-)；电阻电容电感同理 1/2。
- 三极管：1=C、2=B、3=E；MOSFET：1=D、2=G、3=S。
- 运放：1=IN+、2=IN-、3=OUT；稳压器：1=IN、2=GND、3=OUT。
- 门电路：前 n 个是输入，最后一个是输出；not 只有 1 入 1 出。
- 555：1=GND 2=TRIG 3=OUT 4=RESET 5=CTRL 6=THR 7=DIS 8=VCC。
- 变压器：1=P1 2=P2 3=S1 4=S2。
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class Spec:
    pins: object                 # int 或 callable(params)->int
    params: tuple = ()
    defaults: tuple = ()

    def pin_count(self, params):
        return int(self.pins(params)) if callable(self.pins) else int(self.pins)


def _gate_pins(params):
    return int(float(params.get("inputs", 2))) + 1


def _adc_pins(params):
    return 1 + int(float(params.get("bits", 8)))


def _dac_pins(params):
    return int(float(params.get("bits", 8))) + 1


_PASSIVE = {
    "wire": {
        "ideal": Spec(2),
        "resistive": Spec(2, ("r",), ("0.01",)),
    },
    "resistor": {
        "fixed": Spec(2, ("r",), ("1k",)),
        "varistor": Spec(2, ("r", "v_break"), ("1k", "10")),
        "thermistor": Spec(2, ("r", "temp"), ("10k", "25")),
        "potentiometer": Spec(3, ("r", "pos"), ("10k", "0.5")),
    },
    "capacitor": {
        "fixed": Spec(2, ("c",), ("1u",)),
        "polarized": Spec(2, ("c", "vmax"), ("100u", "16")),
    },
    "inductor": {"fixed": Spec(2, ("l",), ("100uH",))},
    "transformer": {"ideal": Spec(4, ("ratio", "l"), ("1", "1mH"))},
}

_SEMI = {
    "diode": {
        "general": Spec(2, ("model",), ("default_diode",)),
        "led": Spec(2, ("model", "color"), ("default_led", "red")),
        "zener": Spec(2, ("model", "vz"), ("default_zener", "5.1")),
        "schottky": Spec(2, ("model",), ("default_schottky",)),
        "varactor": Spec(2, ("model",), ("default_varactor",)),
    },
    "transistor": {
        "npn": Spec(3, ("model",), ("default_npn",)),
        "pnp": Spec(3, ("model",), ("default_pnp",)),
        "darlington_npn": Spec(3, ("model",), ("default_darlington_npn",)),
        "darlington_pnp": Spec(3, ("model",), ("default_darlington_pnp",)),
    },
    "mosfet": {
        "n": Spec(3, ("model",), ("default_nmos",)),
        "p": Spec(3, ("model",), ("default_pmos",)),
    },
    "thyristor": {"general": Spec(3, ("model",), ("default_thyristor",))},
    "triac": {"general": Spec(3, ("model",), ("default_triac",))},
    "diac": {"general": Spec(2, ("model",), ("default_diac",))},
}

_SOURCE = {
    "voltage": {
        "dc": Spec(2, ("v",), ("5",)),
        "ac_sin": Spec(2, ("voff", "vamp", "freq"), ("0", "1", "1kHz")),
        "ac_pulse": Spec(2, ("voff", "v1", "v2", "td", "tr", "tw", "tf", "period"),
                         ("0", "0", "5", "0", "1u", "1m", "1u", "2m")),
        "ac_square": Spec(2, ("voff", "vamp", "freq", "duty"), ("0", "5", "1kHz", "0.5")),
        "ac_sawtooth": Spec(2, ("voff", "vamp", "freq"), ("0", "5", "1kHz")),
        "ac_triangle": Spec(2, ("voff", "vamp", "freq"), ("0", "5", "1kHz")),
        "battery": Spec(2, ("v", "r"), ("9", "0.5")),
    },
    "current": {"dc": Spec(2, ("i",), ("0.1",))},
    # 受控源：1=c+ 2=c- 3=o+ 4=o-（vcvs/vccs）；cccs/ccvs 只有 1=o+ 2=o-，控制量用 ctrl 指元件名
    "controlled": {
        "vcvs": Spec(4, ("gain",), ("10",)),
        "vccs": Spec(4, ("gm",), ("0.01",)),
        "cccs": Spec(2, ("ctrl", "gain"), ("", "1")),
        "ccvs": Spec(2, ("ctrl", "gain"), ("", "1")),
    },
}

_IC = {
    "opamp": {
        "general": Spec(3, ("model",), ("default_opamp",)),
        "rail": Spec(3, ("model",), ("default_rail_opamp",)),
    },
    "timer": {"555": Spec(8)},
    "gate": {
        "and": Spec(_gate_pins, ("inputs",), ("2",)),
        "nand": Spec(_gate_pins, ("inputs",), ("2",)),
        "or": Spec(_gate_pins, ("inputs",), ("2",)),
        "nor": Spec(_gate_pins, ("inputs",), ("2",)),
        "xor": Spec(_gate_pins, ("inputs",), ("2",)),
        "xnor": Spec(_gate_pins, ("inputs",), ("2",)),
        "not": Spec(2),
    },
    "ic74": {
        "7400": Spec(3), "7404": Spec(2), "7432": Spec(3),
        "7440": Spec(3), "741G32": Spec(3),
    },
    "ic4000": {k: Spec(3) for k in ("4068", "4072")},
    "regulator": {
        "78xx": Spec(3, ("vout",), ("5",)),
        "317": Spec(3, ("vout",), ("1.25",)),
    },
    "adc": {"general": Spec(_adc_pins, ("bits",), ("8",))},
    "dac": {"general": Spec(_dac_pins, ("bits",), ("8",))},
}

CATALOG = {
    "element": {**_PASSIVE, **_SEMI},
    "source": _SOURCE,
    "ic": _IC,
}

# 74/4000 系列芯片映射到等效门（单门行为模型）
CHIP_GATES = {
    "7400": ("nand", 2), "7404": ("not", 1), "7432": ("or", 2),
    "7440": ("nand", 4), "741G32": ("or", 2),
    "4068": ("nand", 8), "4072": ("or", 2),
}


def get(group, type1, type2):
    g = CATALOG.get(group)
    if g is None:
        raise KeyError(f"未知元件大类 {group!r}，可选: {', '.join(CATALOG)}")
    sub = g.get(type1)
    if sub is None:
        raise KeyError(f"{group} 下没有 {type1!r}，可选: {', '.join(g)}")
    spec = sub.get(type2)
    if spec is None:
        raise KeyError(f"{group}.{type1} 下没有 {type2!r}，可选: {', '.join(sub)}")
    return spec


def has(group, type1, type2):
    return type2 in CATALOG.get(group, {}).get(type1, {})


def kinds(group, type1):
    return tuple(CATALOG.get(group, {}).get(type1, {}))


def type1s(group):
    return tuple(CATALOG.get(group, {}))
