"""单位后缀解析与工程计数法格式化。

支持 k / M / G / m / u / n / p / f 前缀，Hz、H、F、V、A、ohm、Ω、s 等单位尾巴。
例：``1k`` -> 1000.0，``4.7k`` -> 4700.0，``100uH`` -> 1e-4，``1kHz`` -> 1000.0。
"""
import re

_NUM = re.compile(r"^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*([a-zA-ZµμΩ]*)\s*$")

_SCALE = {
    "": 1.0, "k": 1e3, "K": 1e3, "M": 1e6, "G": 1e9,
    "m": 1e-3, "u": 1e-6, "µ": 1e-6, "μ": 1e-6,
    "n": 1e-9, "p": 1e-12, "f": 1e-15,
}
_UNIT_LETTERS = set("vafhs")          # 单位本体，可剥离
_SUFFIXES = (("G", 1e9), ("M", 1e6), ("k", 1e3), ("", 1.0),
             ("m", 1e-3), ("u", 1e-6), ("n", 1e-9), ("p", 1e-12), ("f", 1e-15))


def parse(value):
    """把 ``"1k"`` / ``1000`` 统一成 float。无法解析时抛 ValueError。"""
    if isinstance(value, bool):
        raise TypeError("布尔值不是合法数值")
    if isinstance(value, (int, float)):
        return float(value)
    if not isinstance(value, str):
        raise TypeError(f"无法解析数值类型: {type(value).__name__}")

    m = _NUM.match(value)
    if not m:
        raise ValueError(f"无法解析数值: {value!r}")
    num, suffix = float(m.group(1)), m.group(2)
    if not suffix:
        return num

    low = suffix.lower()
    if low.endswith("hz"):
        suffix = suffix[:-2]
    elif low.endswith("ohm"):
        suffix = suffix[:-3]
    # 剥掉单位本体字母（H/F/V/A/S/W），但保留单独一个前缀字母，如 "1m"
    while len(suffix) > 1 and suffix[-1].lower() in "hfvwas":
        suffix = suffix[:-1]
    if len(suffix) == 1 and suffix.lower() in _UNIT_LETTERS:
        suffix = ""
    if not suffix:
        return num
    if suffix.lower() in ("meg", "mega"):
        return num * 1e6
    if suffix not in _SCALE:
        raise ValueError(f"未知单位前缀 {suffix!r}（原值 {value!r}）")
    return num * _SCALE[suffix]


def fmt(value, unit=""):
    """工程计数法输出，保留 4 位有效数字。"""
    v = float(value.real if isinstance(value, complex) else value)
    a = abs(v)
    if a == 0.0:
        return f"0{unit}"
    for suffix, scale in _SUFFIXES:
        if a >= scale * 0.9995:
            return f"{v / scale:.4g}{suffix}{unit}"
    return f"{v:.4g}{unit}"
