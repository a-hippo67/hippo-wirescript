"""currentscript - 链式电路描述与仿真库（纯标准库）。

    from currentscript import Circuit, math

    ckt = (Circuit("myCircuit")
           .node("Vcc", "gnd", "Vout")
           .source("voltage").dc("V1", "5")
           .element("resistor").fixed("R1", "1k")
           .element("capacitor").fixed("C1", "1u")
           .connect("V1.1", "Vcc", "R1.1")
           .connect("R1.2", "Vout", "C1.1")
           .connect("C1.2", "gnd", "V1.2")
           .dc().print_all())
"""
from .core import Circuit, Element, KindSelector, Node, Probe
from .units import fmt, parse
from . import mathx as math
from .plot import Plot
from .solver import ConvergenceError, SingularMatrix
from .analysis import FourierResult, NoiseResult
from .symbolic import Tf

__version__ = "1.1.0"
__all__ = ["Circuit", "parse", "fmt", "math", "Plot",
           "ConvergenceError", "SingularMatrix", "Tf", "NoiseResult", "FourierResult",
           "Element", "Node", "Probe", "KindSelector"]
