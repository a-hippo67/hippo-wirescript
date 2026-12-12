"""01 · 分压器：最少的链式写法，跑完直接打印结果。

对应原始 DSL：
    namespace myCircuit
    using namespace myCircuit
    current.new.node(...)
    current.new.source("voltage", "dc", "V1", [5])
    current.dc(); current.printAll()
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from currentscript import Circuit, fmt

ckt = (Circuit("myCircuit")
       .node("Vcc", "gnd", "Vout")
       .source("voltage").dc("V1", "5")
       .element("resistor").fixed("R1", "1k")
       .element("resistor").fixed("R2", "1k")
       .connect("V1.1", "Vcc", "R1.1")
       .connect("R1.2", "Vout", "R2.1")
       .connect("R2.2", "gnd", "V1.2")
       .dc().print_all())

print()
print("Vout =", fmt(ckt.get_voltage("Vout"), " V"))
print("I(V1) =", fmt(ckt.get_current("V1"), " A"), "（负号表示从正端流出）")
print("等效电阻 R1//R2 =", fmt(ckt.get_voltage("Vcc") / -ckt.get_current("V1"), " Ω"))
