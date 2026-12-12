"""04 · 共射放大器：直流工作点 + 交流扫频 + 扫描曲线。

对应原始 DSL：
    current.dc()
    current.ac_scan("dec", 10, 1M, 10)
    current.dc_scan(...)
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from currentscript import Circuit, fmt

def amp(vcc="12", rb="470k", rc="2.2k", re="1k"):
    return (Circuit("ce_amp")
            .node("vcc", "gnd", "b", "c", "e")
            .source("voltage").dc("V1", vcc)
            .element("resistor").fixed("Rb", rb)
            .element("resistor").fixed("Rc", rc)
            .element("resistor").fixed("Re", re)
            .element("transistor").npn("Q1")
            .connect("V1.1", "vcc", "Rb.1", "Rc.1")
            .connect("Rb.2", "b", "Q1.2")
            .connect("Rc.2", "c", "Q1.1")
            .connect("Q1.3", "e", "Re.1")
            .connect("Re.2", "gnd", "V1.2"))

ckt = amp().dc()
vb, vc, ve = (ckt.get_voltage(n).real for n in ("b", "c", "e"))
print(f"工作点: Vb={fmt(vb,' V')}  Vc={fmt(vc,' V')}  Ve={fmt(ve,' V')}  "
      f"Vce={fmt(vc-ve,' V')}  Ic={fmt(ckt.get_current('Q1'),' A')}")

# 直流扫描：看 Vc 随基极偏置电阻变化
scan = amp()
scan.dc_scan("Rb", "100k", "470k", "20k")
series = {name: (xs, ys) for name, xs, ys in scan._res.series}
xs, ys = series["c"]
print("\nRb -> Vc:")
for x, y in zip(xs[::3], ys[::3]):
    print(f"  {fmt(x,'Ω'):>8}  {fmt(y,' V'):>9}")
