"""02 · RC 充电：瞬态分析 + 探头 + 波形输出（终端 ASCII 与 SVG）。

对应原始 DSL：
    current.new.voltmeter("VM1", Vout)
    current.tran(1u, 10m)
    current.plot(VM1)
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import math
import os

from currentscript import Circuit, fmt

ckt = (Circuit("rc_charge")
       .node("in", "out", "gnd")
       .source("voltage").ac_pulse("V1", 0, 0, 5, "0", "1n", "10m", "1n", "20m")
       .element("resistor").fixed("R1", "1k")
       .element("capacitor").fixed("C1", "1u")
       .voltmeter("VM", "out")
       .connect("V1.1", "in", "R1.1")
       .connect("R1.2", "out", "C1.1")
       .connect("C1.2", "gnd", "V1.2")
       .tran("10u", "3m"))

res = ckt._res
ts, vs = res.series[0][1], res.series[0][2]

for t in (0.5e-3, 1e-3, 2e-3, 3e-3):
    i = min(range(len(ts)), key=lambda k: abs(ts[k] - t))
    theory = 5 * (1 - math.exp(-t / 1e-3))
    print(f"t={t*1e3:4.1f}ms  v={fmt(vs[i], ' V'):>9}   理论 {fmt(theory, ' V'):>9}")

plot = ckt.plot("VM")
print()
print(plot)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "rc_charge.svg")
print("\nSVG 已写入:", plot.save_svg(out))
