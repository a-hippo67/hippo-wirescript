"""03 · 555 无稳态多谐振荡器：行为级模型，纯瞬态。

理论：f ≈ 1.44 / ((R1 + 2·R2)·C)
     R1=10k, R2=10k, C=1µF -> 周期 ≈ 20.8 ms
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from currentscript import Circuit

ckt = (Circuit("astable")
       .node("vcc", "gnd", "dis", "t", "out")
       .source("voltage").dc("V1", "5")
       .element("resistor").fixed("R1", "10k")
       .element("resistor").fixed("R2", "10k")
       .element("capacitor").fixed("C1", "1u")
       .ic("timer").t555("U1")
       .voltmeter("VOUT", "out")
       .voltmeter("VCAP", "t")
       .connect("V1.1", "vcc", "R1.1", "U1.8", "U1.4")   # VCC / RESET
       .connect("R1.2", "dis", "U1.7", "R2.1")            # DIS
       .connect("R2.2", "t", "U1.2", "U1.6", "C1.1")      # TRIG / THR
       .connect("C1.2", "gnd", "V1.2", "U1.1", "U1.5")    # GND / CTRL
       .connect("U1.3", "out")
       .tran("100u", "80m"))

ts, vo = ckt._res.series[0][1], ckt._res.series[0][2]
edges = [ts[i] for i in range(1, len(vo)) if vo[i] > 2.5 >= vo[i - 1]]
print("上升沿(ms):", [round(e * 1e3, 1) for e in edges])
if len(edges) >= 3:
    # 第一个周期是从 0V 起充的，偏长；只看后面的稳态周期
    period = (edges[-1] - edges[1]) / (len(edges) - 2)
    print(f"稳态周期 ≈ {period * 1e3:.1f} ms，频率 ≈ {1 / period:.1f} Hz（理论 48 Hz / 20.8 ms）")
    t0, t1 = edges[1], edges[-1]
    seg = [v for t, v in zip(ts, vo) if t0 <= t < t1]
    print(f"稳态占空比 ≈ {sum(1 for v in seg if v > 2.5) / len(seg):.2f}（理论 2/3）")
