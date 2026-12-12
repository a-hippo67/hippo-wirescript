"""有源滤波器：符号传递函数 + 极点 + 噪声。

Sallen-Key 单位增益低通，R1=R2=1k，C1=C2=10n：
    w0 = 1/(RC) = 100k rad/s -> f0 = 15.9 kHz，Q = 0.5（双实极点附近）
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import math

from currentscript import Circuit, fmt


def sallen_key(gain="1e5"):
    return (Circuit("sallen-key")
            .node("in", "gnd", "n1", "n2", "out")
            .source("voltage").ac_sin("V1", "0", "1", "1k")
            .element("resistor").fixed("R1", "1k")
            .element("resistor").fixed("R2", "1k")
            .element("capacitor").fixed("C1", "10n")
            .element("capacitor").fixed("C2", "10n")
            .source("controlled").vcvs("E1", gain)      # 理想运放：高增益压控电压源
            .connect("V1.1", "in", "R1.1")
            .connect("R1.2", "n1", "R2.1", "C1.1")
            .connect("R2.2", "n2", "C2.1", "E1.1")
            .connect("C1.2", "out", "E1.2")             # 单位增益反馈
            .connect("C2.2", "gnd", "V1.2", "E1.4")
            .connect("E1.3", "out"))


ckt = sallen_key()
h = ckt.tf("out", "V1")

print("== 传递函数（符号解）==")
print(" ", h)
print(f"  直流增益 {h.dc_gain:.6f}，高频增益 {h.hf_gain:.3g}，阶数 {h.order}")

print("\n== 极点 ==")
for i, p in enumerate(h.poles, 1):
    print(f"  p{i} = {p.real:+.1f} {p.imag:+.1f}j   |p| = {abs(p):.2f} rad/s")
w0 = math.sqrt(float(h.den[0]))
print(f"  w0 = {w0:.4g} rad/s -> f0 = {w0 / 2 / math.pi:.4g} Hz")

print("\n== 符号 vs 数值交流扫描 ==")
ckt.voltmeter("VO", "out").ac_scan("dec", "100", "1meg", 10)
xs, ys = ckt._res.series[0][1], ckt._res.series[0][2]
for f in (100.0, 1e3, 1e4, 1.59e4, 1e5):
    i = min(range(len(xs)), key=lambda k: abs(xs[k] - f))
    numeric = abs(ys[i])
    symbolic = abs(h(1j * 2 * math.pi * xs[i]))
    print(f"  {xs[i]:>10.4g} Hz   数值 {numeric:.6f}   符号 {symbolic:.6f}"
          f"   {20 * math.log10(max(numeric, 1e-12)):+.2f} dB")

print("\n== 输出噪声（1Hz ~ 1MHz）==")
n = ckt.noise("out", "1", "1meg", 10)
print(f"  噪声源: {[name for name, _ in n.sources]}")
print(f"  1kHz 谱密度 {fmt(n.at(1e3), ' V/√Hz')}")
print(f"  总有效值   {fmt(n.rms, ' Vrms')}   （理想运放模型下只有电阻热噪声）")
