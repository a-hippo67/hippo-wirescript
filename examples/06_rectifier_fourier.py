"""半波整流器 + 谐波分析：二极管把正弦削掉一半，偶次谐波立刻起来。"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from currentscript import Circuit, fmt


def rectifier(load="1k"):
    return (Circuit("halfwave")
            .node("src", "gnd", "out")
            .source("voltage").ac_sin("V1", "0", "5", "1k")
            .element("diode").general("D1")
            .element("resistor").fixed("RL", load)
            .voltmeter("VOUT", "out")
            .connect("V1.1", "src", "D1.1")
            .connect("D1.2", "out", "RL.1")
            .connect("RL.2", "gnd", "V1.2"))


ckt = rectifier().tran("2u", "20m")

xs, ys = ckt._res.series[0][1], ckt._res.series[0][2]
vmax = max(ys)
print(f"输入 5V 峰值正弦，输出峰值 {fmt(vmax, ' V')}（二极管压降 ~0.7V）")

f = ckt.fourier("VOUT", "1k", 8)
print("\n== 谐波分解（基频 1kHz）==")
print(f.table())

print("\n参考：理想半波整流的理论 THD ≈ 61.6%，二次谐波是基波的 4/(3π) ≈ 42.4%。")
print("这里只算到 8 次谐波，所以 THD 偏低；二极管导通角小于 180°，谐波比纯半正弦更丰富。")
print(f"实测二次谐波占基波 {f.amp(2) / f.amp(1):.1%}，三次 {f.amp(3) / f.amp(1):.1%}")
