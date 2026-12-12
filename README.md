# currentscript

链式电路描述 + 仿真库。纯 Python 标准库，零第三方依赖。

原始 `CurrentScript` 那套 `namespace / current.new.xxx()` 的脚本语法，在这里改成了 **Python 链式调用**：
每个构建动作都返回 circuit 本身，所以一行接一行往下写，不需要分号、不需要 using namespace。
命名空间就是 Python 对象本身。

```python
from currentscript import Circuit

ckt = (Circuit("myCircuit")
       .node("Vcc", "gnd", "Vout")
       .source("voltage").dc("V1", "5")
       .element("resistor").fixed("R1", "1k")
       .element("resistor").fixed("R2", "1k")
       .connect("V1.1", "Vcc", "R1.1")
       .connect("R1.2", "Vout", "R2.1")
       .connect("R2.2", "gnd", "V1.2")
       .dc().print_all())
```

输出：

```
[myCircuit] 直流分析
  节点电压:
    gnd          0 V
    Vcc          5 V
    Vout         2.5 V
  元件电流:
    V1           -2.5m A
    R1           2.5m A
    R2           2.5m A
```

## 运行

不需要安装任何东西，包目录直接可用（Python ≥ 3.9）：

```bash
cd script/current
python -m unittest discover -s tests -v     # 71 项
python examples/05_active_filter.py
```

也可以装成包：`pip install -e .`

## 语法映射：原 DSL → Python 链式

| CurrentScript | currentscript |
|---|---|
| `namespace x` / `using namespace x` | `ckt = Circuit("x")`（对象即命名空间） |
| `current.new.node("Vcc")` | `.node("Vcc")` 或 `.new.node("Vcc")` |
| `current.new.element("resistor","fixed","R1",[1k])` | `.element("resistor").fixed("R1", "1k")` |
| `current.new.source("voltage","dc","V1",[5])` | `.source("voltage").dc("V1", "5")` |
| `current.new.ic("opamp","general","U1",[m])` | `.ic("opamp").general("U1")` |
| `current.new.source("controlled","vcvs",...)` | `.source("controlled").vcvs("E1", 10)` |
| `current.connect(a, b, [r])` | `.connect(a, b)` / `.connect(a, b, ohms=100)` |
| `current.bind(a, b)` | `.bind(a, b)` |
| `current.define("R1", [2k])` | `.define("R1", "2k")` |
| `current.dc()` | `.dc()`（自动判断线性/非线性） |
| `current.dc_kcl()` | `.dc_kcl()`（只允许线性） |
| `current.dc_sim(λ)` | `.dc_sim(λ)`（λ 作为牛顿阻尼） |
| `current.dc_scan(src, a, b, h)` | `.dc_scan("V1", 0, 5, 1)` |
| `current.ac_scan("dec", f1, f2, n)` | `.ac_scan("dec", 10, "1M", 10)` |
| `current.tran(h, tstop)` | `.tran("10u", "5m")` |
| `current.new.voltmeter("VM", node)` | `.voltmeter("VM", "out")` |
| `current.new.ammeter("AM", elem)` | `.ammeter("AM", "R1")` |
| `current.plot(VM)` | `ckt.plot("VM")` |
| `current.printVoltage(n)` / `printAll()` | `.print_voltage("out")` / `.print_all()` |
| `current.getVoltage(n)` | `.get_voltage("out")` |
| `let` / `math.xxx` | Python 变量 / `from currentscript import math` |

`connect` 的规则：

* 两个端点 = 一条连接；三个以上端点 = 全部并在同一个网络（适合接地母线）。
* 端点写法：`"Vcc"`（节点名）、`"R1.1"`（元件第 1 脚）、`R1`（自动取下一個空闲脚）。
* `ohms=100` 时用 `wire.resistive` 代替理想短接；不加 `ohms` 则直接并网（0Ω）。

## 元件目录

写法统一是 `.大类("类型1").类型2(名称, 参数...)`，参数可位置可关键字，数值支持单位后缀
（`k M G m u n p f`，以及 `Hz / H / F / V / A / ohm / Ω / s`）。

**无源器件**

| 调用 | 参数 | 默认 |
|---|---|---|
| `.element("wire").ideal("W1")` | — | — |
| `.element("wire").resistive("W1", r)` | r | 0.01 |
| `.element("resistor").fixed("R1", r)` | r | 1k |
| `.element("resistor").varistor("RV1", r, vb)` | r, vb | 1k, 10 |
| `.element("resistor").thermistor("RT1", r25, T)` | r25, T | 10k, 25 |
| `.element("resistor").potentiometer("RP1", r, pos)` | r, pos（3 脚） | 10k, 0.5 |
| `.element("capacitor").fixed("C1", c)` | c | 1u |
| `.element("capacitor").polarized("C1", c, vmax)` | c, vmax | 100u, 16 |
| `.element("inductor").fixed("L1", l)` | l | 100uH |
| `.element("transformer").ideal("T1", ratio, l)` | ratio, l（4 脚） | 1, 1mH |

**半导体**

| 调用 | 参数 | 默认 |
|---|---|---|
| `.element("diode").general("D1")` | model | default_diode |
| `.element("diode").led("D1", color)` | model, color | red |
| `.element("diode").zener("D1", vz)` | model, vz | 5.1 |
| `.element("diode").schottky("D1")` | model | — |
| `.element("diode").varactor("D1")` | model | 10pF 固定 |
| `.element("transistor").npn("Q1")` / `.pnp()` / `.darlington_npn()` / `.darlington_pnp()` | model | — |
| `.element("mosfet").n("M1")` / `.p()` | model | — |
| `.element("thyristor").general("SCR1")` / `.element("triac").general()` / `.element("diac").general()` | model | — |

**电源**

| 调用 | 参数 | 默认 |
|---|---|---|
| `.source("voltage").dc("V1", v)` | v | 5 |
| `.source("voltage").ac_sin("V1", off, amp, f)` | 偏置/幅值/频率 | 0, 1, 1kHz |
| `.source("voltage").ac_pulse("V1", off, v1, v2, td, tr, tw, tf, T)` | 8 个 | 0,0,5,0,1u,1m,1u,2m |
| `.source("voltage").ac_square("V1", off, amp, f, duty)` | 4 个 | 0,5,1kHz,0.5 |
| `.source("voltage").ac_sawtooth(...)` / `.ac_triangle(...)` | off, amp, f | 0,5,1kHz |
| `.source("voltage").battery("BT1", v, r)` | v, 内阻 | 9, 0.5 |
| `.source("current").dc("I1", i)` | i | 0.1 |

**受控源**（E / G / F / H，符号与 SPICE 一致）

| 调用 | 脚 | 参数 |
|---|---|---|
| `.source("controlled").vcvs("E1", gain)` | 1=c+ 2=c- 3=o+ 4=o- | V(o+) - V(o-) = gain·(V(c+)-V(c-)) |
| `.source("controlled").vccs("G1", gm)` | 1=c+ 2=c- 3=o+ 4=o- | I(o+→o-) = gm·(V(c+)-V(c-)) |
| `.source("controlled").cccs("F1", "V1", gain)` | 1=o+ 2=o- | I(o+→o-) = gain·I(V1) |
| `.source("controlled").ccvs("H1", "V1", gain)` | 1=o+ 2=o- | V(o+) - V(o-) = gain·I(V1) |

F/H 的控制量可以指向任何元件：有支路电流的（电压源/电感/VCVS）直接用支路电流，
电阻用 `(V1-V2)/R` 展开。注意控制电流按"从 1 脚流向 2 脚"算，和电压源支路电流符号相反。

**芯片**

| 调用 | 说明 |
|---|---|
| `.ic("opamp").general("U1")` / `.rail(...)` | 理想运放，tanh 限幅到 ±vs（默认 ±15V），rout=75Ω |
| `.ic("timer").t555("U1")` | 555（8 脚），行为级，瞬态有效 |
| `.ic("gate").and_("G1", 2)` / `.or_()` / `.nand()` / `.nor()` / `.xor()` / `.xnor()` / `.not_()` | 逻辑门，`and_`/`or_`/`not_` 是给 Python 关键字让路 |
| `.ic("ic74")("7400", "U1")` / `.ic("ic4000")("4072", "U1")` | 按单门 2 输入等效 |
| `.ic("regulator")("78xx", "U1", 5)` / `("317", "U1", 1.25)` | 行为级稳压 |
| `.ic("dac").general("D1", 8)` | bits 个数字脚 + 1 输出，vref=5 |
| `.ic("adc").general("U1", 8)` | 1 模拟入 + bits 个比较器输出 |

## 分析

```python
ckt.dc()                  # 线性/非线性自动选，牛顿法 + PN 结限幅
ckt.dc_kcl()              # 只允许纯线性，含二极管会直接报错
ckt.dc_sim(0.5)           # 指定阻尼系数（默认 1.0）
ckt.dc_scan("V1", 0, 5, 1)      # 也可扫电阻：dc_scan("Rb", "100k", "470k", "20k")
ckt.ac_scan("dec", 10, "100k", 10)   # dec / lin / oct
ckt.tran("10u", "5m")           # 后向欧拉
```

**符号 / 频域 / 噪声**：

```python
h = ckt.tf("out", "V1")     # 传递函数 H(s)，符号解析解
print(h)                    # H(s) = (1000) / (s + 1000)
h.dc_gain, h.hf_gain        # 直流增益 / 高频增益
h.poles, h.zeros            # 复极点、复零点（列表）
ckt.poles()                 # 只要极点（det(G+sC) 的根）

ckt.noise("out", "1", "100meg", 10)   # 输出噪声，返回 NoiseResult
    .rms                    # 积分后的总有效值（Vrms）
    .at(1e3)                # 某频点的 V/√Hz
    .density                # 整条谱密度曲线

ckt.tran("2u", "20m").fourier("VOUT", "1k", 8)   # 谐波分解
    .amp(2)                 # 二次谐波幅值
    .thd                    # 总谐波失真
    .table()                # 打印表格
```

符号分析走的是 `G + s·C`：交流矩阵在 ω=1 时正好是 `G + jC`，一次 AC stamp 就能拆出
`s` 多项式矩阵；非线性器件在工作点处线性化，所以带二极管/三极管的电路同样能求传递函数。
行列式用 Bareiss 无分数消元（中间量始终是子式，阶数不会虚高），求解用 Cramer 法则，
系数是 `Fraction`，所以 `1k·1u` 出来的分母就是干净的 `s + 1000`。

结果：

```python
ckt.get_voltage("Vout")     # complex（直流虚部为 0）
ckt.get_current("R1")       # 正方向：1 脚 → 2 脚穿过元件
ckt._res.series             # [(探头名, [x...], [y...]), ...]
ckt.plot("VM")              # Plot：str() 出 ASCII，save_svg() 出 SVG
```

**符号约定**：电流正值 = 从 1 脚经元件内部流向 2 脚。所以 5V 电源供出 2.5mA 时打印
`-2.5m A`，取绝对值即供出电流。

## 模型说明与已知限制

* **求解器**：改进节点法（MNA）+ 全牛顿迭代，复矩阵统一处理直流/交流/瞬态；高斯消元手写。
* **交流线性化点**：交流分析直接在直流工作点处**单次**线性化求解，不从 0 迭代
  （从 0 起会让三极管在截止区线性化，共射增益会掉到 1e-4 量级）。
* **非线性**：二极管用指数模型 + `pnjlim` 限幅；三极管 Ebers-Moll（解析雅可比）；MOSFET 平方律（数值雅可比）。
* **齐纳**：反向击穿用软化折线（不是指数），为的是牛顿稳定；膝点附近精度 ±50mV。
* **行为级**：运放/门/稳压器/ADC/DAC/555 都是内部节点 + 串联输出电阻 + 受控电压源，所以可以随便并联输出不会奇异。
* **555**：比较器 + RS 锁存 + 放电管，只在 `.tran()` 里有意义；直流分析里恒为低电平。首周期从 0V 起充会偏长，稳态周期对得上（21.0ms vs 理论 20.8ms）。
* **变压器**：k=1 耦合电感，`ratio` 是初级/次级匝比（`2` 为降压，`0.5` 为升压）；`l` 是次级侧电感，
  取值越小励磁电流越大，不要当成理想变压器。
* **晶闸管/双向晶闸管/双向触发二极管**：行为级开关，只抓"触发—自锁—过零释放"这一层，不建模 dV/dt 与门极电流细节。
* **噪声**：电阻 4kT/R、二极管热噪声 + 散粒噪声 2qI、三极管 ic/ib 散粒噪声、MOSFET 4kT·(2/3)gm。
  只做输出端单端噪声，没有相关噪声矩阵，也没有 1/f。
* **极点零点**：极点来自 `det(G+sC)`，零点来自传递函数分子；多次重根时 Durand-Kerner 会退化成一个根。
* **傅里叶**：对瞬态结果取最后整数个周期做 DFT，所以 tran 时长要覆盖足够的整周期，否则报错。
* **不支持**：温度扫描、S 参数、子电路嵌套、蒙特卡洛。仿真规模按小电路设计（几十个节点），矩阵是稠密 `O(n³)`。

## 目录

```
currentscript/
  units.py      单位解析 / 工程计数法
  catalog.py    元件目录（类型、参数、默认值、脚数）
  core.py       Circuit / Element / 选择器 / 探头（链式 API）
  solver.py     MNA 组装 + 器件模型 + 牛顿迭代
  analysis.py   直流 / 扫描 / 交流 / 瞬态 / 噪声 / 傅里叶
  poly.py       有理系数多项式与有理函数（符号内核）
  symbolic.py   G+sC 传递函数、极点、零点
  plot.py       ASCII 与 SVG 波形
  mathx.py      math 命名空间
tests/          71 项，真求解真断言
examples/       分压 / RC 瞬态 / 555 / 共射放大器 / 有源滤波器 / 半波整流谐波
```
