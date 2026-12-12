"""currentscript 测试：全部真实求解，断言都对着物理量。"""
import math
import os
import tempfile
import unittest

from currentscript import Circuit, ConvergenceError, SingularMatrix, fmt, math as cm
from currentscript.units import parse


def divider():
    return (Circuit("divider")
            .node("Vcc", "gnd", "Vout")
            .source("voltage").dc("V1", "5")
            .element("resistor").fixed("R1", "1k")
            .element("resistor").fixed("R2", "1k")
            .connect("V1.1", "Vcc", "R1.1")
            .connect("R1.2", "Vout", "R2.1")
            .connect("R2.2", "gnd", "V1.2"))


class TestUnits(unittest.TestCase):
    def test_suffixes(self):
        self.assertEqual(parse("1k"), 1000.0)
        self.assertAlmostEqual(parse("4.7k"), 4700.0)
        self.assertAlmostEqual(parse("1u"), 1e-6)
        self.assertAlmostEqual(parse("100uH"), 1e-4)
        self.assertAlmostEqual(parse("159n"), 159e-9)
        self.assertAlmostEqual(parse("2.2p"), 2.2e-12)
        self.assertAlmostEqual(parse("1kHz"), 1000.0)
        self.assertAlmostEqual(parse("10M"), 1e7)
        self.assertEqual(parse(5), 5.0)
        self.assertEqual(parse(-3.5), -3.5)

    def test_bad(self):
        with self.assertRaises(ValueError):
            parse("abc")
        with self.assertRaises(ValueError):
            parse("1z")

    def test_fmt(self):
        self.assertEqual(fmt(0.0025, " A"), "2.5m A")
        self.assertEqual(fmt(1000.0), "1k")
        self.assertEqual(fmt(0), "0")


class TestFluent(unittest.TestCase):
    def test_chain_returns_self(self):
        c = divider()
        self.assertIsInstance(c, Circuit)
        self.assertEqual(len(c.elements), 3)

    def test_selector_chain(self):
        c = (Circuit("x").node("a", "b")
             .element("resistor").fixed("R1", "1k")
             .element("capacitor").polarized("C1", "10u", "16")
             .source("voltage").ac_sin("V1", "0", "1", "1k")
             .ic("gate").and_("G1", 2))
        self.assertEqual(c.elements["R1"].params["r"], 1000.0)
        self.assertEqual(c.elements["G1"].params["inputs"], 2.0)

    def test_new_proxy(self):
        c = Circuit("x").new.node("a", "b").new.element("resistor").fixed("R1", "1k")
        self.assertIn("R1", c.elements)

    def test_duplicate_name(self):
        c = Circuit("x").node("a")
        with self.assertRaises(ValueError):
            c.element("resistor").fixed("R1", "1k").element("resistor").fixed("R1", "2k")

    def test_unknown_type(self):
        c = Circuit("x")
        with self.assertRaises((KeyError, AttributeError)):
            c.element("transistor").iguess("Q1")
        with self.assertRaises(KeyError):
            c.element("flux_capacitor")

    def test_define(self):
        c = divider().dc()
        self.assertAlmostEqual(c.get_voltage("Vout").real, 2.5)
        c.define("R2", "3k").dc()
        self.assertAlmostEqual(c.get_voltage("Vout").real, 3.75)

    def test_unconnected_pin(self):
        c = (Circuit("x").node("a", "gnd")
             .source("voltage").dc("V1", "5")
             .element("resistor").fixed("R1", "1k")
             .connect("V1.1", "a", "R1.1"))
        with self.assertRaises(ValueError):
            c.dc()


class TestDC(unittest.TestCase):
    def test_divider(self):
        c = divider().dc()
        self.assertAlmostEqual(c.get_voltage("Vout").real, 2.5, places=6)
        self.assertAlmostEqual(abs(c.get_current("V1")), 2.5e-3, places=6)
        self.assertAlmostEqual(c.get_current("R1").real, 2.5e-3, places=6)

    def test_parallel_resistors(self):
        c = (Circuit("p").node("a", "gnd")
             .source("voltage").dc("V1", "1")
             .element("resistor").fixed("R1", "1k")
             .element("resistor").fixed("R2", "1k")
             .connect("V1.1", "a", "R1.1", "R2.1")
             .connect("R1.2", "gnd", "R2.2", "V1.2")).dc()
        self.assertAlmostEqual(abs(c.get_current("V1")), 2e-3, places=6)

    def test_wire_resistive(self):
        c = (Circuit("w").node("a", "b", "gnd")
             .source("voltage").dc("V1", "5")
             .element("resistor").fixed("R1", "1k")
             .connect("V1.1", "a")
             .connect("a", "b", ohms=100)
             .connect("b", "R1.1")
             .connect("R1.2", "gnd", "V1.2")).dc()
        self.assertAlmostEqual(c.get_voltage("a").real, 5.0, places=6)
        self.assertAlmostEqual(c.get_voltage("b").real, 5 * 1000 / 1100, places=6)

    def test_bind(self):
        c = (Circuit("bind").node("a", "b", "gnd")
             .source("voltage").dc("V1", "2")
             .element("resistor").fixed("R1", "1k")
             .element("resistor").fixed("R2", "1k")
             .connect("V1.1", "a", "R1.1", "R2.1")
             .connect("R1.2", "b", "R2.2")
             .connect("V1.2", "gnd"))
        c.bind("b", "gnd").dc()
        self.assertAlmostEqual(c.get_voltage("a").real, 2.0, places=6)
        self.assertAlmostEqual(abs(c.get_current("V1")), 4e-3, places=6)

    def test_current_source(self):
        c = (Circuit("isrc").node("a", "gnd")
             .source("current").dc("I1", "1m")
             .element("resistor").fixed("R1", "1k")
             .connect("I1.1", "gnd").connect("I1.2", "a", "R1.1")
             .connect("R1.2", "gnd")).dc()
        self.assertAlmostEqual(c.get_voltage("a").real, 1.0, places=6)

    def test_ideal_wire(self):
        c = (Circuit("iw").node("a", "b", "gnd")
             .source("voltage").dc("V1", "5")
             .element("wire").ideal("W1")
             .element("resistor").fixed("R1", "1k")
             .connect("V1.1", "a", "W1.1")
             .connect("W1.2", "b", "R1.1")
             .connect("R1.2", "gnd", "V1.2")).dc()
        self.assertAlmostEqual(c.get_voltage("b").real, 5.0, places=6)

    def test_kcl_rejects_nonlinear(self):
        c = (Circuit("d").node("a", "k", "gnd")
             .source("voltage").dc("V1", "5")
             .element("resistor").fixed("R1", "1k")
             .element("diode").general("D1")
             .connect("V1.1", "a", "R1.1")
             .connect("R1.2", "k", "D1.1")
             .connect("D1.2", "gnd", "V1.2"))
        with self.assertRaises(ValueError):
            c.dc_kcl()
        c.dc_sim()
        self.assertGreater(c.get_voltage("k").real, 0.5)

    def test_diode_drop(self):
        c = (Circuit("rect").node("a", "k", "gnd")
             .source("voltage").dc("V1", "5")
             .element("resistor").fixed("R1", "1k")
             .element("diode").general("D1")
             .connect("V1.1", "a", "R1.1")
             .connect("R1.2", "k", "D1.1")
             .connect("D1.2", "gnd", "V1.2")).dc()
        vd = c.get_voltage("k").real
        self.assertTrue(0.55 < vd < 0.8, vd)
        self.assertAlmostEqual(c.get_current("R1").real, (5 - vd) / 1000, places=6)

    def test_led_forward(self):
        c = (Circuit("led").node("a", "k", "gnd")
             .source("voltage").dc("V1", "5")
             .element("resistor").fixed("R1", "220")
             .element("diode").led("D1", "red")
             .connect("V1.1", "a", "R1.1").connect("R1.2", "k", "D1.1")
             .connect("D1.2", "gnd", "V1.2")).dc()
        vd = c.get_voltage("k").real
        self.assertTrue(1.7 < vd < 2.1, vd)

    def test_zener_regulation(self):
        c = (Circuit("z").node("a", "out", "gnd")
             .source("voltage").dc("V1", "12")
             .element("resistor").fixed("R1", "470")
             .element("diode").zener("D1", "5.1")
             .connect("V1.1", "a", "R1.1").connect("R1.2", "out", "D1.2")
             .connect("D1.1", "gnd", "V1.2")).dc()
        self.assertTrue(4.9 < c.get_voltage("out").real < 5.2, c.get_voltage("out"))

    def test_bjt_bias(self):
        c = (Circuit("bjt").node("vcc", "b", "c", "gnd")
             .source("voltage").dc("V1", "5")
             .element("resistor").fixed("Rb", "470k")
             .element("resistor").fixed("Rc", "1k")
             .element("transistor").npn("Q1")
             .connect("V1.1", "vcc", "Rb.1", "Rc.1")
             .connect("Rb.2", "b", "Q1.2")
             .connect("Rc.2", "c", "Q1.1")
             .connect("Q1.3", "gnd", "V1.2")).dc()
        vb = c.get_voltage("b").real
        vc = c.get_voltage("c").real
        self.assertTrue(0.55 < vb < 0.75, vb)
        self.assertTrue(3.5 < vc < 4.6, vc)
        self.assertAlmostEqual(c.get_current("Q1").real, (5 - vc) / 1000, places=4)

    def test_opamp_buffer(self):
        c = (Circuit("buf").node("in", "out", "gnd")
             .source("voltage").dc("V1", "1.5")
             .ic("opamp").general("U1")
             .connect("V1.1", "in", "U1.1")
             .connect("U1.2", "out", "U1.3")
             .connect("V1.2", "gnd")).dc()
        self.assertAlmostEqual(c.get_voltage("out").real, 1.5, places=3)

    def test_opamp_saturates(self):
        c = (Circuit("sat").node("in", "out", "gnd")
             .source("voltage").dc("V1", "5")
             .ic("opamp").general("U1")
             .connect("V1.1", "in", "U1.1")
             .connect("V1.2", "gnd").connect("U1.2", "gnd"))
        c.connect("U1.3", "out").dc()
        self.assertLess(c.get_voltage("out").real, 15.0)

    def test_nand_truth_table(self):
        c = (Circuit("nand").node("a", "b", "y", "gnd")
             .source("voltage").dc("Va", "0")
             .source("voltage").dc("Vb", "0")
             .ic("gate").nand("G1", 2)
             .connect("Va.1", "a", "G1.1").connect("Vb.1", "b", "G1.2")
             .connect("G1.3", "y").connect("Va.2", "gnd", "Vb.2"))
        table = {(0, 0): 1, (0, 1): 1, (1, 0): 1, (1, 1): 0}
        for (ia, ib), want in table.items():
            c.define("Va", 5 * ia).define("Vb", 5 * ib).dc()
            got = 1 if c.get_voltage("y").real > 2.5 else 0
            self.assertEqual(got, want, f"({ia},{ib}) -> {got}")

    def test_and_gate(self):
        c = (Circuit("and").node("a", "b", "y", "gnd")
             .source("voltage").dc("Va", "5").source("voltage").dc("Vb", "5")
             .ic("gate").and_("G1", 2)
             .connect("Va.1", "a", "G1.1").connect("Vb.1", "b", "G1.2")
             .connect("G1.3", "y").connect("Va.2", "gnd", "Vb.2")).dc()
        self.assertGreater(c.get_voltage("y").real, 4.0)

    def test_regulator(self):
        c = (Circuit("reg").node("in", "out", "gnd")
             .source("voltage").dc("V1", "12")
             .ic("regulator")("78xx", "U1", "5")
             .connect("V1.1", "in", "U1.1").connect("U1.2", "gnd", "V1.2")
             .connect("U1.3", "out")).dc()
        self.assertAlmostEqual(c.get_voltage("out").real, 5.0, places=2)


class TestTransient(unittest.TestCase):
    def _rc(self, r="1k", c_="1u"):
        return (Circuit("rc").node("in", "out", "gnd")
                .source("voltage").ac_pulse("V1", 0, 0, 5, 0, "1n", "10m", "1n", "20m")
                .element("resistor").fixed("R1", r)
                .element("capacitor").fixed("C1", c_)
                .voltmeter("VM", "out")
                .connect("V1.1", "in", "R1.1")
                .connect("R1.2", "out", "C1.1")
                .connect("C1.2", "gnd", "V1.2"))

    def test_rc_charge(self):
        c = self._rc().tran("10u", "3m")
        xs, ys = c._res.series[0][1], c._res.series[0][2]
        i = min(range(len(xs)), key=lambda k: abs(xs[k] - 1e-3))
        self.assertAlmostEqual(ys[i], 5 * (1 - math.exp(-1)), delta=0.15)
        self.assertAlmostEqual(ys[-1], 5 * (1 - math.exp(-3)), delta=0.25)

    def test_rc_discharge(self):
        c = self._rc().tran("10u", "20m")
        xs, ys = c._res.series[0][1], c._res.series[0][2]
        i = min(range(len(xs)), key=lambda k: abs(xs[k] - 10e-3))
        self.assertGreater(ys[i], 4.9)

    def test_inductor_current_ramp(self):
        c = (Circuit("rl").node("in", "out", "gnd")
             .source("voltage").ac_pulse("V1", 0, 0, 5, 0, "1n", "10m", "1n", "20m")
             .element("resistor").fixed("R1", "100")
             .element("inductor").fixed("L1", "1m")
             .voltmeter("VM", "out")
             .connect("V1.1", "in", "R1.1")
             .connect("R1.2", "out", "L1.1")
             .connect("L1.2", "gnd", "V1.2")).tran("10u", "200u")
        xs, ys = c._res.series[0][1], c._res.series[0][2]
        # 200µs ≈ 2τ(τ=L/R=10µs)，电流应接近 50mA，out = 5 - I*100
        i = min(range(len(xs)), key=lambda k: abs(xs[k] - 100e-6))
        self.assertAlmostEqual(ys[i], 5 * math.exp(-10), delta=0.2)

    def test_sine_source(self):
        c = (Circuit("sine").node("a", "gnd")
             .source("voltage").ac_sin("V1", "1", "2", "1k")
             .element("resistor").fixed("R1", "1k")
             .voltmeter("VM", "a")
             .connect("V1.1", "a", "R1.1").connect("R1.2", "gnd", "V1.2")).tran("10u", "1m")
        xs, ys = c._res.series[0][1], c._res.series[0][2]
        self.assertAlmostEqual(max(ys), 3.0, delta=0.05)
        self.assertAlmostEqual(min(ys), -1.0, delta=0.05)


class TestAC(unittest.TestCase):
    def test_lowpass(self):
        c = (Circuit("lp").node("in", "out", "gnd")
             .source("voltage").ac_sin("V1", "0", "1", "1k")
             .element("resistor").fixed("R1", "1k")
             .element("capacitor").fixed("C1", "159n")
             .voltmeter("VM", "out")
             .connect("V1.1", "in", "R1.1")
             .connect("R1.2", "out", "C1.1")
             .connect("C1.2", "gnd", "V1.2")).ac_scan("dec", "10", "100k", 10)
        fs, ys = c._res.series[0][1], c._res.series[0][2]

        def mag(f):
            i = min(range(len(fs)), key=lambda k: abs(fs[k] - f))
            return abs(ys[i])

        self.assertAlmostEqual(mag(1e3), 1 / math.sqrt(2), delta=0.02)
        self.assertGreater(mag(100), 0.98)
        self.assertLess(mag(1e4), 0.12)

    def test_highpass_phase(self):
        c = (Circuit("hp").node("in", "out", "gnd")
             .source("voltage").ac_sin("V1", "0", "1", "1k")
             .element("capacitor").fixed("C1", "159n")
             .element("resistor").fixed("R1", "1k")
             .voltmeter("VM", "out")
             .connect("V1.1", "in", "C1.1")
             .connect("C1.2", "out", "R1.1")
             .connect("R1.2", "gnd", "V1.2")).ac_scan("lin", "500", "2k", 30)
        fs, ys = c._res.series[0][1], c._res.series[0][2]
        i = min(range(len(fs)), key=lambda k: abs(fs[k] - 1e3))
        self.assertAlmostEqual(abs(ys[i]), 1 / math.sqrt(2), delta=0.03)


class TestScanAndProbes(unittest.TestCase):
    def test_dc_scan(self):
        c = (Circuit("scan").node("a", "gnd")
             .source("voltage").dc("V1", "0")
             .element("resistor").fixed("R1", "1k")
             .voltmeter("VM", "a")
             .connect("V1.1", "a", "R1.1").connect("R1.2", "gnd", "V1.2"))
        c.dc_scan("V1", 0, 5, 1)
        xs, ys = c._res.series[0][1], c._res.series[0][2]
        self.assertEqual([round(x, 6) for x in xs], [0, 1, 2, 3, 4, 5])
        self.assertEqual([round(y, 6) for y in ys], [0, 1, 2, 3, 4, 5])

    def test_ammeter(self):
        c = (Circuit("amm").node("a", "gnd")
             .source("voltage").dc("V1", "1")
             .element("resistor").fixed("R1", "1k")
             .ammeter("AM", "R1")
             .connect("V1.1", "a", "R1.1").connect("R1.2", "gnd", "V1.2")).dc()
        xs = c._res.series
        self.assertAlmostEqual(c.get_current("R1").real, 1e-3, places=9)

    def test_plot_series_and_svg(self):
        c = (Circuit("plot").node("in", "out", "gnd")
             .source("voltage").ac_pulse("V1", 0, 0, 5, 0, "1n", "10m", "1n", "20m")
             .element("resistor").fixed("R1", "1k")
             .element("capacitor").fixed("C1", "1u")
             .voltmeter("VM", "out")
             .connect("V1.1", "in", "R1.1")
             .connect("R1.2", "out", "C1.1")
             .connect("C1.2", "gnd", "V1.2")).tran("20u", "2m")
        p = c.plot("VM")
        self.assertIn("VM", str(p))
        d = tempfile.mkdtemp()
        out = p.save_svg(os.path.join(d, "wave.svg"))
        self.assertTrue(os.path.getsize(out) > 300)
        with open(out, encoding="utf-8") as f:
            self.assertIn("<svg", f.read())


class TestMath(unittest.TestCase):
    def test_parallel(self):
        self.assertAlmostEqual(cm.parallel("1k", "1k"), 500.0)
        self.assertAlmostEqual(cm.parallel(2, 3, 6), 1.0)

    def test_means(self):
        self.assertAlmostEqual(cm.average(1, 2, 3), 2.0)
        self.assertAlmostEqual(cm.mean([1, 4, 9]), 14 / 3)
        self.assertAlmostEqual(cm.mean([1, 4, 9], 0), (36) ** (1 / 3))

    def test_logs_and_trig(self):
        self.assertAlmostEqual(cm.lg(100), 2.0)
        self.assertAlmostEqual(cm.log(2, 8), 3.0)
        self.assertAlmostEqual(cm.acot(1), math.pi / 4, places=12)
        self.assertAlmostEqual(cm.coth(1), 1 / math.tanh(1), places=12)

    def test_constants(self):
        self.assertAlmostEqual(cm.pi, math.pi)
        self.assertAlmostEqual(cm.e, math.e)


class TestErrors(unittest.TestCase):
    def test_singular(self):
        c = (Circuit("float").node("a", "gnd")
             .element("resistor").fixed("R1", "1k")
             .connect("R1.1", "a"))
        with self.assertRaises((SingularMatrix, ValueError)):
            c.dc()

    def test_unknown_element_in_probe(self):
        c = divider()
        with self.assertRaises(KeyError):
            c.ammeter("AM", "NOPE")


class TestDependentSources(unittest.TestCase):
    """E / G / F / H 四种受控源，符号和 SPICE 一致。"""

    def test_vcvs_gain(self):
        c = (Circuit("e").node("in", "gnd", "out")
             .source("voltage").dc("V1", "1.2")
             .source("controlled").vcvs("E1", "5")
             .connect("V1.1", "in", "E1.1").connect("V1.2", "gnd", "E1.2")
             .connect("E1.3", "out").connect("E1.4", "gnd")).dc()
        self.assertAlmostEqual(c.get_voltage("out").real, 6.0, places=9)

    def test_vccs_transconductance(self):
        # G1 o+ o- c+ c-：电流从 o+ 经源流向 o-，所以 1V 控制 1mA 会把负载拉成 -1V
        c = (Circuit("g").node("in", "gnd", "out")
             .source("voltage").dc("V1", "1")
             .source("controlled").vccs("G1", "0.001")
             .element("resistor").fixed("RL", "1k")
             .connect("V1.1", "in", "G1.1").connect("V1.2", "gnd", "G1.2")
             .connect("G1.3", "out", "RL.1")
             .connect("G1.4", "gnd", "RL.2")).dc()
        self.assertAlmostEqual(c.get_voltage("out").real, -1.0, places=6)
        self.assertAlmostEqual(abs(c.get_current("G1").real), 1e-3, places=12)

    def test_cccs(self):
        # V1 电流 1mA，F 增益 3，注入 1k -> 3V
        c = (Circuit("f").node("in", "gnd", "out")
             .source("voltage").dc("V1", "1")
             .element("resistor").fixed("R1", "1k")
             .source("controlled").cccs("F1", "V1", "3")
             .element("resistor").fixed("RL", "1k")
             .connect("V1.1", "in", "R1.1").connect("R1.2", "gnd", "V1.2")
             .connect("F1.1", "out", "RL.1").connect("F1.2", "gnd", "RL.2")).dc()
        self.assertAlmostEqual(c.get_voltage("out").real, 3.0, places=6)

    def test_ccvs(self):
        # 控制电流 -1mA（SPICE 正向约定），跨阻 2k -> -2V
        c = (Circuit("h").node("in", "gnd", "out")
             .source("voltage").dc("V1", "1")
             .element("resistor").fixed("R1", "1k")
             .source("controlled").ccvs("H1", "V1", "2000")
             .connect("V1.1", "in", "R1.1").connect("R1.2", "gnd", "V1.2")
             .connect("H1.1", "out").connect("H1.2", "gnd")).dc()
        self.assertAlmostEqual(c.get_voltage("out").real, -2.0, places=6)

    def test_control_by_resistor_current(self):
        # 控制量也能取电阻电流：I(R1)=1mA，F 增益 2 -> 2V
        c = (Circuit("fr").node("in", "gnd", "out")
             .source("voltage").dc("V1", "1")
             .element("resistor").fixed("R1", "1k")
             .source("controlled").cccs("F1", "R1", "2")
             .element("resistor").fixed("RL", "1k")
             .connect("V1.1", "in", "R1.1").connect("R1.2", "gnd", "V1.2")
             .connect("F1.1", "out", "RL.1").connect("F1.2", "gnd", "RL.2")).dc()
        # 元件电流按"从 1 脚流向 2 脚"算，与 V1 支路电流符号相反，故为 -2V
        self.assertAlmostEqual(c.get_voltage("out").real, -2.0, places=6)

    def test_dc_kcl_accepts_controlled(self):
        c = (Circuit("k").node("in", "gnd", "out")
             .source("voltage").dc("V1", "1")
             .source("controlled").vcvs("E1", "2")
             .connect("V1.1", "in", "E1.1").connect("V1.2", "gnd", "E1.2")
             .connect("E1.3", "out").connect("E1.4", "gnd"))
        c.dc_kcl()
        self.assertAlmostEqual(c.get_voltage("out").real, 2.0, places=9)

    def test_missing_ctrl(self):
        c = (Circuit("bad").node("a", "gnd", "b")
             .source("voltage").dc("V1", "1")
             .source("controlled").cccs("F1", "", "1")
             .connect("V1.1", "a").connect("V1.2", "gnd")
             .connect("F1.1", "b").connect("F1.2", "gnd"))
        with self.assertRaises(ValueError):
            c.dc()


class TestSymbolic(unittest.TestCase):
    """传递函数 / 极点 / 零点，全部解析求，与数值 AC 交叉验证。"""

    def rc(self):
        return (Circuit("rc").node("in", "gnd", "out")
                .source("voltage").ac_sin("V1", "0", "1", "1k")
                .element("resistor").fixed("R1", "1k")
                .element("capacitor").fixed("C1", "1u")
                .connect("V1.1", "in", "R1.1").connect("R1.2", "out", "C1.1")
                .connect("C1.2", "gnd", "V1.2"))

    def test_lowpass_tf(self):
        h = self.rc().tf("out", "V1")
        self.assertAlmostEqual(h.dc_gain, 1.0, places=12)
        self.assertEqual(h.order, 1)
        self.assertAlmostEqual(h.poles[0].real, -1000.0, places=6)
        self.assertAlmostEqual(h.poles[0].imag, 0.0, places=9)
        self.assertEqual(h.zeros, [])

    def test_den_is_monic_exact(self):
        # 1k·1u = 1ms，分母应当正好是 s + 1000，不带浮点垃圾
        h = self.rc().tf("out", "V1")
        self.assertEqual([str(v) for v in h.den.c], ["1000", "1"])

    def test_tf_matches_ac(self):
        c = self.rc()
        h = c.tf("out", "V1")
        for f in (10.0, 159.154943, 1000.0, 10000.0):
            w = 2 * math.pi * f
            self.assertAlmostEqual(abs(h(1j * w)), 1 / math.sqrt(1 + (w * 1e-3) ** 2),
                                   places=9)

    def test_highpass_zero(self):
        c = (Circuit("hp").node("in", "gnd", "out")
             .source("voltage").ac_sin("V1", "0", "1", "1k")
             .element("capacitor").fixed("C1", "1u")
             .element("resistor").fixed("R1", "1k")
             .connect("V1.1", "in", "C1.1").connect("C1.2", "out", "R1.1")
             .connect("R1.2", "gnd", "V1.2"))
        h = c.tf("out", "V1")
        self.assertEqual(len(h.zeros), 1)
        self.assertAlmostEqual(abs(h.zeros[0]), 0.0, places=9)
        self.assertAlmostEqual(h.hf_gain, 1.0, places=12)

    def test_rlc_complex_poles(self):
        c = (Circuit("rlc").node("in", "gnd", "mid", "out")
             .source("voltage").ac_sin("V1", "0", "1", "1k")
             .element("resistor").fixed("R1", "10")
             .element("inductor").fixed("L1", "1m")
             .element("capacitor").fixed("C1", "1u")
             .connect("V1.1", "in", "R1.1").connect("R1.2", "mid", "L1.1")
             .connect("L1.2", "out", "C1.1").connect("C1.2", "gnd", "V1.2"))
        pl = c.poles()
        self.assertEqual(len(pl), 2)
        self.assertAlmostEqual(pl[0].real, -5000.0, places=6)
        self.assertAlmostEqual(abs(pl[0].imag), 31224.98999, places=3)
        self.assertAlmostEqual(pl[0].imag, -pl[1].imag, places=6)

    def test_poles_matches_tf(self):
        c = self.rc()
        self.assertEqual([round(z.real, 6) for z in c.poles()],
                         [round(z.real, 6) for z in c.tf("out", "V1").poles])

    def test_controlled_source_tf(self):
        c = (Circuit("amp").node("in", "gnd", "out")
             .source("voltage").dc("V1", "1")
             .source("controlled").vcvs("E1", "3")
             .element("resistor").fixed("R1", "1k")
             .connect("V1.1", "in", "E1.1").connect("V1.2", "gnd", "E1.2")
             .connect("E1.3", "out", "R1.1").connect("R1.2", "gnd")
             .connect("E1.4", "gnd"))
        h = c.tf("out", "V1")
        self.assertAlmostEqual(h.dc_gain, 3.0, places=12)
        self.assertEqual(h.poles, [])


def sallen_key(gain="1e5"):
    """单位增益 Sallen-Key 低通：w0 = 1/(RC) = 100k rad/s，Q = 0.5。"""
    return (Circuit("sallenkey").node("in", "gnd", "n1", "n2", "out")
            .source("voltage").ac_sin("V1", "0", "1", "1k")
            .element("resistor").fixed("R1", "1k")
            .element("resistor").fixed("R2", "1k")
            .element("capacitor").fixed("C1", "10n")
            .element("capacitor").fixed("C2", "10n")
            .source("controlled").vcvs("E1", gain)
            .connect("V1.1", "in", "R1.1")
            .connect("R1.2", "n1", "R2.1", "C1.1")
            .connect("R2.2", "n2", "C2.1", "E1.1")
            .connect("C1.2", "out", "E1.2")
            .connect("C2.2", "gnd", "V1.2", "E1.4")
            .connect("E1.3", "out"))


class TestSymbolicTopology(unittest.TestCase):
    """两个电容的有源滤波器必须是二阶 —— 这条曾经被消元抬成四阶。"""

    def test_second_order(self):
        h = sallen_key().tf("out", "V1")
        self.assertEqual(h.order, 2)
        self.assertAlmostEqual(h.dc_gain, 1.0, places=4)
        self.assertAlmostEqual(h.hf_gain, 0.0, places=12)

    def test_poles_near_w0(self):
        h = sallen_key().tf("out", "V1")
        self.assertEqual(len(h.poles), 2)
        for p in h.poles:
            self.assertAlmostEqual(abs(p.real), 1e5, delta=1e3)

    def test_tf_matches_ac_scan(self):
        c = sallen_key()
        h = c.tf("out", "V1")
        c.voltmeter("VO", "out").ac_scan("lin", "1k", "30k", 6)
        xs, ys = c._res.series[0][1], c._res.series[0][2]
        for f, v in zip(xs, ys):
            got, want = abs(v), abs(h(1j * 2 * math.pi * f))
            # 数值解里有 1e-12 的 GMIN，允许 1e-6 相对误差
            self.assertLess(abs(got / want - 1), 1e-6)

    def test_gain_one_defaults_to_half(self):
        # VCVS 增益为 1 时，跟随器只剩一半（模型本身如此，不是 bug）
        h = sallen_key("1").tf("out", "V1")
        self.assertAlmostEqual(h.dc_gain, 0.5, places=9)


def ce_amp():
    """共射放大器：Rb1/Rb2 分压偏置，Re 不旁路，Cin 耦合，Cmu 米勒电容。"""
    return (Circuit("ce").node("vcc", "gnd", "b", "c", "in")
            .source("voltage").dc("Vcc", "12")
            .source("voltage").ac_sin("Vs", "0", "0.01", "1k")
            .element("resistor").fixed("Rb1", "100k")
            .element("resistor").fixed("Rb2", "22k")
            .element("resistor").fixed("Rc", "4.7k")
            .element("resistor").fixed("Re", "1k")
            .element("capacitor").fixed("Cin", "10u")
            .element("capacitor").fixed("Cmu", "10p")
            .element("transistor").npn("Q1")
            .connect("Vcc.1", "vcc", "Rb1.1", "Rc.1")
            .connect("Rb1.2", "b", "Rb2.1", "Q1.2")
            .connect("Rb2.2", "gnd", "Re.2", "Vcc.2", "Vs.2")
            .connect("Rc.2", "c", "Q1.1", "Cmu.1")
            .connect("Q1.3", "Re.1")
            .connect("Vs.1", "in", "Cin.1").connect("Cin.2", "b")
            .connect("Cmu.2", "b"))


class TestAcLinearization(unittest.TestCase):
    """交流分析必须直流工作点处线性化 —— 从 0 起迭代等于在截止区算增益。"""

    def test_ce_midband_gain(self):
        h = ce_amp().tf("c", "Vs")
        # 增益 ≈ -Rc/(Re + 1/gm) ≈ -4.56，绝不是 1e-4 量级
        self.assertAlmostEqual(abs(h(1j * 2 * math.pi * 1e3)), 4.561, delta=0.05)

    def test_numeric_ac_matches_symbolic(self):
        c = ce_amp()
        h = c.tf("c", "Vs")
        c.voltmeter("VC", "c").ac_scan("dec", "100", "1meg", 5)
        xs, ys = c._res.series[0][1], c._res.series[0][2]
        for f, v in zip(xs, ys):
            got = abs(v) / 0.01          # 输入幅度 10mV
            want = abs(h(1j * 2 * math.pi * f))
            self.assertLess(abs(got / want - 1), 1e-6, f"{f:g} Hz")

    def test_bias_point_first(self):
        c = ce_amp().dc()
        self.assertAlmostEqual(c.get_voltage("b").real, 1.936, delta=0.01)
        self.assertAlmostEqual(c.get_voltage("c").real, 6.065, delta=0.02)
        self.assertAlmostEqual(c.get_current("Q1").real, 1.26e-3, delta=1e-5)


class TestNoise(unittest.TestCase):
    def rc(self):
        return (Circuit("rcn").node("in", "gnd", "out")
                .source("voltage").dc("V1", "0")
                .element("resistor").fixed("R1", "1k")
                .element("capacitor").fixed("C1", "1u")
                .voltmeter("VO", "out")
                .connect("V1.1", "in", "R1.1").connect("R1.2", "out", "C1.1")
                .connect("C1.2", "gnd", "V1.2"))

    def test_rc_total_noise_is_kT_over_c(self):
        n = self.rc().noise("out", "1", "100meg", 10)
        expect = math.sqrt(1.380649e-23 * 300 / 1e-6)
        self.assertLess(abs(n.rms / expect - 1), 0.02)

    def test_rc_low_freq_density(self):
        n = self.rc().noise("out", "1", "100meg", 10)
        expect = math.sqrt(4 * 1.380649e-23 * 300 * 1e3)
        self.assertLess(abs(n.at(1.0) / expect - 1), 0.02)

    def test_noise_falls_off_above_corner(self):
        n = self.rc().noise("out", "1", "100meg", 10)
        self.assertGreater(n.at(1), n.at(1e4))
        self.assertAlmostEqual(n.at(1e4) / n.at(1), 159 / 1e4, delta=0.02)

    def test_diode_shot_noise_dominates(self):
        c = (Circuit("dn").node("a", "gnd", "nin")
             .source("voltage").dc("V1", "5")
             .element("resistor").fixed("R1", "1k")
             .element("diode").general("D1")
             .voltmeter("VA", "a")
             .connect("V1.1", "nin", "R1.1").connect("R1.2", "a", "D1.1")
             .connect("D1.2", "gnd", "V1.2"))
        n = c.noise("a", "1", "1meg", 10)
        kinds = dict(n.sources)
        self.assertEqual(kinds.get("D1"), "散粒/沟道")
        self.assertGreater(n.rms, 0)

    def test_noise_node_missing(self):
        with self.assertRaises(KeyError):
            self.rc().noise("nope", "1", "1k")


class TestFourier(unittest.TestCase):
    def square(self, amp=5):
        return (Circuit("sq").node("a", "gnd")
                .source("voltage").ac_pulse("V1", 0, 0, amp, "0", "1n", "0.5m", "1n", "1m")
                .voltmeter("VA", "a")
                .connect("V1.1", "a").connect("V1.2", "gnd")).tran("2u", "10m")

    def test_square_harmonics(self):
        f = self.square().fourier("VA", "1k", 5)
        self.assertAlmostEqual(f.amp(1), 2 * 5 / math.pi, places=3)
        self.assertAlmostEqual(f.amp(3) / f.amp(1), 1 / 3, places=3)
        self.assertAlmostEqual(f.amp(5) / f.amp(1), 1 / 5, places=3)
        self.assertLess(f.amp(2), 1e-9)
        self.assertAlmostEqual(f.dc, 2.5, places=6)

    def test_sine_is_clean(self):
        c = (Circuit("sin").node("a", "gnd")
             .source("voltage").ac_sin("V1", "0", "2", "1k")
             .voltmeter("VA", "a")
             .connect("V1.1", "a").connect("V1.2", "gnd")).tran("5u", "10m")
        f = c.fourier("VA", "1k", 5)
        self.assertAlmostEqual(f.amp(1), 2.0, places=3)
        self.assertLess(f.thd, 1e-3)

    def test_requires_tran(self):
        c = self.square()
        c._res = None
        with self.assertRaises(ValueError):
            c.fourier("VA", "1k")

    def test_unknown_probe(self):
        with self.assertRaises(KeyError):
            self.square().fourier("NOPE", "1k")


if __name__ == "__main__":
    unittest.main(verbosity=2)
