"""波形图：终端 ASCII + 零依赖 SVG 输出。"""
from __future__ import annotations

import math
import os

__all__ = ["Plot"]

_MARKS = ".#+*ox%@"


def _mag(v):
    return abs(v) if isinstance(v, complex) else float(v)


class Plot:
    def __init__(self, title, series, xlabel="x", ylabel="y"):
        self.title = title
        self.series = [(str(n), list(xs), [_mag(y) for y in ys]) for n, xs, ys in series]
        self.xlabel = xlabel
        self.ylabel = ylabel

    @classmethod
    def from_results(cls, res, probes=(), title="") -> "Plot":
        want = [p if isinstance(p, str) else p.name for p in probes]
        series = [s for s in res.series if not want or s[0] in want]
        if not series:
            raise ValueError("没有可画的数据：先做 tran/ac_scan，并确认探头名存在")
        xlabel = "t / s" if res.kind == "瞬态分析" else "f / Hz"
        return cls(title or res.circuit.name, series, xlabel, res.kind)

    # ---------------------------------------------------------------- 终端
    def __str__(self):
        if not self.series:
            return "<空图>"
        xs = self.series[0][1]
        all_y = [y for _, _, ys in self.series for y in ys]
        lo, hi = min(all_y), max(all_y)
        if hi - lo < 1e-15:
            hi = lo + 1.0
        w, h = 60, 14
        grid = [[" "] * w for _ in range(h)]
        n = len(xs)
        for idx, (name, sx, ys) in enumerate(self.series):
            mark = _MARKS[idx % len(_MARKS)]
            for i in range(n):
                cx = int(i * (w - 1) / max(n - 1, 1))
                cy = int((hi - ys[i]) / (hi - lo) * (h - 1))
                grid[cy][cx] = mark
        lines = [f"{self.title}  ({self.xlabel} →, {self.ylabel})"]
        for r in range(h):
            label = f"{hi - (hi - lo) * r / (h - 1):>9.4g} |" if r in (0, h - 1, h // 2) else " " * 10 + "|"
            lines.append(label + "".join(grid[r]))
        lines.append(" " * 10 + "+" + "-" * w)
        lines.append(" " * 11 + f"{xs[0]:.4g}" + " " * (w - 16) + f"{xs[-1]:.4g}")
        legend = "  ".join(f"{_MARKS[i % len(_MARKS)]} {s[0]}" for i, s in enumerate(self.series))
        lines.append(legend)
        return "\n".join(lines)

    # ---------------------------------------------------------------- SVG
    def save_svg(self, path, width=720, height=420):
        pad_l, pad_r, pad_t, pad_b = 64, 24, 40, 56
        W, H = width, height
        xs = self.series[0][1]
        all_y = [y for _, _, ys in self.series for y in ys]
        x0, x1 = min(xs), max(xs)
        y0, y1 = min(all_y), max(all_y)
        if y1 - y0 < 1e-15:
            y1 = y0 + 1.0
        if x1 - x0 < 1e-15:
            x1 = x0 + 1.0

        def sx(v):
            return pad_l + (v - x0) / (x1 - x0) * (W - pad_l - pad_r)

        def sy(v):
            return pad_t + (y1 - v) / (y1 - y0) * (H - pad_t - pad_b)

        parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
            f'viewBox="0 0 {W} {H}" font-family="monospace">',
            f'<rect width="{W}" height="{H}" fill="#fff"/>',
            f'<text x="{pad_l}" y="24" font-size="16" fill="#111">{_esc(self.title)}</text>',
            f'<rect x="{pad_l}" y="{pad_t}" width="{W - pad_l - pad_r}" '
            f'height="{H - pad_t - pad_b}" fill="none" stroke="#ccc"/>',
        ]
        # 网格
        for i in range(1, 5):
            gy = pad_t + (H - pad_t - pad_b) * i / 5
            parts.append(f'<line x1="{pad_l}" y1="{gy:.1f}" x2="{W - pad_r}" '
                         f'y2="{gy:.1f}" stroke="#eee"/>')
        # 曲线
        colors = ["#0a7", "#c33", "#36c", "#a3c", "#c90", "#666"]
        for idx, (name, sxv, syv) in enumerate(self.series):
            pts = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in zip(sxv, syv))
            parts.append(f'<polyline fill="none" stroke="{colors[idx % len(colors)]}" '
                         f'stroke-width="1.6" points="{pts}"/>')
            lx = pad_l + 8 + idx * 110
            ly = H - 26
            parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="3" '
                         f'fill="{colors[idx % len(colors)]}"/>')
            parts.append(f'<text x="{lx + 14}" y="{ly - 2}" font-size="12" '
                         f'fill="#333">{_esc(name)}</text>')
        parts.append(f'<text x="{pad_l}" y="{H - 8}" font-size="11" fill="#666">'
                     f'{_esc(self.xlabel)}: {x0:.4g} … {x1:.4g}</text>')
        parts.append(f'<text x="{W - 160}" y="{pad_t - 6}" font-size="11" fill="#666">'
                     f'{_esc(self.ylabel)}: {y0:.4g} … {y1:.4g}</text>')
        parts.append("</svg>")

        path = os.path.abspath(path)
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(parts))
        return path


def _esc(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))
