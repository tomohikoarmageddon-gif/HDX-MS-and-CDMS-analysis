#!/usr/bin/env python3
"""Create GUI-like HDX-MS uptake plots from the AAV2 peptide-pool CSV files.

The CSV files are expected to have the two-row HDExaminer-style header used in
the user's Data_finalver files: exposure time labels on row 1 and measurement
fields such as "#D" on row 2.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import mean, stdev

from PIL import Image, ImageDraw, ImageFont


DEFAULT_INPUT_DIR = Path(
    'data/Data_finalver'
)

DEFAULT_FILES = [
    "AAV2WTFP_and_BX_peptidePOOL_reg1.csv",
    "AAV2D561AFP_and_BX_peptidePOOL_reg1.csv",
    "AAV2D561AFP_and_BX_peptidePOOL_reg2.csv",
    "AAV2E562AFP_and_BX_peptidePOOL_reg1.csv",
    "AAV2E562AFP_and_BX_peptidePOOL_reg2.csv",
    "AAV2E563AFP_and_BX_peptidePOOL_reg1.csv",
    "AAV2E563AFP_and_BX_peptidePOOL_reg2.csv",
    "AAV2E564AFP_and_BX_peptidePOOL_reg1.csv",
    "AAV2E564AFP_and_BX_peptidePOOL_reg2.csv",
    "AAV2WTFP_and_BX_peptidePOOL_reg2.csv",
]

VARIANT_ORDER = ["WT", "D561A", "E562A", "E563A", "E564A"]
STATE_COLORS = {
    "NaCl": "#222222",
    "CaCl2": "#e74c3c",
}
VARIANT_COLORS = {
    "WT": "#111827",
    "D561A": "#2563eb",
    "E562A": "#059669",
    "E563A": "#d97706",
    "E564A": "#7c3aed",
}
COMBINED_COLORS = {
    "WT NaCl": "#111827",
    "WT CaCl2": "#ef4444",
    "D561A NaCl": "#2563eb",
    "D561A CaCl2": "#f97316",
    "E562A NaCl": "#059669",
    "E562A CaCl2": "#84cc16",
    "E563A NaCl": "#d97706",
    "E563A CaCl2": "#ec4899",
    "E564A NaCl": "#7c3aed",
    "E564A CaCl2": "#06b6d4",
}


@dataclass(frozen=True)
class Measurement:
    reg: int
    variant: str
    state: str
    protein: str
    start: int
    end: int
    sequence: str
    time_s: float
    value: float


def variant_from_name(path: Path) -> str:
    name = path.name
    if "WTFP" in name:
        return "WT"
    match = re.search(r"AAV2([A-Z]\d+[A-Z])FP", name)
    if not match:
        raise ValueError(f"Could not infer variant from file name: {path.name}")
    return match.group(1)


def reg_from_name(path: Path) -> int:
    match = re.search(r"_reg(\d+)\.csv$", path.name, re.IGNORECASE)
    if not match:
        raise ValueError(f"Could not infer Reg number from file name: {path.name}")
    return int(match.group(1))


def time_to_seconds(label: str) -> float | None:
    label = label.strip()
    if not label or label.lower() == "full-d":
        return None
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([smhd]?)", label, re.IGNORECASE)
    if not match:
        return None
    value = float(match.group(1))
    unit = match.group(2).lower() or "s"
    return value * {"s": 1, "m": 60, "h": 3600, "d": 86400}[unit]


def read_measurements(path: Path, normalization: str, use_right: bool) -> list[Measurement]:
    variant = variant_from_name(path)
    reg = reg_from_name(path)
    measurements: list[Measurement] = []

    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle))
    if len(rows) < 3:
        return measurements

    time_header, field_header = rows[0], rows[1]
    block_time: str | None = None
    value_cols: list[tuple[float, int]] = []
    full_d_cols: list[int] = []
    target_field = "#D right" if use_right else "#D"
    for col, top in enumerate(time_header):
        if top.strip():
            block_time = top.strip()
        if col < 8 or block_time is None:
            continue
        field = field_header[col].strip()
        if block_time.lower() == "full-d":
            if field == "#D":
                full_d_cols.append(col)
            continue
        time_s = time_to_seconds(block_time)
        if time_s is not None and field == target_field:
            value_cols.append((time_s, col))
    value_cols.sort(key=lambda item: item[0])

    for row in rows[2:]:
        if len(row) < 8:
            continue
        try:
            state = row[0].strip()
            protein = row[1].strip()
            start = int(float(row[2]))
            end = int(float(row[3]))
            sequence = row[4].strip()
            max_d = float(row[7])
        except ValueError:
            continue
        if not state or not sequence or max_d <= 0:
            continue

        full_d_values = []
        for col in full_d_cols:
            if col < len(row) and row[col].strip():
                try:
                    full_d_values.append(float(row[col]))
                except ValueError:
                    pass
        full_d_base = mean(full_d_values) if full_d_values else None

        for time_s, col in value_cols:
            if col >= len(row) or not row[col].strip():
                continue
            try:
                raw_value = float(row[col])
            except ValueError:
                continue
            if normalization == "full-d":
                if full_d_base is None or full_d_base <= 0:
                    continue
                value = raw_value / full_d_base * 100.0
            elif normalization == "max-d":
                value = raw_value / max_d * 100.0
            elif normalization == "none":
                value = raw_value
            else:
                raise ValueError(f"Unknown normalization mode: {normalization}")
            measurements.append(
                Measurement(reg, variant, state, protein, start, end, sequence, time_s, value)
            )
    return measurements


def summarize(measurements: list[Measurement]) -> dict[tuple, dict[float, tuple[float, float, int]]]:
    buckets: dict[tuple, dict[float, list[float]]] = defaultdict(lambda: defaultdict(list))
    for item in measurements:
        key = (item.reg, item.variant, item.state, item.protein, item.start, item.end, item.sequence)
        buckets[key][item.time_s].append(item.value)

    summary: dict[tuple, dict[float, tuple[float, float, int]]] = {}
    for key, by_time in buckets.items():
        summary[key] = {}
        for time_s, values in by_time.items():
            sd = stdev(values) if len(values) > 1 else 0.0
            summary[key][time_s] = (mean(values), sd, len(values))
    return summary


def nice_label(seconds: float) -> str:
    return f"{seconds:g}s"


def hex_to_rgb(color: str) -> tuple[int, int, int]:
    color = color.lstrip("#")
    return tuple(int(color[i:i + 2], 16) for i in (0, 2, 4))


def load_font(size: int, bold: bool = False) -> ImageFont.ImageFont:
    candidates = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    ]
    for candidate in candidates:
        try:
            return ImageFont.truetype(candidate, size=size)
        except OSError:
            continue
    return ImageFont.load_default(size=size)


def text_width(draw: ImageDraw.ImageDraw, text: str, font: ImageFont.ImageFont) -> int:
    box = draw.textbbox((0, 0), text, font=font)
    return box[2] - box[0]


def draw_wrapped_text(
    draw: ImageDraw.ImageDraw,
    xy: tuple[int, int],
    text: str,
    font: ImageFont.ImageFont,
    fill: str,
    max_width: int,
    line_gap: int = 2,
) -> int:
    words = text.split()
    lines: list[str] = []
    current = ""
    for word in words:
        trial = f"{current} {word}".strip()
        if not current or text_width(draw, trial, font) <= max_width:
            current = trial
        else:
            lines.append(current)
            current = word
    if current:
        lines.append(current)
    x, y = xy
    line_h = font.size + line_gap if hasattr(font, "size") else 14
    for line in lines:
        draw.text((x, y), line, font=font, fill=fill)
        y += line_h
    return y - xy[1]


def consensus_sequence(sequences: list[str]) -> str:
    unique = sorted(set(sequences))
    if not unique:
        return ""
    if len(unique) == 1:
        return unique[0]
    max_len = max(len(seq) for seq in unique)
    chars = []
    for idx in range(max_len):
        residues = {seq[idx] if idx < len(seq) else "-" for seq in unique}
        chars.append(next(iter(residues)) if len(residues) == 1 else "X")
    return "".join(chars).replace("-", "X")


def render_gui_like_png(
    series_list: list[dict],
    title: str,
    y_label: str,
    output_path: Path,
    color_map: dict[str, str],
    symmetric_y: bool = False,
) -> None:
    if not series_list:
        return

    width, height = 1280, 640
    x0, y0 = 72, 86
    plot_w, plot_h = 910, 450

    all_times = sorted({t for series in series_list for t in series["values"]})
    if not all_times:
        return
    x_min, x_max = min(all_times), max(all_times)
    use_log_x = x_min > 0 and x_max / x_min >= 20
    y_values = [v[0] + v[1] for series in series_list for v in series["values"].values()]
    y_low_values = [v[0] - v[1] for series in series_list for v in series["values"].values()]
    if symmetric_y:
        max_abs = max(
            [abs(value) for value in y_values + y_low_values] or [1.0]
        )
        y_limit = max(1.0, math.ceil(max_abs * 1.15))
        y_min = -y_limit
        y_max = y_limit
    else:
        y_min = min(0.0, min(y_low_values) if y_low_values else 0.0)
        y_max = max(y_values) if y_values else 1.0
        if y_min < 0:
            y_min = math.floor(y_min * 1.15 / 5) * 5
        y_max = max(5.0, math.ceil(y_max * 1.15 / 5) * 5)

    def x_scale(t: float) -> float:
        if x_min == x_max:
            return x0 + plot_w / 2
        if use_log_x:
            return x0 + (math.log10(t) - math.log10(x_min)) / (math.log10(x_max) - math.log10(x_min)) * plot_w
        return x0 + (t - x_min) / (x_max - x_min) * plot_w

    def y_scale(v: float) -> float:
        return y0 + plot_h - (v - y_min) / (y_max - y_min) * plot_h

    image = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(image)
    font_title = load_font(22)
    font_label = load_font(16)
    font_tick = load_font(14)
    font_legend = load_font(15)

    draw.text(((width - text_width(draw, title, font_title)) / 2, 8), title, font=font_title, fill="#111111")
    draw.line((x0, y0, x0, y0 + plot_h), fill="#111111", width=2)
    draw.line((x0, y0 + plot_h, x0 + plot_w, y0 + plot_h), fill="#111111", width=2)

    y_range = y_max - y_min
    if symmetric_y and y_range <= 10:
        y_step = 1
    else:
        y_step = 5 if y_range <= 50 else 10
    tick = math.ceil(y_min / y_step) * y_step
    while tick <= y_max + 1e-9:
        y = y_scale(tick)
        draw.line((x0, y, x0 + plot_w, y), fill="#d9d9d9", width=1)
        label = f"{tick:g}"
        draw.text((x0 - 12 - text_width(draw, label, font_tick), y - 8), label, font=font_tick, fill="#111111")
        tick += y_step
    for t in all_times:
        x = x_scale(t)
        draw.line((x, y0, x, y0 + plot_h), fill="#d9d9d9", width=1)
        label = f"{int(t):g}"
        draw.text((x - text_width(draw, label, font_tick) / 2, y0 + plot_h + 8), label, font=font_tick, fill="#111111")

    for series in series_list:
        color = hex_to_rgb(color_map.get(series["name"], "#374151"))
        marker = series.get("marker", "circle")
        pts = []
        for t in sorted(series["values"]):
            avg, sd, _n = series["values"][t]
            x = x_scale(t)
            y = y_scale(avg)
            pts.append((x, y))
            if sd > 0:
                y_hi = y_scale(avg + sd)
                y_lo = y_scale(max(y_min, avg - sd))
                draw.line((x, y_hi, x, y_lo), fill=color, width=2)
                draw.line((x - 5, y_hi, x + 5, y_hi), fill=color, width=2)
                draw.line((x - 5, y_lo, x + 5, y_lo), fill=color, width=2)
        if len(pts) > 1:
            draw.line(pts, fill=color, width=3)
        for x, y in pts:
            if marker == "square":
                draw.rectangle((x - 6, y - 6, x + 6, y + 6), fill=color, outline=color)
            else:
                draw.ellipse((x - 6, y - 6, x + 6, y + 6), fill=color, outline=color)

    x_label = "Labeling time (sec)"
    draw.text(((width - text_width(draw, x_label, font_label)) / 2, height - 42), x_label, font=font_label, fill="#111111")
    rotated = Image.new("RGBA", (360, 28), (255, 255, 255, 0))
    rd = ImageDraw.Draw(rotated)
    rd.text((0, 0), y_label, font=font_label, fill="#111111")
    rotated = rotated.rotate(90, expand=True)
    image.paste(rotated, (6, y0 + 120), rotated)

    legend_names = []
    by_name = {}
    for series in series_list:
        if series["name"] not in by_name:
            legend_names.append(series["name"])
            by_name[series["name"]] = series
    lx, ly = x0 + plot_w + 28, y0 + 16
    for name in legend_names:
        series = by_name[name]
        color = hex_to_rgb(color_map.get(name, "#374151"))
        draw.line((lx, ly, lx + 28, ly), fill=color, width=3)
        if series.get("marker") == "square":
            draw.rectangle((lx + 8, ly - 6, lx + 20, ly + 6), fill=color, outline=color)
        else:
            draw.ellipse((lx + 8, ly - 6, lx + 20, ly + 6), fill=color, outline=color)
        draw.text((lx + 36, ly - 9), name, font=font_legend, fill="#111111")
        ly += 22

    output_path.parent.mkdir(parents=True, exist_ok=True)
    image.save(output_path)


def y_axis_label(normalization: str) -> str:
    if normalization == "full-d":
        return "Deuterium uptake (% Full-D)"
    if normalization == "max-d":
        return "Deuterium uptake (% MaxD)"
    return "Deuterium uptake (#D)"


def make_variant_plots(summary: dict, output_dir: Path, normalization: str) -> list[Path]:
    written = []
    y_label = y_axis_label(normalization)
    for reg in sorted({key[0] for key in summary}):
        for variant in VARIANT_ORDER:
            peptide_keys = sorted(
                {key[3:] for key in summary if key[0] == reg and key[1] == variant},
                key=lambda item: (item[1], item[2], item[3]),
            )
            for protein, start, end, sequence in peptide_keys:
                series = []
                for state in sorted({key[2] for key in summary if key[0] == reg and key[1] == variant}):
                    key = (reg, variant, state, protein, start, end, sequence)
                    if key in summary:
                        marker = "square" if state == "CaCl2" else "circle"
                        series.append({"name": state, "values": summary[key], "marker": marker})
                if series:
                    out = output_dir / "by_variant" / f"reg{reg}_{variant}_{start}_{end}_uptake.png"
                    render_gui_like_png(series, f"{start}-{end} {sequence}", y_label, out, STATE_COLORS)
                    written.append(out)
    return written


def make_region_plots(summary: dict, output_dir: Path, normalization: str) -> list[Path]:
    written = []
    y_label = y_axis_label(normalization)
    for reg in sorted({key[0] for key in summary}):
        regions = sorted({(key[4], key[5]) for key in summary if key[0] == reg})
        for start, end in regions:
            region_keys = [key for key in summary if key[0] == reg and key[4] == start and key[5] == end]
            seq_label = consensus_sequence([key[6] for key in region_keys])
            series = []
            for variant in VARIANT_ORDER:
                for state in sorted({key[2] for key in region_keys}):
                    matches = [
                        key for key in region_keys
                        if key[1] == variant and key[2] == state
                    ]
                    for key in sorted(matches, key=lambda k: k[6]):
                        marker = "square" if state == "CaCl2" else "circle"
                        series.append({"name": f"{variant} {state}", "values": summary[key], "marker": marker})
            if series:
                out = output_dir / "by_region" / f"reg{reg}_{start}_{end}_uptake.png"
                render_gui_like_png(series, f"{start}-{end} {seq_label}", y_label, out, COMBINED_COLORS)
                written.append(out)
    return written


def write_summary_csv(summary: dict, output_path: Path) -> None:
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Reg", "Variant", "State", "Protein", "Start", "End", "Sequence", "Time_s", "Mean", "SD", "N"])
        for key in sorted(summary):
            reg, variant, state, protein, start, end, sequence = key
            for time_s, (avg, sd, n) in sorted(summary[key].items()):
                writer.writerow([reg, variant, state, protein, start, end, sequence, time_s, avg, sd, n])


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Draw HDX-MS uptake plots for AAV2 WT and mutant CSV files.")
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT_DIR)
    parser.add_argument("--output-dir", type=Path, default=Path("hdx_uptake_output"))
    parser.add_argument("--group-mode", choices=["variant", "region", "both"], default="both",
                        help="variant: one PNG per variant and Reg; region: one PNG per Start-End and Reg.")
    parser.add_argument("--normalization", choices=["full-d", "max-d", "none"], default="full-d",
                        help="Correction method. full-d uses each file's own Full-D #D values.")
    parser.add_argument("--normalize-full-d", action="store_true",
                        help="Shortcut for --normalization full-d.")
    parser.add_argument("--normalize-maxd", action="store_true",
                        help="Shortcut for --normalization max-d.")
    parser.add_argument("--use-right", action="store_true", help="Use '#D right' instead of '#D' when available.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    files = []
    for name in dict.fromkeys(DEFAULT_FILES):
        path = args.input_dir / name
        if path.exists():
            files.append(path)
        else:
            print(f"Warning: missing file skipped: {path}")
    if not files:
        raise SystemExit(f"No input CSV files found in {args.input_dir}")

    normalization = args.normalization
    if args.normalize_maxd:
        normalization = "max-d"
    if args.normalize_full_d:
        normalization = "full-d"

    args.output_dir.mkdir(parents=True, exist_ok=True)
    measurements = []
    for path in files:
        measurements.extend(read_measurements(path, normalization, args.use_right))
    summary = summarize(measurements)
    write_summary_csv(summary, args.output_dir / "uptake_summary.csv")

    written: list[Path] = []
    if args.group_mode in {"variant", "both"}:
        written.extend(make_variant_plots(summary, args.output_dir, normalization))
    if args.group_mode in {"region", "both"}:
        written.extend(make_region_plots(summary, args.output_dir, normalization))

    print(f"Read {len(files)} files and summarized {len(summary)} peptide/state groups.")
    print(f"Normalization: {normalization}")
    print(f"Wrote {len(written)} PNG plot files to {args.output_dir.resolve()}")
    print(f"Wrote summary table to {(args.output_dir / 'uptake_summary.csv').resolve()}")


if __name__ == "__main__":
    main()
