#!/usr/bin/env python3
"""Plot every measured peptide in an HDExaminer pool on A4 PNG sheets.

One peptide (protein/start/end/sequence) per panel, all states overlaid.
Raw #D is converted to neutral-mass uptake in Da; no normalization is applied.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
import textwrap
import zipfile
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
if (ROOT / ".python_deps").is_dir():
    sys.path.insert(0, str(ROOT / ".python_deps"))
if "MPLCONFIGDIR" not in os.environ:
    import tempfile
    os.environ["MPLCONFIGDIR"] = str(Path(tempfile.gettempdir()) / "hdx_pool_a4_matplotlib")

MASS_DELTA_DA = 1.00627674589
STATE_COLORS = {"Full": "#1565c0", "Empty": "#d62728", "Control": "#1565c0",
                "CaCl2": "#d62728", "MgCl2": "#2ca02c"}
STATE_ORDER = ("Full", "Empty", "Control", "CaCl2", "MgCl2")
BASE = ["State", "Protein", "Start", "End", "Sequence", "Search RT", "Charge", "Max D"]


def exposure_seconds(value):
    match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*(s|sec|m|min|h|d)?", value.strip(), re.I)
    if not match:
        return None
    return float(match[1]) * {"s": 1, "sec": 1, "m": 60, "min": 60, "h": 3600, "d": 86400}[match[2].lower() if match[2] else "s"]


def numeric(value):
    try:
        number = float(value)
        return number if math.isfinite(number) else None
    except (ValueError, TypeError):
        return None


def read_pool(path):
    """Preserve exposure replicate columns; do not count charges as replicates."""
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.reader(handle))
    index = next((i for i, r in enumerate(rows) if [v.strip() for v in r[:8]] == BASE), None)
    if index is None:
        raise ValueError("HDExaminer field header not found.")
    fields = rows[index]
    top = next((r for r in reversed(rows[:index]) if any(exposure_seconds(v) is not None for v in r[8:])), None)
    if top is None:
        raise ValueError("Exposure header not found.")
    columns, replicate_counts, group = [], defaultdict(int), ""
    for col, field in enumerate(fields):
        if col < len(top) and top[col].strip():
            group = top[col].strip()
        if col < 8 or field.strip() != "#D":
            continue
        seconds = exposure_seconds(group)
        if seconds is not None:
            replicate_counts[seconds] += 1
            columns.append((col, seconds, replicate_counts[seconds]))
    if not columns:
        raise ValueError("No numeric #D exposure columns found.")
    # key -> state -> (time, replicate) -> charge -> feature observations.
    pool = defaultdict(lambda: defaultdict(lambda: defaultdict(lambda: defaultdict(list))))
    measured_rows, skipped_rows, n_observations = 0, [], 0
    for line, row in enumerate(rows[index + 1:], index + 2):
        if len(row) < 8 or not row[0].strip() or not row[4].strip():
            continue
        values = [(t, rep, value) for col, t, rep in columns if col < len(row)
                  for value in [numeric(row[col])] if value is not None]
        if not values:
            skipped_rows.append({"csv_row": line, "reason": "no finite #D exposure values"})
            continue
        state = row[0].strip()
        canonical = next((s for s in STATE_COLORS if s.lower() == state.lower()), None)
        if canonical is None:
            raise ValueError(f"Color not specified for state {state!r} (CSV row {line}).")
        sequence = re.sub(r"[\s*]", "", row[4]).upper()
        start, end = int(float(row[2])), int(float(row[3]))
        if end - start + 1 != len(sequence):
            raise ValueError(f"Sequence length disagrees with Start/End at CSV row {line}.")
        key = (row[1].strip(), start, end, sequence)
        for t, replicate, raw_d in values:
            pool[key][canonical][(t, replicate)][row[6].strip()].append(raw_d * MASS_DELTA_DA)
        measured_rows += 1
        n_observations += len(values)
    if not pool:
        raise ValueError("No measurable peptides found.")
    return pool, dict(measured_rows=measured_rows, observations=n_observations, skipped_rows=skipped_rows)


def summarize_pool(pool):
    summary, processed = {}, []
    for key, states in pool.items():
        summary[key] = {}
        for state, time_replicates in states.items():
            by_time = defaultdict(list)
            for (t, replicate), charges in sorted(time_replicates.items()):
                value = mean(mean(features) for features in charges.values())
                by_time[t].append(value)
                processed.append(dict(protein=key[0], start=key[1], end=key[2], sequence=key[3],
                                      state=state, time_s=t, replicate=replicate, uptake_da=value,
                                      n_charges=len(charges)))
            summary[key][state] = {t: (mean(values), stdev(values) if len(values) > 1 else None, len(values))
                                    for t, values in sorted(by_time.items())}
    return summary, processed


def write_csv(path, fields, rows):
    with Path(path).open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def draw_page(path, keys, summary, page, total_pages, first_index, source_name, dpi):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator, NullFormatter
    width_px = round(210 / 25.4 * dpi)
    height_px = round(297 / 25.4 * dpi)
    fig, axes = plt.subplots(10, 5, figsize=(width_px / dpi, height_px / dpi))
    fig.subplots_adjust(left=.075, right=.985, bottom=.04, top=.94, wspace=.38, hspace=.85)
    states = [s for s in STATE_ORDER if any(s in v for v in summary.values())]
    all_times = sorted({t for v in summary.values() for state in v.values() for t in state})
    positive = [t for t in all_times if t > 0]
    log_time = positive and max(positive) / min(positive) >= 20
    many_times = len(all_times) > 6
    tick_times = ([all_times[0], all_times[len(all_times)//2], all_times[-1]] if many_times else all_times)
    multiple_proteins = len({k[0] for k in summary}) > 1
    for slot, ax in enumerate(axes.flat):
        if slot >= len(keys):
            ax.set_visible(False)
            continue
        key = keys[slot]
        lower, upper = 0., 0.
        for state in states:
            points = summary[key].get(state)
            if not points:
                continue
            times = list(points)
            averages = [points[t][0] for t in times]
            errors = [points[t][1] or 0 for t in times]
            lower = min(lower, min(a-e for a,e in zip(averages, errors)))
            upper = max(upper, max(a+e for a,e in zip(averages, errors)))
            ax.errorbar(times, averages, yerr=errors, color=STATE_COLORS[state],
                        marker="o", markersize=1.5, linewidth=.65, elinewidth=.45,
                        capsize=1.2, capthick=.45)
        if log_time:
            if 0 in all_times:
                ax.set_xscale("symlog", linthresh=min(positive)/10)
            else:
                ax.set_xscale("log")
        if len(all_times) > 1:
            left, right = all_times[0], all_times[-1]
            if log_time and left > 0:
                ax.set_xlim(left / 1.22, right * 1.22)
            else:
                padding = (right - left) * .045
                ax.set_xlim(left - padding, right + padding)
        ax.set_xticks(tick_times)
        ax.set_xticklabels([f"{t:g}" for t in tick_times])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.tick_params(axis="both", labelsize=4.6, pad=1.1, length=1.7, width=.45)
        ax.tick_params(axis="x", which="minor", length=.9, width=.3)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3, min_n_ticks=2))
        ax.set_ylim(min(0, lower * 1.12), max(.5, upper * 1.12))
        sequence = "\n".join(textwrap.wrap(key[3], 24))
        label = f"{first_index + slot:03d} | {key[1]}-{key[2]}"
        if multiple_proteins:
            label += f" | {key[0]}"
        ax.set_title(f"{label}\n{sequence}", fontsize=5.0, pad=2.3, linespacing=1.05)
        ax.spines[["top", "right"]].set_visible(False)
        for spine in ax.spines.values():
            spine.set_linewidth(.45)
        ax.grid(which="major", color="#dddddd", linewidth=.3)
    fig.suptitle(f"{source_name} | Uptake (Da)", x=.5, y=.993, fontsize=8.3)
    handles = [Line2D([], [], color=STATE_COLORS[s], marker="o", markersize=2.6, linewidth=1, label=s) for s in states]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .984),
               ncols=len(states), fontsize=7, frameon=False, borderaxespad=.1, handlelength=2)
    fig.supylabel("Uptake (Da)", x=.013, fontsize=8.5)
    fig.supxlabel("Labeling time (sec)", y=.018, fontsize=8.5)
    fig.text(.985, .009, f"{page}/{total_pages}", ha="right", fontsize=7)
    fig.text(.075, .009, "Raw uptake; charge mean within each replicate; mean +/- SD", fontsize=5.5)
    fig.savefig(path, dpi=dpi, facecolor="white", bbox_inches=None)
    plt.close(fig)


def run_pool_a4(input_file, output_dir, dpi=100):
    input_file, output = Path(input_file).expanduser().resolve(), Path(output_dir)
    pool, input_stats = read_pool(input_file)
    summary, processed = summarize_pool(pool)
    keys = sorted(summary, key=lambda k: (k[0], k[1], k[2], k[3]))
    output.mkdir(parents=True, exist_ok=True)
    pages = []
    total_pages = math.ceil(len(keys) / 50)
    index_rows, summary_rows = [], []
    for index, key in enumerate(keys):
        index_rows.append(dict(panel=index+1, page=index//50+1, row=(index%50)//5+1,
                               column=index%5+1, protein=key[0], start=key[1], end=key[2],
                               sequence=key[3], states=";".join(s for s in STATE_ORDER if s in summary[key])))
        for state, values in summary[key].items():
            for t, (avg, sd, n) in values.items():
                summary_rows.append(dict(protein=key[0], start=key[1], end=key[2], sequence=key[3],
                                         state=state, time_s=t, mean_da=avg, sd_da=sd if sd is not None else "", n=n))
    for page in range(1, total_pages + 1):
        first = (page - 1) * 50
        path = output / f"{input_file.stem}_uptake_Da_A4_p{page:02d}.png"
        draw_page(path, keys[first:first+50], summary, page, total_pages, first+1, input_file.stem, dpi)
        pages.append(path)
        print(f"Page {page}/{total_pages}: {len(keys[first:first+50])} peptides -> {path.name}", flush=True)
    write_csv(output / "peptide_page_index.csv", list(index_rows[0]), index_rows)
    write_csv(output / "uptake_summary_da.csv", list(summary_rows[0]), summary_rows)
    write_csv(output / "processed_replicates_da.csv", list(processed[0]), processed)
    metadata = dict(input_file=str(input_file), input_sha256=hashlib.sha256(input_file.read_bytes()).hexdigest(),
                    peptides=len(keys), pages=total_pages, grid_columns=5, grid_rows=10,
                    paper="A4 portrait", dpi=dpi, state_colors=STATE_COLORS,
                    raw_field="#D", da_conversion_factor=MASS_DELTA_DA, normalization="none",
                    charge_policy="mean within charge features, then equal-weight charge mean per exposure replicate column",
                    uncertainty="sample SD across exposure-column replicates; charges are not independent biological replicates",
                    **input_stats)
    (output / "plot_settings.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8")
    with zipfile.ZipFile(output / f"{input_file.stem}_A4_PNG_all_pages.zip", "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path in pages:
            archive.write(path, path.name)
    return pages


# Use matching bundled libraries on this computer when standard packages are
# not installed; elsewhere install matplotlib, Pillow and reportlab normally.
try:
    from PIL import Image
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.utils import ImageReader
    from reportlab.pdfgen.canvas import Canvas
except ImportError as exc:
    raise ImportError('Install dependencies in the active Python environment: '
                      'python -m pip install matplotlib Pillow reportlab') from exc

def make_pdf(input_dir, output_file, dpi=100):
    input_dir, output_file = Path(input_dir), Path(output_file)
    pages = sorted(input_dir.glob('*_uptake_Da_A4_p*.png'))
    if not pages:
        raise ValueError('No A4 uptake PNG pages found.')
    settings = json.loads((input_dir / 'plot_settings.json').read_text())
    if len(pages) != settings['pages']:
        raise ValueError('Page count does not match the peptide index.')
    width_px, height_px = round(210 / 25.4 * dpi), round(297 / 25.4 * dpi)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    canvas = Canvas(str(output_file), pagesize=A4, pageCompression=1)
    canvas.setTitle(Path(settings['input_file']).stem + ' - Uptake (Da) - A4 5 x 10')
    canvas.setSubject(f'{settings["peptides"]} peptides; A4 portrait; {dpi} dpi raster pages; colors: blue Full/Control, red Empty/CaCl2, green MgCl2')
    for source in pages:
        with Image.open(source) as original:
            page = original.convert('RGB').resize((width_px, height_px), Image.Resampling.LANCZOS)
        canvas.drawImage(ImageReader(page), 0, 0, width=A4[0], height=A4[1])
        canvas.showPage()
    canvas.save()
    print(f'{len(pages)} pages; A4 210 x 297 mm; raster {width_px} x {height_px} px at {dpi} dpi')
    print(output_file.resolve())


def run_uptake_a4_pdf(input_file, output_dir, dpi=100):
    """One call: CSV -> all peptides -> 5x10 A4 pages -> one raster PDF."""
    if not isinstance(dpi, int) or not 72 <= dpi <= 1200:
        raise ValueError('dpi must be an integer between 72 and 1200.')
    input_file, output_dir = Path(input_file).expanduser().resolve(), Path(output_dir).expanduser()
    pages = run_pool_a4(input_file, output_dir, dpi=dpi)
    pdf_file = output_dir / f'{input_file.stem}_uptake_Da_A4_5x10_{dpi}dpi.pdf'
    make_pdf(output_dir, pdf_file, dpi=dpi)
    return pdf_file


def main():
    parser = argparse.ArgumentParser(description='CSV to A4 5-column x 10-row uptake PDF (Da).')
    parser.add_argument('input_file', type=Path)
    parser.add_argument('--output-dir', type=Path, default=Path('uptake_a4_pdf_output'))
    parser.add_argument('--dpi', type=int, default=100)
    args = parser.parse_args()
    try:
        run_uptake_a4_pdf(args.input_file, args.output_dir, dpi=args.dpi)
    except (ValueError, OSError) as exc:
        parser.exit(2, f'Error: {exc}\n')


if __name__ == '__main__':
    main()
