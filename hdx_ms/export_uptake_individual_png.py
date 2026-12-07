#!/usr/bin/env python3
"""Export one Word-ready PNG per peptide without changing earlier scripts."""
import argparse
import csv
import json
import math
import re
import textwrap
import zipfile
from pathlib import Path

from plot_uptake_pool_a4 import read_pool, summarize_pool, STATE_COLORS, STATE_ORDER, MASS_DELTA_DA


def draw_individual(path, number, key, state_points, dpi=300):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, NullFormatter
    fig, ax = plt.subplots(figsize=(3.6, 2.7), layout='constrained')
    times_all = sorted({t for points in state_points.values() for t in points})
    positive = [t for t in times_all if t > 0]
    lower, upper = 0., 0.
    for state in STATE_ORDER:
        points = state_points.get(state)
        if not points:
            continue
        times = list(points)
        averages = [points[t][0] for t in times]
        errors = [points[t][1] or 0 for t in times]
        lower = min(lower, min(a-e for a,e in zip(averages, errors)))
        upper = max(upper, max(a+e for a,e in zip(averages, errors)))
        ax.errorbar(times, averages, yerr=errors, color=STATE_COLORS[state],
                    label=state, marker='o', markersize=3.2, linewidth=1.25,
                    elinewidth=.8, capsize=2, capthick=.8)
    use_log = bool(positive) and max(positive)/min(positive) >= 20
    if use_log:
        if 0 in times_all:
            ax.set_xscale('symlog', linthresh=min(positive)/10)
        else:
            ax.set_xscale('log')
    if len(times_all) > 1:
        if use_log and times_all[0] > 0:
            ax.set_xlim(times_all[0]/1.2, times_all[-1]*1.2)
        else:
            pad = (times_all[-1]-times_all[0])*.04
            ax.set_xlim(times_all[0]-pad, times_all[-1]+pad)
    tick_times = times_all if len(times_all) <= 6 else [times_all[0], times_all[len(times_all)//2], times_all[-1]]
    ax.set_xticks(tick_times)
    ax.set_xticklabels([f'{t:g}' for t in tick_times])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_locator(MaxNLocator(nbins=3, min_n_ticks=2))
    ax.set_ylim(min(0, lower*1.12), max(.5, upper*1.12))
    ax.tick_params(axis='both', labelsize=12.5, pad=2, width=.8, length=3)
    ax.set_xlabel('Labeling time (sec)', fontsize=13.5, labelpad=3)
    ax.set_ylabel('Uptake (Da)', fontsize=13.5, labelpad=3)
    sequence = '\n'.join(textwrap.wrap(key[3], 26))
    fig.suptitle(f'{number:03d}  {key[0]}  {key[1]}-{key[2]}\n{sequence}',
                 fontsize=11.5, linespacing=1.0)
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(which='major', color='#dddddd', linewidth=.5)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside lower center', ncols=min(3, len(labels)),
               frameon=False, fontsize=11, handlelength=1.5, columnspacing=1,
               labelspacing=.2, borderpad=.1)
    fig.savefig(path, dpi=dpi, facecolor='white', bbox_inches=None)
    plt.close(fig)


def run_export(input_file, output_dir, dpi=300):
    output_dir = Path(output_dir)
    image_dir = output_dir/'individual_png'
    image_dir.mkdir(parents=True, exist_ok=True)
    pool, stats = read_pool(input_file)
    summary, _ = summarize_pool(pool)
    keys = sorted(summary, key=lambda k:(k[0], k[1], k[2], k[3]))
    entries = []
    for index, key in enumerate(keys, 1):
        protein = re.sub(r'[^A-Za-z0-9_.-]', '_', key[0])
        name = f'{index:04d}_{protein}_{key[1]}-{key[2]}_{key[3]}.png'
        path = image_dir/name
        draw_individual(path, index, key, summary[key], dpi)
        entries.append(dict(index=index, filename=name, protein=key[0], start=key[1], end=key[2],
                            sequence=key[3], states=';'.join(s for s in STATE_ORDER if s in summary[key]),
                            page=(index-1)//50+1, row=((index-1)%50)//5+1, column=(index-1)%5+1))
        if index % 50 == 0 or index == len(keys):
            print(f'Individual PNGs: {index}/{len(keys)}', flush=True)
    index_file = output_dir/'peptide_image_index.csv'
    with index_file.open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(entries[0]))
        writer.writeheader()
        writer.writerows(entries)
    settings = dict(input_file=str(Path(input_file).resolve()), peptides=len(keys), dpi=dpi,
                    pixels=[round(3.6*dpi), round(2.7*dpi)], aspect_ratio='width:height=4:3',
                    conversion_factor_da=MASS_DELTA_DA, normalization='none', colors=STATE_COLORS,
                    charge_policy='equal-weight charge means within corresponding exposure replicate columns',
                    error_bars='sample SD across replicate columns', **stats)
    (output_dir/'individual_plot_settings.json').write_text(json.dumps(settings, indent=2), encoding='utf-8')
    archive_path = output_dir/'AAV8_4C_individual_uptake_PNG_all.zip'
    with zipfile.ZipFile(archive_path, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
        for entry in entries:
            archive.write(image_dir/entry['filename'], entry['filename'])
        archive.write(index_file, index_file.name)
    print(f'ZIP: {archive_path.resolve()}', flush=True)
    return entries


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_file', type=Path)
    parser.add_argument('output_dir', type=Path)
    parser.add_argument('--dpi', type=int, default=300)
    args = parser.parse_args()
    run_export(args.input_file, args.output_dir, args.dpi)
