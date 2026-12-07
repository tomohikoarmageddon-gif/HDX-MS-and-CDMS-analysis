from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

SOURCE = Path('data/peptides_pool_results.csv')
OUT = Path(__file__).resolve().parent
d = pd.read_csv(SOURCE, header=1)
keys = ['Protein', 'Start', 'End', 'Sequence']
times = [15, 30, 180, 600, 3600]
records = []
for ti, time in enumerate(times):
    columns = [10 + 8 * (ti * 3 + r) for r in range(3)]
    frame = d[['Protein State'] + keys].copy()
    for r, col in enumerate(columns):
        frame[f'rep{r+1}'] = pd.to_numeric(d.iloc[:, col], errors='coerce')
    # Collapse charge states within each replicate before averaging replicates.
    grouped = frame.groupby(['Protein State'] + keys, dropna=False)[['rep1','rep2','rep3']].mean()
    control = grouped.loc['control']
    heat = grouped.loc['heat']
    common = control.index.intersection(heat.index)
    for key in common:
        c = control.loc[key].to_numpy(dtype=float)
        h = heat.loc[key].to_numpy(dtype=float)
        if not np.isfinite(c).any() or not np.isfinite(h).any():
            continue
        records.append(dict(zip(keys, key), time_s=time,
                            control_mean_D=np.nanmean(c), heat_mean_D=np.nanmean(h),
                            delta_D=np.nanmean(h)-np.nanmean(c),
                            n_control=int(np.isfinite(c).sum()), n_heat=int(np.isfinite(h).sum())))
results = pd.DataFrame(records).sort_values(['time_s','Start','End','Sequence'])
results.to_csv(OUT / 'woods_plot_data.csv', index=False)
plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10, 'pdf.fonttype':42, 'svg.fonttype':'none'})
fig, axes = plt.subplots(5, 1, figsize=(13, 12), sharex=True, sharey=True)
limit = max(1, np.ceil(results.delta_D.abs().max() * 1.1))
for ax, time in zip(axes, times):
    sub = results[results.time_s == time]
    segments = [[(row.Start, row.delta_D),(row.End,row.delta_D)] for row in sub.itertuples()]
    colors = ['#c94343' if v > 0 else '#2878b5' if v < 0 else '#777777' for v in sub.delta_D]
    ax.add_collection(LineCollection(segments, colors=colors, linewidths=1.1, alpha=.8))
    ax.axhline(0, color='#555555', linewidth=.7, zorder=0)
    ax.set_ylim(-limit, limit)
    ax.grid(axis='y', color='#e9e9e9', linewidth=.6)
    ax.set_axisbelow(True)
    ax.text(.012, .89, f'{time:,} s', transform=ax.transAxes, weight='bold', fontsize=11)
    ax.text(.988, .89, f'{len(sub)} peptides', transform=ax.transAxes, ha='right', color='#666666', fontsize=9)
    ax.spines[['top','right']].set_visible(False)
axes[-1].set_xlim(0, int(d.End.max())+5)
axes[-1].set_xticks(np.arange(0, int(d.End.max())+1, 50))
axes[-1].set_xlabel('Residue position (AAV8 VP1)')
fig.supylabel('Deuterium uptake difference, heat − control (D)', x=.025, fontsize=12)
fig.suptitle('AAV8 VP1 | Woods plot', x=.08, ha='left', fontsize=19, weight='bold', y=.985)
fig.legend(handles=[Line2D([0],[0], color='#c94343', lw=2, label='Increased uptake'), Line2D([0],[0], color='#2878b5', lw=2, label='Decreased uptake')], loc='upper right', bbox_to_anchor=(.97,.991), ncol=2, frameon=False)
fig.text(.08,.018,'Mean of 3 measurement columns per time point; charge states averaged within each replicate.\nHorizontal bars span peptide start–end positions. Colors indicate direction only; no significance test applied.', fontsize=9, color='#555555')
fig.subplots_adjust(left=.08,right=.97,top=.94,bottom=.095,hspace=.19)
for suffix in ['png','pdf','svg']:
    fig.savefig(OUT / f'woods_plot.{suffix}', dpi=220, facecolor='white')
print(results.groupby('time_s').size().to_string())
print('Maximum absolute difference:',results.delta_D.abs().max())
print('Replicate counts:', results[['n_control','n_heat']].value_counts().to_dict())
