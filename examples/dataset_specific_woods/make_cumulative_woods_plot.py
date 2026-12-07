from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
d = pd.read_csv(OUT / 'woods_plot_data.csv')
keys = ['Protein', 'Start', 'End', 'Sequence']
wide = d.pivot(index=keys, columns='time_s', values='delta_D')
assert wide.shape == (353, 5) and wide.notna().all().all()
result = wide.copy()
result['sum_delta_D'] = wide.sum(axis=1, min_count=5)
threshold = 3.281  # Retained from ResidualPlot_AAV8_nonheat-control.ipynb; not re-estimated.
result['color'] = np.where(result.sum_delta_D > threshold, 'red', np.where(result.sum_delta_D < -threshold, 'blue', 'gray'))
result.reset_index().to_csv(OUT / 'woods_plot_cumulative_data.csv', index=False)
plt.rcParams.update({'font.family':'Arial', 'font.size':24, 'pdf.fonttype':42, 'svg.fonttype':'none'})
fig, ax = plt.subplots(figsize=(7,5), dpi=300)
for row in result.reset_index().itertuples():
    ax.plot([row.Start,row.End], [row.sum_delta_D]*2, color=row.color, linewidth=2.5)
for start,end in [(262,269),(326,331),(381,385),(450,460),(490,505),(525,539),(545,558),(581,593),(704,709)]:
    ax.axvspan(start,end,color='pink',alpha=.3)
ax.axhline(threshold, ls=':', color='brown', linewidth=2)
ax.axhline(-threshold, ls=':', color='brown', linewidth=2)
ax.axhline(0,ls='-',color='black',linewidth=1,alpha=.7)
lower = min(-4, np.floor(result.sum_delta_D.min()/2)*2)
upper = max(15, np.ceil(result.sum_delta_D.max()/2)*2+1)
ax.set_ylim(lower,upper)
ax.set_yticks(np.arange(lower,upper,4 if upper-lower>24 else 2))
ax.set_xlim(1,738)
ax.set_xticks(np.arange(0,738,100))
ax.tick_params(labelsize=15)
# The reference figure contains no title or axis labels.
fig.subplots_adjust(left=.12,right=.97,bottom=.12,top=.96)
for ext in ['png','pdf','svg']:
    fig.savefig(OUT / f'woods_plot_cumulative.{ext}', dpi=300, facecolor='white')
print('Peptides:',len(result))
print('Range:',result.sum_delta_D.min(),result.sum_delta_D.max())
print('Colors:',result.color.value_counts().to_dict())
