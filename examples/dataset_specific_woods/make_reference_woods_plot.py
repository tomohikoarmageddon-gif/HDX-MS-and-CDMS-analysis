from pathlib import Path
import csv
import sys
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

REFERENCE = Path('data/Woods Plot')
sys.path.insert(0, str(REFERENCE))
import plot_woods as woods

SOURCE = Path('data/peptides_pool_results.csv')
OUT = Path(__file__).resolve().parent / 'reference_format'
OUT.mkdir(exist_ok=True)
# Adapt the metadata header expected by the reference parser; data remain unchanged.
with SOURCE.open(newline='', encoding='utf-8-sig') as f:
    rows = list(csv.reader(f))
assert rows[1][0] == 'Protein State'
rows[1][0] = 'State'
adapted = OUT / 'input_header_adapted.csv'
with adapted.open('w', newline='', encoding='utf-8') as f:
    csv.writer(f).writerows(rows)
pool = woods.PeptidePool(adapted)
points = pool.timepoints
assert points == [15.,30.,180.,600.,3600.]
ci = woods.gui_welch_confidence_limit(pool,'control','heat','raw',points,.01,True)
records = woods.build_records(pool,'control','heat','raw',points,.01,True,ci)
assert len(records) == 353
plt.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none'})
written = woods.plot_records(
    records=records, output_base=OUT/'woods_heat_vs_control_accumulated',
    title='', ylabel='', alpha=.01, formats=['png','pdf','svg'], dpi=300,
    width=8.,height=3.,highlight_significant=True,show_errorbars=False,
    confidence_limit=ci,y_min=None,y_max=None,x_min=0.,x_max=None,
    show_title=False,show_axis_labels=False,show_ci_label=False)
woods.write_records_csv(OUT/'woods_accumulated_statistics.csv',records)
woods.write_significant_residue_summary_csv(OUT/'woods_significant_residue_ranges.csv',records)
metadata = dict(source=str(SOURCE), reference=str(REFERENCE/'plot_woods.ipynb'),
                timepoints=points,control='control',comparison='heat',alpha=.01,
                confidence_limit=ci.limit,peptides=len(records),
                significant=sum(r.significant for r in records),
                method='Reference implementation unchanged; measurements pooled across charge states as in reference; accumulated replicate sums use minimum available count across timepoints.')
(OUT/'method.json').write_text(json.dumps(metadata,indent=2))
print(json.dumps(metadata,indent=2))
print('\n'.join(map(str,written)))
