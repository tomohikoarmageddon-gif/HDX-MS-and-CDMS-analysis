from pathlib import Path
import csv, json, sys, statistics, math
from dataclasses import replace
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import t

ROOT=Path('.')
SOURCE=ROOT/'Results/peptides_pool_results_finalver.csv'
REFERENCE=Path('data/Woods Plot')
sys.path.insert(0,str(REFERENCE))
import plot_woods as woods
OUT=Path(__file__).resolve().parent/'finalver_pooled_sd'
OUT.mkdir(exist_ok=True)
with SOURCE.open(newline='',encoding='utf-8-sig') as f:
    rows=list(csv.reader(f))
# Reproduce cell 0 of pool_sd_all.ipynb exactly, including its RT completeness filter.
retained=[r for r in rows[2:] if '' not in r[8::8]]
sds=[]
for row in retained:
    if row[0] not in ['control','heat']: continue
    values=[float(s) for s in row[10::8] if s!='']
    for i in range(5): sds.append(statistics.stdev(values[3*i:3*i+3]))
pooled_sd=math.sqrt(sum(x*x for x in sds)/len(sds))
critical=float(t.ppf(.995,4))
single=critical*pooled_sd*math.sqrt(1/3+1/3)
cutoff=single*5
# Check the independent implementation against the supplied notebook cell.
cell=json.loads((ROOT/'pool_sd_all.ipynb').read_text())['cells'][0]
code=''.join(cell['source'])
code=code.replace("File = '~/Documents/Uchiyama Lab/Theme_Plans/Genome_release/Python_code/Results/peptides_pool_results_finalver.csv'",'File = '+repr(str(SOURCE)))
namespace={}
exec(compile(code,str(ROOT/'pool_sd_all.ipynb'),'exec'),namespace)
assert math.isclose(cutoff,float(namespace['Diff'])*5,rel_tol=1e-12)
filtered=OUT/'input_complete_rows.csv'
with filtered.open('w',newline='') as f: csv.writer(f).writerows(rows[:2]+retained)
pool=woods.PeptidePool(filtered)
ci=woods.ConfidenceLimit(cutoff,4,single/critical*5,critical,'pool_sd_all.ipynb cell 0: t(0.995,4) * pooledSD * sqrt(2/3) * 5')
records=woods.build_records(pool,'control','heat','raw',pool.timepoints,.01,True,ci)
# Every retained row has all 15 uptake observations; sums align across timepoints.
assert all(len(pool.measurements(s,p,tp,'raw'))%3==0 for s in pool.states for p in pool.peptides for tp in pool.timepoints)
plt.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none'})
woods.plot_records(records,OUT/'woods_heat_vs_control_accumulated_finalver','','',.01,['png','pdf','svg'],300,8.,3.,True,False,ci,None,None,0.,None,False,False,False)
woods.write_records_csv(OUT/'woods_accumulated_statistics.csv',records)
# Replace inherited column labels so the output names the actual test used.
stats_path=OUT/'woods_accumulated_statistics.csv'
text=stats_path.read_text().replace('GUI Welch CI limit','Pooled SD accumulated 99% threshold').replace('Significant by GUI CI','Exceeds pooled SD threshold')
stats_path.write_text(text)
woods.write_significant_residue_summary_csv(OUT/'woods_significant_residue_ranges.csv',records)
metadata=dict(source=str(SOURCE),method_notebook=str(ROOT/'pool_sd_all.ipynb'),pooled_sd=pooled_sd,t_critical=critical,df=4,alpha=.01,single_timepoint_threshold=single,accumulated_threshold=cutoff,timepoints=pool.timepoints,retained_rows=len(retained),excluded_rows=len(rows)-2-len(retained),plotted_peptides=len(records),positive_hits=sum(r.significant and r.delta>0 for r in records),negative_hits=sum(r.significant and r.delta<0 for r in records),charge_handling='Pooled by sequence and residue range, following reference plot_woods.py')
(OUT/'method.json').write_text(json.dumps(metadata,indent=2))
print(json.dumps(metadata,indent=2))
