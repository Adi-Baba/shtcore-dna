"""Compare the fresh results to the archive. Run from shtdna-core."""
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean,median

work = Path('target/tmp/verification')
root = Path('results')
out = root/'source-verification'
data = Path('../PDB/dataset/hard_dataset')
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f))
def index(rows):
    r = {x['entry']:x for x in rows}
    assert len(r)==len(rows)
    return r
def stats(x):
    return dict(n=len(x),mean=mean(x),median=median(x),minimum=min(x),maximum=max(x))
def delta(r,s,u,v):
    d=[abs(float(r[i][u])-float(s[i][v])) for i in r]
    return dict(**stats(d),gt_quarter=sum(x>0.25 for x in d),gt_half=sum(x>0.5 for x in d),
                gt_one=sum(x>1.0 for x in d))
ids = {p.stem for p in (data/'structures').glob('*.cif')}
summary = dict(input_files=len(ids),metadata={})
for p in sorted(data.glob('*metadata.json')):
    known = set(json.loads(p.read_text()))
    summary['metadata'][p.name] = dict(entries=len(known),missing=sorted(known-ids))
profiles = read(out/'curated.csv')
prior = index([r for r in read(root/'hard-apex-geometric.csv') if r['status']=='ok'])
grids = {}
for n,d in [('32','0.5'),('64','0.5'),('128','0.5'),('32','0.25')]:
    key = n+'_'+d
    rows = index([r for r in profiles if r['slices']==n and r['cell_A']==d])
    assert rows.keys()==prior.keys()
    grids[key] = rows
    valid = [r for r in rows.values() if r['unmasked_pair_winding_if_all_k2']]
    summary[key] = dict(complete=sum(r['kept']==n for r in rows.values()),
        multipass=sum(int(r['max_k'])>=3 for r in rows.values()),all_k2=len(valid),
        literal_proxy_difference=stats([abs(float(r['axis_winding'])-float(r['unmasked_pair_winding_if_all_k2'])) for r in valid]),
        **{c:stats([float(r[c]) for r in rows.values()]) for c in ('raw_twist','centered_twist','axis_winding','nodes')})
ref = grids['32_0.5']
summary['vs_archived_geometry'] = dict(
    chain_differences=sum(r['chain_a']+'|'+r['chain_b']!=prior[i]['chains'] for i,r in ref.items()),
    max_k_differences=sum(r['max_k']!=prior[i]['max_k'] for i,r in ref.items()),
    mean_k_differences=sum(abs(float(r['mean_k'])-float(prior[i]['mean_k']))>1e-8 for i,r in ref.items()),
    valid_slices_differences=sum(r['kept']!=prior[i]['slices'] for i,r in ref.items()))
summary['abs_centered_minus_raw'] = delta(ref,ref,'centered_twist','raw_twist')
summary['vs_32_0.5'] = {}
for key,other in list(grids.items())[1:]:
    summary['vs_32_0.5'][key]=dict(
        **{c:delta(ref,other,c,c) for c in ('raw_twist','centered_twist','axis_winding')},
        max_k_changes=sum(ref[i]['max_k']!=other[i]['max_k'] for i in ref),
        multipass_changes=sum((int(ref[i]['max_k'])>2)!=(int(other[i]['max_k'])>2) for i in ref))
summary['64_to_128']=delta(grids['64_0.5'],grids['128_0.5'],'centered_twist','centered_twist')
summary['full_height_32_128']=delta(*[{i:r for i,r in grids[key].items()
    if all(grids[k][i]['kept']==grids[k][i]['slices'] for k in ['32_0.5','128_0.5'])}
    for key in ['32_0.5','128_0.5']],'centered_twist','centered_twist')
print(json.dumps(summary,indent=2))
(out/'geometry.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')

pairs = [(out/'shape-primitives.csv',root/'incremental-validity/shape-primitives.csv')]
pairs += [(out/p.name,p) for p in sorted((root/'kink-lineage').glob('cohort*.csv'))]
pairs += [(p,root/p.name) for p in sorted((work/'results').glob('*.csv'))]
pairs += [(p,root/'hard-apex-sequence'/p.name) for p in sorted((work/'rebuilt').glob('*.csv'))]
pairs += [(out/f'hard-apex-{c}.csv',root/f'hard-apex-{c}.csv') for c in ['geometric','bootstrap']]
with (out/'comparisons.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['rerun','archive','comparison','rerun_sha256','archive_sha256','stock_wrapped_identical'])
    for a,b in pairs:
        stock = work/'stock/results'/a.name
        ha,hb=sha(a),sha(b) if b.exists() else ''
        status = 'identical' if ha==hb else 'different' if hb else 'no archive'
        w.writerow([a,b,status,ha,hb,sha(stock)==ha if stock.is_file() else ''])
        if ha!=hb: print(status,a)
