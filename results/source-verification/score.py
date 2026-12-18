"""Paired, exploratory orientation sensitivity. Run from shtdna-core after the audit."""
import csv
import json
import math
from pathlib import Path
import random
from statistics import median
import sys

sys.path.insert(0, 'scripts')
import incremental_validity_analysis as iv
import kink_lineage_analysis as k

out = Path('results/source-verification')
work = Path('target/tmp/verification')
summary = {}
seed = 20261204
cols = ('entry_id protein_complexed paired_residues len_a len_b direct_mean_A '
        'reversed_mean_A reversed kink_present kink_residue prominence mean_curvature '
        'max_curvature median_curvature curvature_sd primitive_prominence torsion_abs_mean '
        'bend_direction_coherence').split()
direction = {}
locations = {}
with (work/'fresh-diag.csv').open() as f:
    for tag, *values in csv.reader(f):
        if tag == 'S':
            assert values[0] not in direction
            direction[values[0]] = dict(zip(cols,values,strict=True))
        else:
            assert tag == 'E' and len(values) == 3
            key = tuple(values[:2])
            assert key not in locations
            locations[key] = values[2]

def save(name, rows):
    with (out/name).open('w',newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

original = {r['entry_id']:r for r in k.read_csv(out/'cohort-structures.csv') if r['status']=='ok'}
events = k.read_csv(out/'cohort-events.csv')
assert direction.keys()==original.keys()
assert locations.keys()=={(r['entry_id'],r['node_id']) for r in events}
save('direction.csv', [direction[i] for i in sorted(direction)])
new_events = []
for e in events:
    i = e['entry_id']
    loc = locations[i,e['node_id']]
    peak = direction[i]['kink_residue']
    distance = abs(int(peak)-int(loc))
    new_events.append(dict(e,event_residue=loc,kink_residue=peak,distance_residues=str(distance),
                           near_kink=str(distance<=k.NEAR_RESIDUES).lower()))
save('oriented-events.csv', new_events)
equal = {i for i,d in direction.items() if d['len_a']==d['len_b']}
def describe(ids):
    raw = [float(direction[i]['direct_mean_A']) for i in ids]
    best = [min(float(direction[i][key]) for key in ['direct_mean_A','reversed_mean_A']) for i in ids]
    def calls(table):
        return {i for i in ids if k.truth(table[i]['kink_present'])}
    a,b = calls(original),calls(direction)
    return dict(n=len(ids),reversals=sum(k.truth(direction[i]['reversed']) for i in ids),
                median_direct_A=median(raw),median_selected_A=median(best),
                old_kinks=len(a),new_kinks=len(b),lost=len(a-b),gained=len(b-a),flips=len(a^b))
summary['direction'] = dict(all=describe(sorted(direction)),equal_length=describe(sorted(equal)))
def eligible(table):
    return {i for i,r in table.items() if k.validation_split(i)=='validation'
            and k.truth(r['protein_complexed']) and k.truth(r['kink_present'])}
old_ids = eligible(original)
new_ids = eligible(direction)
def block(ev,ids):
    # The primary null uses interior_residues (unchanged), never the slice limits.
    return k.effect_block(original,ev,ids,random.Random(seed))
summary['kink'] = dict(indexed=block(events,old_ids),selected=block(new_events,new_ids),
                       common_indexed=block(events,old_ids & new_ids),
                       common_selected=block(new_events,old_ids & new_ids))
def outside(e,correct):
    r = original[e['entry_id']]
    last = int(r['paired_residues'])-1
    lo,hi = ((math.floor(.1*last),math.ceil(.9*last)) if correct else
             (int(r['interior_start']),int(r['interior_end'])))
    return not lo<=int(e['event_residue'])<=hi
summary['bounds'] = dict(events=len(events),outside_slice_indices=sum(outside(e,False) for e in events),
                         outside_residue_indices=sum(outside(e,True) for e in events))
print(json.dumps(summary,indent=2),flush=True)

old = [r for r in iv.read_csv(out/'shape-primitives.csv') if r['status']=='ok'
       and iv.in_window(r) and iv.finite_row(iv.feature_row(r))]
new = []
for r in old:
    d = direction[r['entry_id']]
    assert all(d[c]==r[c] for c in ['entry_id','paired_residues','protein_complexed'])
    changes = {c:d[c] for c in cols[-7:] if c!='primitive_prominence'}
    updated = dict(r,**changes,prominence=d['primitive_prominence'])
    assert iv.finite_row(iv.feature_row(updated))
    if not k.truth(d['reversed']):
        assert updated==r
    new.append(updated)
save('oriented-in-window.csv',new)

def model(rows,bootstrap,store_scores=None):
    train,valid = [[r for r in rows if iv.validation_split(r['entry_id'])==s]
                   for s in ['discovery','validation']]
    x,y = [[iv.feature_row(r) for r in part] for part in (train,valid)]
    a,b = [[int(iv.truth(r['protein_complexed'])) for r in part] for part in (train,valid)]
    base,full = [iv.fit_and_score(x,a,y,b,c) for c in [iv.BASELINE, iv.BASELINE+iv.CANDIDATE]]
    if store_scores is not None:
        store_scores.append((b,base['scores'],full['scores']))
    result = dict(discovery=len(a),validation=len(b),complexed=sum(b),free=len(b)-sum(b),
                  baseline=base['auc'],expanded=full['auc'],gain=full['auc']-base['auc'],
                  delta_brier=full['brier']-base['brier'],delta_log_loss=full['log_loss']-base['log_loss'])
    if bootstrap:
        result['paired_ci'] = iv.bootstrap_delta(b,base['scores'],full['scores'],random.Random(seed))
    return result

summary['model'] = {}
predictions = []
for name,rows in [('indexed',old),('selected',new)]:
    summary['model'][name] = model(rows,True,predictions)
    summary['model']['equal_'+name] = model([r for r in rows if r['entry_id'] in equal],False)
assert predictions[0][0]==predictions[1][0]
labels=predictions[0][0]
rng=random.Random(seed)
changes=[]
for _ in range(iv.BOOTSTRAP_REPS):
    indices=[rng.randrange(len(labels)) for _ in labels]
    y=[labels[i] for i in indices]
    if sum(y) in (0,len(y)):
        continue
    gains=[iv.auc(y,[full[i] for i in indices])-iv.auc(y,[base[i] for i in indices])
           for _,base,full in predictions]
    changes.append(gains[1]-gains[0])
summary['change_in_gain']=dict(estimate=summary['model']['selected']['gain']-summary['model']['indexed']['gain'],
    reps=len(changes),low=iv.percentile(changes,0.025),high=iv.percentile(changes,0.975))
summary['direction']['in_window'] = describe([r['entry_id'] for r in old])
controls = {r['entry_id']:r for r in k.read_csv(out/'controls.csv')}
assert controls.keys()=={r['entry_id'] for r in old}
assert all(c['length']==direction[i]['paired_residues'] for i,c in controls.items())
canonical = {i for i,c in controls.items() if c['comparison']=='canonical'}
perfect = {i for i in canonical if controls[i]['reverse_matches']==controls[i]['length']
           and controls[i]['forward_matches']!=controls[i]['length']
           and not k.truth(controls[i]['numbering_jump'])}
summary['direction']['perfect_reverse_only_consecutive'] = describe(sorted(perfect))
summary['canonical_equal'] = len(canonical)
groups = {c['group'] for i,c in controls.items() if iv.validation_split(i)=='discovery'}
novel = {i for i,c in controls.items() if iv.validation_split(i)=='validation' and c['group'] not in groups}
summary['duplicate_pairs'] = dict(groups=len(set(c['group'] for c in controls.values())),
    validation_seen=summary['model']['indexed']['validation']-len(novel),validation_unseen=len(novel))
for name,rows in [('indexed',old),('selected',new)]:
    summary['model']['unseen_'+name] = model([r for r in rows if r['entry_id'] in novel
                        or iv.validation_split(r['entry_id'])=='discovery'],False)
print(json.dumps(summary['model'],indent=2))
(out/'sensitivity.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
