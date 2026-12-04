import json,collections,sys,itertools
from pathlib import Path
from analysis.paths import output_dir
from analysis.profile_keys import profile_id, APP_SWEDISH, SNCA_A30P, SNCA_E46K
from makise_bio import FibreSearch
from scipy.stats import fisher_exact,false_discovery_control,hypergeom
import numpy as np
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else output_dir('association')/'imex_results'; OUT=output_dir('convergence')
P={r['id']:r for r in map(json.loads,(ROOT/'profiles.jsonl').open())}; names=json.loads((ROOT/'symbols.json').read_text());names.update({'Q16740':'CLPP','Q16143':'SNCB','Q16352':'INA'})
core={'O43236','P99999','Q02156','Q16143','Q16352','Q16650','Q16740','Q92876'}
T={'P05067':'APP','P10636':'MAPT','P37840':'SNCA','Q13148':'TARDBP','P49768':'PSEN1','P49810':'PSEN2','P56817':'BACE1','P49841':'GSK3B','Q14457':'BECN1','P27361':'MAPK3','P78352':'DLG4','Q13492':'PICALM'}
# Preserve canonical identity without merging conflicting measured effects.
states=[]
for p in P.values():
 d=collections.defaultdict(set)
 for k,v in p['readout'].items():
  if k.split('-')[0] in T:d[k.split('-')[0]].add(v)
 states.append({k:next(iter(v)) for k,v in d.items() if len(v)==1})
fs=FibreSearch(states);ids=list(P); out=[]
for a,b in itertools.combinations(T,2):
 for x,y in itertools.product(('loss','down','gain','up'),repeat=2):
  for i in fs.fibre({a:x,b:y}):
   p=P[ids[i]]
   if p['protein'].split('-')[0] not in T:out.append({'id':p['id'],'study':p['study'],'protein':names.get(p['protein'],p['protein']),'variant':p['variant'],'effects':{T[a]:x,T[b]:y}})
(OUT/'multitarget_profiles.json').write_text(json.dumps(out,indent=2));print('multitarget',out)
# Annotated two-edge paths, excluding Haenig et al. (2020).
A=collections.defaultdict(set); E=collections.defaultdict(list)
for r in map(json.loads,(ROOT/'annotations.jsonl').open()):
 if r['study']=='32814053':continue
 u,v=[r[k].split('-')[0] for k in ('protein','partner')];A[u].add(v);A[v].add(u);E[tuple(sorted((u,v)))].append(r)
paths=[]
for a,b in itertools.product(sorted(core),T):
 for m in sorted(A[a]&A[b]):
  if m in (a,b):continue
  e1=E[tuple(sorted((a,m)))];e2=E[tuple(sorted((m,b)))];
  if any(x['study']!=y['study'] for x,y in itertools.product(e1,e2)):
   paths.append({'path':[a,m,b],'symbols':[names.get(a,a),names.get(m,m),T[b]],'evidence':[e1,e2]})
(OUT/'independent_paths.json').write_text(json.dumps(paths,indent=2));print('paths',len(paths),[p['symbols'] for p in paths]);
# Conventional two-sided family-wide test.
r=json.loads((OUT/'order_2.json').read_text()); pv=[]
for z in r:
 k=z['k'];m1,m2=z['m'];n=z['n'];pv.append(fisher_exact([[k,m1-k],[m2-k,n-m1-m2+k]]).pvalue)
q=false_discovery_control(pv);allrows=[]
app_snca = [profile_id(P, *k) for k in (APP_SWEDISH, SNCA_E46K)]
for order in (2,3,4):allrows.extend(json.loads((OUT/f'order_{order}.json').read_text()))
qq=false_discovery_control([x['p'] for x in allrows]); pair=next(i for i,x in enumerate(r) if x['ids']==app_snca); j=next(i for i,x in enumerate(allrows) if x['ids']==app_snca);print('two-sided',pv[pair],q[pair],'joint',qq[j]);
a,b,c=[P[i]['readout'] for i in [profile_id(P, *k) for k in (APP_SWEDISH, SNCA_A30P, SNCA_E46K)]]; joint=set(a)&set(b)&set(c); both={k for k in joint if b[k]==c[k]=='loss'}; la={k for k in joint if a[k]=='loss'}
(OUT/'convergence_statistics.json').write_text(json.dumps({'two_sided_pair_p':float(pv[pair]),'two_sided_pair_q':float(q[pair]),'all_orders_q':float(qq[j]),'consensus_SNCA':{'n':len(joint),'APP_loss':len(la),'SNCA_both_loss':len(both),'shared_loss':len(la&both),'p':float(hypergeom.sf(len(la&both)-1,len(joint),len(both),len(la))) }},indent=2))
