import json,itertools,collections,math,sys
from pathlib import Path
from analysis.paths import output_dir
from analysis.profile_keys import profile_id, APP_SWEDISH, SNCA_E46K
import numpy as np
from scipy.stats import fisher_exact,hypergeom,false_discovery_control
from scipy.stats.contingency import odds_ratio
from makise_bio import FibreSearch
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else output_dir('association')/'imex_results'; OUT=output_dir('convergence')
P={r['id']:r for r in map(json.loads,(ROOT/'profiles.jsonl').open())}; names=json.loads((ROOT/'symbols.json').read_text());names.update({'Q16740':'CLPP','Q16143':'SNCB','Q16352':'INA'})
loss={'loss','down'}; studies=collections.defaultdict(list)
for p in P.values():
 if len(p['readout'])>=10:studies[p['study']].append(p)
def common_null(n,m,k):
 d=np.zeros(n+1);d[m[0]]=1
 for a in m[1:]:
  e=np.zeros(n+1)
  for i in np.flatnonzero(d):
   z=np.arange(min(i,a)+1);e[z]+=d[i]*hypergeom.pmf(z,n,i,a)
  d=e
 return min(1.,float(d[k:].sum()))
def scan(order):
 rows=[]
 for study,ps in studies.items():
  if len({p['protein'].split('-')[0] for p in ps})<order:continue
  for pp in itertools.combinations(ps,order):
   if len({p['protein'].split('-')[0] for p in pp})!=order:continue
   rr=[p['readout'] for p in pp]; q=sorted(set.intersection(*(set(r) for r in rr)));n=len(q)
   if n<10:continue
   states=[{i:int(r[k] in loss) for i,r in enumerate(rr)} for k in q]
   fs=FibreSearch(states); shared=[q[i] for i in fs.fibre(dict.fromkeys(range(order),1))];m=[sum(s[i] for s in states) for i in range(order)]
   p=common_null(n,m,len(shared)) if order>2 else float(hypergeom.sf(len(shared)-1,n,*m))
   rows.append({'study':study,'ids':[p['id'] for p in pp],'proteins':[names.get(p['protein'],p['protein']) for p in pp],'variants':[p['variant'] for p in pp],'n':n,'m':m,'shared_loss':shared,'k':len(shared),'expected':float(n*math.prod(x/n for x in m)),'p':p})
 if rows:
  for r,q in zip(rows,false_discovery_control([x['p'] for x in rows])):r['q']=float(q)
 rows.sort(key=lambda r:r['p']);return rows
for order in [2,3,4]:
 rows=scan(order);print(order,len(rows),sum(x['q']<.05 for x in rows),rows[:3],flush=True);(OUT/f'order_{order}.json').write_text(json.dumps(rows,indent=2))
a,b=[P[i]['readout'] for i in [profile_id(P, *k) for k in (APP_SWEDISH, SNCA_E46K)]]; q=sorted(a.keys()&b.keys())
def table(keys):return [[sum(a[k] in loss and b[k] in loss for k in keys),sum(a[k] in loss and b[k] not in loss for k in keys)],[sum(a[k] not in loss and b[k] in loss for k in keys),sum(a[k] not in loss and b[k] not in loss for k in keys)]]
t=table(q);ci=odds_ratio(t).confidence_interval(); result={'table':t,'p_one_sided':fisher_exact(t,alternative='greater').pvalue,'p_two_sided':fisher_exact(t).pvalue,'conditional_OR_CI':[float(ci.low),float(ci.high) if np.isfinite(ci.high) else None], 'conditional_OR_upper_unbounded':bool(np.isinf(ci.high)),'leave_one_out':{k:fisher_exact(table([x for x in q if x!=k]),alternative='greater').pvalue for k in q}}
def canon(r):
 d=collections.defaultdict(set)
 for k,v in r.items():d[k.split('-')[0]].add(v)
 return {k:next(iter(v)) for k,v in d.items() if len(v)==1}
a,b=map(canon,(a,b));q=sorted(a.keys()&b.keys());result['canonical_table']=table(q);result['canonical_p']=fisher_exact(table(q),alternative='greater').pvalue
(OUT/'pair_statistics.json').write_text(json.dumps(result,indent=2));print(result,flush=True)
core={'O43236','P99999','Q02156','Q16143','Q16352','Q16650','Q16740','Q92876'}; focal={'P05067','P37840','Q13148','P10636'}; rows=[]
for p in P.values():
 u=p['protein'].split('-')[0]
 for k,v in p['readout'].items():
  w=k.split('-')[0]
  if (u in core and w in focal) or (u in focal and w in core) or (u in core and w in core):rows.append(dict(id=p['id'],study=p['study'],protein=u,variant=p['variant'],partner=w,effect=v))
(OUT/'direct_profiles.json').write_text(json.dumps(rows,indent=2));print('direct',len(rows),collections.Counter(x['study'] for x in rows),flush=True)
