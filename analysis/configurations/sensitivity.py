import json,collections,itertools,sys
from pathlib import Path
from analysis.paths import output_dir
from analysis.profile_keys import profile_id, APP_SWEDISH, SNCA_A30P, SNCA_E46K, TARDBP_M337V
from scipy.stats import fisher_exact
from makise_bio import FibreSearch
OUT=output_dir('configurations')
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else output_dir('association')/'imex_results'
P={r['id']:r for r in map(json.loads,(ROOT/'profiles.jsonl').open())}; studies=collections.defaultdict(list)
for r in P.values():
 if len(r['readout'])>=5:studies[r['study']].append(r)
rows=[]
for s,ps in studies.items():
 for a,b in itertools.combinations(ps,2):
  if a['protein']==b['protein']:continue
  q=sorted(a['readout'].keys() & b['readout'].keys());
  if len(q)<5:continue
  n=collections.Counter((int(a['readout'][k] in ('loss','down')),int(b['readout'][k] in ('loss','down'))) for k in q)
  _,pv=fisher_exact([[n[1,1],n[1,0]],[n[0,1],n[0,0]]],alternative='greater');rows.append({'ids':[a['id'],b['id']],'shared':len(q),'p':float(pv)})
app_snca = [profile_id(P, *k) for k in (APP_SWEDISH, SNCA_E46K)]
result=[]
for min_common in (5,8,10,12,15,20,23):
 subset=sorted((dict(r) for r in rows if r['shared']>=min_common),key=lambda r:r['p']); q=1
 for j in range(len(subset)-1,-1,-1):
  q=min(q,subset[j]['p']*len(subset)/(j+1));subset[j]['q']=q
 matched_profile=next((r for r in subset if set(r['ids'])==set(app_snca)),None)
 result.append({'min_common':min_common,'pairs':len(subset),'APP_SNCA':matched_profile})
print(json.dumps(result,indent=2));(OUT/'sensitivity.json').write_text(json.dumps(result,indent=2))
ids=[profile_id(P, *k) for k in (APP_SWEDISH, SNCA_A30P, SNCA_E46K, TARDBP_M337V)]; partners=sorted(set.intersection(*(set(P[i]['readout']) for i in ids))); f=FibreSearch([{str(i):P[i]['readout'][p] for i in ids} for p in partners]); shared=[partners[j] for j in f.fibre({str(i):'loss' for i in ids})]
(OUT/'app_snca_tardbp.json').write_text(json.dumps({'profiles':[P[i] for i in ids],'jointly_observed':partners,'joint_loss':shared},indent=2))
