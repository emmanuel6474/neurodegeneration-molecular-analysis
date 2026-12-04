import json,collections,itertools,sys
from pathlib import Path
from analysis.paths import output_dir
from scipy.stats import fisher_exact
from makise_bio import FibreSearch, sparse_distance
OUT=output_dir('configurations')
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else output_dir('association')/'imex_results'
P=list(map(json.loads,(ROOT/'profiles.jsonl').open())); studies=collections.defaultdict(list)
for r in P:
 if len(r['readout'])>=10:studies[r['study']].append(r)
rows=[]; checked=0
for s,ps in studies.items():
 for a,b in itertools.combinations(ps,2):
  if a['protein']==b['protein']:continue
  q=sorted(a['readout'].keys() & b['readout'].keys());
  if len(q)<10:continue
  checked+=1
  # Rows are partner identities, columns are two independently perturbed focal proteins.
  readouts=[{'a':int(a['readout'][k] in ('loss','down')),'b':int(b['readout'][k] in ('loss','down'))} for k in q]
  fibres=FibreSearch(readouts); parts={f'{i}{j}':[q[k] for k in fibres.fibre({'a':i,'b':j})] for i,j in itertools.product((0,1),repeat=2)}
  n={k:len(v) for k,v in parts.items()};od,p=fisher_exact([[n['11'],n['10']],[n['01'],n['00']]],alternative='greater')
  rows.append({'study':s,'ids':[a['id'],b['id']],'shared':len(q),'counts':n,'fibres':parts,'p':float(p),'odds':None if not __import__('math').isfinite(od) else float(od)})
rows.sort(key=lambda x:x['p']); q=1
for j in range(len(rows)-1,-1,-1):
 q=min(q,rows[j]['p']*len(rows)/(j+1));rows[j]['q']=q
with (OUT/'convergence.jsonl').open('w') as f:
 for r in rows:f.write(json.dumps(r)+'\n')
print('pairs',checked,'q<0.05',sum(r['q']<.05 for r in rows),'study count',len(set(r['study'] for r in rows)))
