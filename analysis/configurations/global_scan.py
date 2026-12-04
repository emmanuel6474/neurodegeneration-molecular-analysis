import json,collections,sys
from pathlib import Path
from analysis.paths import output_dir
import networkx as nx
from makise_bio import AssociationProfiles, AssociationNetwork, Biology
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else output_dir('association')/'imex_results'
OUT=output_dir('configurations')
p=[json.loads(l) for l in (ROOT/'profiles.jsonl').open()];g=nx.read_edgelist(ROOT/'reference_edges.tsv'); P=AssociationProfiles(p); N=AssociationNetwork(P,g)
counts=collections.Counter()
with (OUT/'configurations.jsonl').open('w') as f:
 for r in P.scan(depth=max(len(group).bit_length() for group in P.groups().values())):
  counts[r['kind'],len(r.get('axes',[]))]+=1; f.write(json.dumps(r)+'\n')
print('configurations',counts,flush=True)
structure=N.structural_scan(OUT); print('structure',structure,flush=True)
annotations=[];seen=set()
for l in (ROOT/'annotations.jsonl').open():
 r=json.loads(l); key=(r['feature'],r['protein'],r['partner'],r['study'],r['lo'],r['hi'],r['kind'])
 if key in seen:continue
 seen.add(key)
 if r['lo']<1 or r['hi']<r['lo']:continue
 r['feature']=r['feature']+'@'+str(len(annotations)); annotations.append(r)
valid_profiles=[r for r in p if len({int(e[1:-1]) for e in r['edits']})==len(r['edits']) and all(e[0]!=e[-1] for e in r['edits'])]
print('index start',len(valid_profiles),len(annotations),flush=True)
with Biology.from_profiles(AssociationProfiles(valid_profiles),N.H,annotations) as bio:
 print('index',bio.statistics,flush=True)
 rows=bio.search(limit=None)
 with (OUT/'strategies.jsonl').open('w') as f:
  for r in rows:f.write(json.dumps(r)+'\n')
 fibres=bio.compress(rows); (OUT/'strategy_fibres.json').write_text(json.dumps(fibres));print('fibres',len(fibres),'witnesses',len(rows),flush=True)
 (OUT/'summary.json').write_text(json.dumps({'configuration_counts':{f'{k}:{d}':v for (k,d),v in counts.items()},'structure':structure,'index':bio.statistics,'compressed_fibres':len(fibres)},indent=2))
