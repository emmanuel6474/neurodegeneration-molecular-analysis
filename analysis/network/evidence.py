import csv,json,sys
from pathlib import Path
from analysis.network.screen import ROOT,OUT
from analysis.profile_keys import profile_id
csv.field_size_limit(100_000_000)
profiles={r['id']:r for r in map(json.loads,(ROOT/'profiles.jsonl').open())}
variants=[('P00395', 'V83I', '29610859'), ('P54252-1', 'C14A', '28445460'), ('Q01484', 'T3093I', '38605029'), ('Q96CV9', 'K193R', '25026213'), ('P49810', 'R275A', '11001931'), ('P05060', 'E379D', '22582013'), ('O00213', 'R451A', '21968187'), ('P05067', 'K670N;M671L', '32814053')]
ids={profile_id(profiles, *k) for k in variants}
features=set()
for r in map(json.loads,(ROOT/'evidence.jsonl').open()):
 if r['id'] in ids:features.update(f for o in r['observations'] for f in o['features'])
edges=[('P49768','Q9UMX0'),('Q9UMX0','P54252-1'),('P54252-1','Q14457'),('P10636','Q13526'),('Q13526','Q01484'),('Q01484','Q13492'),('P10636','O15195-2'),('O15195-2','Q96CV9'),('P05067','Q13501'),('Q96CV9','Q13501'),('P00395','P78352'),('P05067','P00395'),('P05067','P49810'),('P49810','Q14192'),('Q14192','Q13492')]
root=Path(sys.argv[1])
for name in ['mutations','bindings_regions','ptms']:
 with (root/(name+'.tsv')).open(encoding='utf-8-sig',errors='replace') as f, (OUT/(name+'_evidence.tsv')).open('w', encoding='utf-8', newline='') as out:
  reader=csv.DictReader(f,delimiter='\t',quoting=csv.QUOTE_NONE); w=csv.DictWriter(out,fieldnames=reader.fieldnames,delimiter='\t',extrasaction='ignore');w.writeheader()
  for r in reader:
   if None in r or not r.get('Interaction participants'):continue
   p=r['Affected molecule identifier'].removeprefix('uniprotkb:'); participants=r['Interaction participants'];
   if r['# Feature AC'] in features or any(p in (a,b) and ('uniprotkb:'+(b if p==a else a)+'(') in participants for a,b in edges):
    w.writerow(r)
