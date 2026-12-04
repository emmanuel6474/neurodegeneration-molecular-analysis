import csv,re,json,collections,itertools,argparse
from pathlib import Path
import networkx as nx
from makise_bio import AssociationProfiles,AssociationNetwork,PropagationSearch
from analysis.paths import output_dir
csv.field_size_limit(100_000_000)
MI={'2226':'same','0573':'loss','1128':'loss','1129':'loss','0119':'down','1133':'down','1130':'down','2227':'gain','0382':'up','1132':'up','1131':'up'}
PART=re.compile(r'\(uniprotkb:([^()\s]+)\(psi-mi:"MI:0326"\(protein\)\), taxid:(\d+)')
AA=set('ACDEFGHIKLMNPQRSTVWY')
def records(path):
 with path.open(encoding='utf-8-sig',errors='replace',newline='') as f:
  for r in csv.DictReader(f,delimiter='\t',quoting=csv.QUOTE_NONE):
   if None not in r and all(v is not None for v in r.values()):yield r

def load(root,out,feature_only=False):
 constructs={} if feature_only else json.loads((Path(__file__).parent/'constructs.json').read_text());G=nx.Graph();stats=collections.Counter();experiments=collections.defaultdict(list);names={};annotations=[]
 for name in ['bindings_regions','ptms','mutations']:
  for r in records(root/(name+'.tsv')):
   stats[name+'_rows']+=1;p=r['Affected molecule identifier'].removeprefix('uniprotkb:');parts=PART.findall(r['Interaction participants']);sym=re.search(r'uniprotkb:(.*?)\(gene name\)',r['Affected molecule symbol']);
   if sym:names[p]=sym.group(1)
   if len(parts)!=2 or len(re.findall(r'(?:^|\|)\(',r['Interaction participants']))!=2 or any(t!='9606' for _,t in parts) or p not in [q for q,_ in parts]:continue
   q=next((x for x,t in parts if x!=p),None)
   if not q:continue
   stats[name+'_binary']+=1;m=re.search(r'pubmed:(\d+)',r['PubMed ID']);st=m.group(1) if m else r['PubMed ID'];ab=re.fullmatch(r'(\d+)-(\d+)',r['Feature range(s)']);a,b=r['Original sequence'],r['Resulting sequence']
   if name!='mutations':
    G.add_edge(p,q)
    if ab:
     lo,hi=map(int,ab.groups());annotations.append(dict(kind='binding' if name=='bindings_regions' else 'ptm',protein=p,partner=q,lo=lo,hi=hi,study=st,feature=r['# Feature AC'],type=r['Feature type']))
    continue
   m=re.search(r'MI:(\d+)',r['Feature type']);effect=MI.get(m.group(1)) if m else None
   if not effect:continue
   ranges=r['Feature range(s)'].split(','); originals=a.split(','); replacements=b.split(','); ed=[]
   if not len(ranges)==len(originals)==len(replacements):continue
   for span,aa,bb in zip(ranges,originals,replacements):
    m=re.fullmatch(r'(\d+)-(\d+)',span)
    if not m:break
    lo,hi=map(int,m.groups())
    if hi-lo+1!=len(aa) or len(aa)!=len(bb) or not set(aa+bb)<=AA:break
    ed.extend(f'{x}{lo+i}{y}' for i,(x,y) in enumerate(zip(aa,bb)) if x!=y)
   else:
    if ed:experiments[p,q,st,tuple(sorted(constructs.get(r['# Feature AC'],ed)))].append((effect,r['# Feature AC'],r['Interaction AC']))
 groups=collections.defaultdict(lambda:collections.defaultdict(set));ev=collections.defaultdict(list)
 for (p,q,st,ed),obs in experiments.items():
  groups[p,st,ed][q].update(o[0] for o in obs)
  for effect,feature,ac in obs:ev[p,st,ed].append(dict(partner=q,interaction=ac,features=[feature],effect=effect))
 profiles=[];evidence=[]
 for (p,st,ed),qes in sorted(groups.items()):
  d={q:next(iter(e)) for q,e in qes.items() if len(e)==1};stats['ambiguous_partner_effects']+=sum(len(e)>1 for e in qes.values())
  if d:
   idx=len(profiles);profiles.append(dict(id=idx,protein=p,study=st,variant=';'.join(ed),edits=ed,readout=d));evidence.append(dict(id=idx,observations=ev[p,st,ed]))
 stats.update(profiles=len(profiles),reference_nodes=len(G),reference_edges=G.number_of_edges(),annotations=len(annotations));
 for name,data in [('profiles',profiles),('evidence',evidence),('annotations',annotations)]:
  with (out/(name+'.jsonl')).open('w') as f:
   for r in data:f.write(json.dumps(r)+'\n')
 (out/'symbols.json').write_text(json.dumps(names));(out/'counts.json').write_text(json.dumps(stats,indent=2));nx.write_edgelist(G,out/'reference_edges.tsv',delimiter='\t',data=False);return profiles,G,stats

def main():
 p=argparse.ArgumentParser();p.add_argument('data',type=Path);p.add_argument('--depths',nargs='+',type=int,default=[3,4,5]);p.add_argument('--seconds',type=float,default=5);p.add_argument('--feature-only',action='store_true');p.add_argument('--out',type=Path,default=output_dir('association')/'imex_results');a=p.parse_args();out=a.out;out.mkdir(exist_ok=True,parents=True)
 profiles,G,stats=load(a.data,out,a.feature_only);print(stats,flush=True);net=AssociationNetwork(AssociationProfiles(profiles),G);print('augmented',len(net.H),net.H.number_of_edges(),flush=True)
 print('cooperative',net.cooperative_scan(out),flush=True)
 for label,sources,targets in [('selectivity',['P05067','P10636'],['P49841']),('dual',['P49768'],['P49841','P27361'])]:
  s=PropagationSearch(net,sources,targets,depths=a.depths);print(label,s.compilation,flush=True);rows=[]
  for j,ids in enumerate(s.witnesses):
   v=s.V[j].reshape(-1,s.K);active=s.base.reshape(-1,s.K)>0;low=[float(v[active[:,k],k].min()) if active[:,k].any() else None for k in range(s.K)];high=[float(v[active[:,k],k].max()) if active[:,k].any() else None for k in range(s.K)];rows.append(dict(group=j,ids=ids,min=low,max=high,contexts=v.tolist()))
  (out/(label+'_classes.json')).write_text(json.dumps(rows));r=s.search(list(range(s.K)),budget=3,cap=.1,seconds=a.seconds);r['profiles']=[net.profiles[i] for i in r.get('ids',[])];r['verification']=s.verify(r['ids']).tolist() if 'ids' in r else None;print(label,r,flush=True);(out/(label+'_search.json')).write_text(json.dumps(r,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x),indent=2))
if __name__=='__main__':main()
