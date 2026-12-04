import argparse,json,re
from pathlib import Path
import networkx as nx
import numpy as np
from makise_bio import AssociationNetwork,AssociationProfiles,PropagationSearch

from analysis.paths import output_dir

def canonical(x):return re.sub(r'-\d+$','',x)
def main():
 p=argparse.ArgumentParser();p.add_argument('--depths',nargs='+',type=int,default=[3,4,5]);p.add_argument('--seconds',type=float,default=5);p.add_argument('--canonical',action='store_true');p.add_argument('--root',type=Path,default=output_dir('association')/'imex_results');a=p.parse_args();root=a.root;profiles=list(map(json.loads,(root/'profiles.jsonl').open()));original={x['id']:x for x in profiles};g=nx.read_edgelist(root/'reference_edges.tsv');names=json.loads((root/'symbols.json').read_text());out=root/('canonical' if a.canonical else 'isoform');out.mkdir(exist_ok=True)
 if a.canonical:
  g=nx.relabel_nodes(g,{x:canonical(x) for x in g});new=[]
  for x in profiles:
   effects={}
   for q,v in x['readout'].items():effects.setdefault(canonical(q),set()).add(v)
   y=x|{'protein':canonical(x['protein']),'readout':{q:next(iter(v)) for q,v in effects.items() if len(v)==1 and q!=canonical(x['protein'])}}
   if y['readout']:new.append(y)
  profiles=new
 net=AssociationNetwork(AssociationProfiles(profiles),g);print('graph',len(net.G),net.G.number_of_edges(),len(net.H),net.H.number_of_edges(),flush=True)
 for label,sources,targets in [('selectivity',['P05067','P10636'],['P49841']),('dual',['P49768'],['P49841','P27361'])]:
  s=PropagationSearch(net,sources,targets,depths=a.depths);print(label,s.compilation,flush=True);rows=[]
  for j,ids in enumerate(s.witnesses):
   v=s.V[j].reshape(-1,s.K);active=s.base.reshape(-1,s.K)>0;low=[float(v[active[:,k],k].min()) if active[:,k].any() else None for k in range(s.K)];high=[float(v[active[:,k],k].max()) if active[:,k].any() else None for k in range(s.K)];rows.append(dict(group=j,ids=ids,min=low,max=high,contexts=v.tolist()))
  (out/(label+'_classes.json')).write_text(json.dumps(rows));r=s.search(list(range(s.K)),budget=3,cap=.1,seconds=a.seconds);r['profiles']=[original[i] for i in r.get('ids',[])];r['verification']=s.verify(r['ids']) if 'ids' in r else None;print(label,'search',r['value'],r.get('greedy'),[(names.get(x['protein'],x['protein']),x['variant']) for x in r['profiles']],flush=True);(out/(label+'_search.json')).write_text(json.dumps(r,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x),indent=2))
  checks=[]
  for k in range(2):
   rr=sorted([r for r in rows if None not in r['min']+r['max']],key=lambda r:r['min'][k]-r['max'][1-k],reverse=True)
   for i,r in enumerate(rr):
    if i<3 or any((original[j]['protein'],original[j]['variant']) in [('P31751','S474A;T309A'),('Q5S007','R1441G'),('P05067-4','Y682G')] for j in r['ids']):
     print(k,i+1,r['min'],r['max'],[(names.get(original[j]['protein'],original[j]['protein']),original[j]['variant']) for j in r['ids']][:6],flush=True)
     v=s.verify([r['ids'][0]]);assert np.allclose(v,np.array(r['contexts']).ravel(),atol=1e-10)
     checks.append(dict(channel=k,rank=i+1,**r,profiles=[original[j] for j in r['ids']],verified=v.tolist()))
  (out/(label+'_rank_checks.json')).write_text(json.dumps(checks,indent=2))
  if label=='dual':
   variants=[('O15169','L392P','11738041'),('Q14160','K1399A;R1400A','20622900'),('P05067-4','Y682G','28197073')]
   ids=[next(j for j,x in original.items() if (x['protein'],x['variant'],x['study'])==k) for k in variants]
   vv=s.verify(ids);score=float(vv[s.base>0].min());print('AXIN1–SCRIB–APP',score,vv,flush=True)
   (out/'axin1_scrib_app.json').write_text(json.dumps(dict(ids=ids,profiles=[original[j] for j in ids],score=score,verification=vv.tolist()),indent=2))
if __name__=='__main__':main()
