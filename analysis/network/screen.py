import json,sys,re
from pathlib import Path
import numpy as np,networkx as nx
from makise_bio import AssociationNetwork,AssociationProfiles,PropagationSearch
from analysis.paths import output_dir
ROOT=output_dir('association')/'imex_results'; OUT=output_dir('network')
S={'APP':'P05067','MAPT':'P10636','PSEN1':'P49768'}
T={'BACE1':'P56817','GSK3B':'P49841','CDK5':'Q00535','MAPK3':'P27361','FYN':'P06241','BECN1':'Q14457','SQSTM1':'Q13501','MTOR':'P42345','ULK1':'O75385','ATG5':'Q9H1Y0','DLG4':'P78352','GRIN2B':'Q13224','CAMK2A':'Q9UQM7','BIN1':'O00499','PICALM':'Q13492','TREM2':'Q9NZC2','APOE':'P02649'}
canon=lambda x:re.sub(r'-\d+$','',x)
def load(canonical=False):
 profiles=list(map(json.loads,(ROOT/'profiles.jsonl').open())); orig={p['id']:p for p in profiles}; g=nx.read_edgelist(ROOT/'reference_edges.tsv'); names=json.loads((ROOT/'symbols.json').read_text())
 if canonical:
  g=nx.relabel_nodes(g,{x:canon(x) for x in g}); g.remove_edges_from(list(nx.selfloop_edges(g))); pp=[]
  for p in profiles:
   d={}
   for q,v in p['readout'].items():d.setdefault(canon(q),set()).add(v)
   rd={q:next(iter(v)) for q,v in d.items() if len(v)==1 and q!=canon(p['protein'])}
   if rd:pp.append(p|{'protein':canon(p['protein']),'readout':rd})
  profiles=pp
 return AssociationNetwork(AssociationProfiles(profiles),g),orig,names

def main():
 mode=sys.argv[1]; net,orig,names=load(mode=='canonical'); dest=OUT/mode;dest.mkdir(exist_ok=True)
 for target,acc in T.items():
  print(mode,target,'start',flush=True)
  s=PropagationSearch(net,list(S.values()),[acc],depths=(3,4))
  active=s.base.reshape(-1,3)>0; vs=s.V.reshape(-1,len(s.contexts),3); low=np.min(np.where(active,vs,np.inf),axis=1); high=np.max(np.where(active,vs,-np.inf),axis=1);low[:,~active.any(0)]=0;high[:,~active.any(0)]=0
  rows=[{'ids':ids,'min':low[j].tolist(),'max':high[j].tolist(),'vector':s.V[j].tolist()} for j,ids in enumerate(s.witnesses)]
  results=[]
  for goals in [(0,1),(0,2),(1,2),(0,1,2)]:
   if not all(active[:,q].all() for q in goals):continue
   for budget in [2,3,4]:
    z=s.search(goals,budget=budget,cap=.15 if len(goals)<3 else 1,seconds=.25)
    if 'ids' in z:
     verified=s.verify(z['ids']);assert np.allclose(verified,z['vector'],atol=1e-10)
     z['profiles']=[orig[i] for i in z['ids']];z['budget']=budget;z['channel_indices']=goals;results.append(z)
  (dest/f'{target}.json').write_text(json.dumps({'target':target,'baseline':s.base.tolist(),'compile':s.compilation,'rows':rows,'search':results},indent=1));print(mode,target,s.compilation,'best',[(z['budget'],z['channel_indices'],round(z['value'],4)) for z in results if z['budget']==4],flush=True)
if __name__=='__main__':main()
