import csv,itertools,json
from pathlib import Path
import numpy as np
from makise_bio import CatalyticFlow, State, Action, Engine
from analysis.paths import output_dir
ROOT=output_dir("association")
DATA=Path(__file__).parent
labels=(('Ab49','Ab46','Ab43','Ab40'),('Ab48','Ab45','Ab42','Ab38'))
rows=list(csv.DictReader((DATA/'source_data.csv').open()))
def array(r,L): return np.array([float(r[k]) if r[k] else np.nan for k in L])
def valid(x): return np.isfinite(x).all() and (x>=0).all() and x.sum()>0
def prob(x):
 c=np.cumsum(x[::-1])[::-1];return np.divide(c[1:],c[:-1],out=np.zeros(3),where=c[:-1]>0)
def output(name,records):
 with (ROOT/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in records for k in r)));w.writeheader();w.writerows(records)
bounds=[]; rescue=[]; cases=[]; excluded=[]
for r in rows:
 if r['variant'].startswith('WT'):continue
 for w in rows:
  if w['study']!=r['study'] or not w['variant'].startswith('WT'):continue
  X=[array(r,L) for L in labels]; W=[array(w,L) for L in labels]; ident={k:r[k] for k in ('study','variant')}|{'reference':w['variant']}
  if all(map(valid,X+W)):
   flow=CatalyticFlow([(L,x.sum()) for L,x in zip(labels,X)])
   observed={L[i]:float(y[i]) for L,y,inds in zip(labels,W,[(3,),(2,3)]) for i in inds}
   for mode in ('unrestricted','increase_only'):
    eff={k:(float(p),1.) for L,x in zip(labels,X) for k,p in zip(L,prob(x))} if mode=='increase_only' else {}
    try:
     a=flow.bounds({k:1 for k in ('Ab49','Ab46','Ab43','Ab48','Ab45')},observed,eff)
     b=flow.bounds({k:1 for k in ('Ab49','Ab46','Ab48','Ab45')},observed,eff)
    except ValueError:
     excluded.append(ident|{'mode':mode,'reason':'infeasible'});continue
    wt=sum(y[:i].sum() for y,i in zip(W,[3,2])); expected=sum(x.sum() for x in X)-sum(observed.values());assert np.isclose(a.minimum,expected) and np.isclose(a.maximum,expected)
    bounds.append(ident|{'mode':mode,'hidden_min':a.minimum,'hidden_max':a.maximum,'wt_hidden':wt,'fold':a.minimum/wt,'ge45_min':b.minimum,'ge45_max':b.maximum,'input49_reduction':1-W[0].sum()/X[0].sum(),'input48_reduction':1-W[1].sum()/X[1].sum(),'total_input_reduction':1-sum(y.sum() for y in W)/sum(x.sum() for x in X)}|{f'witness_{k}':v for k,v in b.maximum_witness.items()})
  else:excluded.append(ident|{'mode':'both','reason':'negative or missing concentration'})
  if w['variant']=='WT-H':continue
  for L,x,y in zip(labels,X,W):
   if not valid(x) or not valid(y) or (r['study']=='10.1016/j.jbc.2021.100281' and r['variant']=='V46G' and L[0]=='Ab49'):continue
   flow=CatalyticFlow([(L,x.sum())]);p=prob(x);t=np.maximum(p,prob(y))
   def evaluate(mask,target=t):return np.array(list(flow.forward(dict(zip(L,np.where([(mask>>i)&1 for i in range(3)],target,p)))).values()))
   yy=evaluate(7); early=evaluate(3);late=evaluate(4)
   threshold=1-x[2]/(x.sum()*t[0]*t[1]);rescue.append(ident|{'branch':L[0],'baseline_penultimate':x[2],'early_penultimate':early[2],'full_penultimate':yy[2],'late_penultimate':late[2],'fold_full':yy[2]/x[2] if x[2] else None,'terminal_min':threshold}|{f'full_{k}':v for k,v in zip(L,yy)})
   cases.append((ident,L,x,p,t))
output('biomarker_bounds.csv',bounds);output('excluded.csv',excluded);output('catalytic_rescue.csv',rescue)
plans=[]
for cap in (0.,.9,.95,.975):
 states={};moves={}; vals={}
 for j,(_,L,x,p,t) in enumerate(cases):
  target=t.copy();target[2]=max(target[2],cap);flow=CatalyticFlow([(L,x.sum())])
  for mask in range(8):
   key=(j,mask); yy=np.array(list(flow.forward(dict(zip(L,np.where([(mask>>i)&1 for i in range(3)],target,p)))).values()));vals[key]=yy;states[key]=State(key,tuple(zip(L,yy)));moves[key]=[Action(i,((None,(j,mask|1<<i)),)) for i in range(3) if not mask>>i&1]
 def score(keys):
  v=[1-vals[j,m][:3].sum()/vals[j,0][:3].sum() for j,m in keys];return min(v),sum(v)
 engine=Engine(states,lambda s:moves[s.key],lambda s:(0,),allowed=lambda s:vals[s.key][2]<=vals[s.key[0],0][2]+1e-8,belief_value=score)
 plan,n=engine.search([(j,0) for j in range(len(cases))],3,3);v=plan.value;seq=[]
 while plan.action is not None:seq.append(plan.action+1);plan=plan.branches[0][1]
 plans.append({'terminal_target':cap,'sequence':seq,'worst_reduction':v[0],'states':n})
(ROOT/'plans.json').write_text(json.dumps(plans,indent=2));print('branches',len(rescue),'early increases',sum(r['early_penultimate']>r['baseline_penultimate']+1e-8 for r in rescue),'full increases',sum(r['full_penultimate']>r['baseline_penultimate']+1e-8 for r in rescue));print('bounds',[(r['variant'],r['reference'],r['mode'],r['fold']) for r in bounds]);print(plans)
