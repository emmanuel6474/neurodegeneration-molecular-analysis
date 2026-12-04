import json,sys
from analysis.network.screen import *
from analysis.profile_keys import profile_id
# Propagation at depths 3–5 for five molecular target systems.
C={'BECN1': [('P54252-1', 'C14A', '28445460')], 'SQSTM1': [('Q96CV9', 'K193R', '25026213')], 'PICALM': [('Q01484', 'T3093I', '38605029'), ('P49810', 'R275A', '11001931'), ('P05060', 'E379D', '22582013')], 'DLG4': [('P00395', 'V83I', '29610859')], 'APOE': [('O00213', 'R451A', '21968187'), ('O00213', 'R470A', '21968187')]}
mode=sys.argv[1];net,orig,names=load(mode=='canonical'); dest=OUT/(mode+'_depth5');dest.mkdir(exist_ok=True)
for target,variants in C.items():
 ids=[profile_id(orig, *k) for k in variants]
 s=PropagationSearch(net,list(S.values()),[T[target]],depths=(3,4,5)); checks=[]
 for i in ids:
  v=s.verify([i]); matching=[j for j,ls in enumerate(s.witnesses) if i in ls];
  if matching: assert np.allclose(v,s.V[matching[0]],atol=1e-10)
  checks.append({'profile':orig[i],'vector':v.tolist(),'class':matching,'baseline':s.base.tolist()})
 (dest/f'{target}.json').write_text(json.dumps({'compile':s.compilation,'checks':checks,'labels':s.labels},indent=2));print(mode,target,[(x['profile']['id'],np.round(np.array(x['vector']).reshape(-1,3)*100,3).tolist()) for x in checks],flush=True)
