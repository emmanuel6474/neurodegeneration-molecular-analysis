import json,collections,itertools,sys
from pathlib import Path
from analysis.paths import output_dir
import networkx as nx
from makise_bio import connected
OUT=output_dir('configurations')
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else output_dir('association')/'imex_results'
P={r['id']:r for r in map(json.loads,(ROOT/'profiles.jsonl').open())}
V=collections.defaultdict(list); G=nx.Graph(); n=collections.Counter(); found=collections.Counter()
for r in map(json.loads,(OUT/'structural.jsonl').open()):
 for sign,key in [(-1,'loss_edges'),(1,'gain_edges')]:
  for a,b in r[key]:
   G.add_edge(a,b); V[r['protein'],b if a==r['protein'] else a].append((r['id'],sign))

def find(c):
    groups=[]; node_set=set(c)
    for i,p in enumerate(c):
        q=c[(i+1)%len(c)]; prev=c[i-1]
        # Distinct focal molecules, one changed cycle edge per profile.
        opts={}
        for id,sg in V[p,q]:
            rd=P[id]['readout']
            if prev in rd:continue
            k=(sg,tuple(sorted((x,y) for x,y in rd.items() if x in node_set)))
            opts.setdefault(k,[]).append(id)
        if not opts:return
        groups.append([(k,ids) for k,ids in opts.items()])
    # Compression preserves every within-cycle observation needed for compatibility.
    # Only one compatible representative per orientation is required.
    order=sorted(range(len(c)),key=lambda i:len(groups[i])); chosen={}
    def visit(j):
        if j==len(order):return True
        i=order[j]; p=c[i]
        for (sg,rd),ids in groups[i]:
            d=dict(rd)
            if any(c[h] in d and p in other and d[c[h]]!=other[p] for h,(_,other,_) in chosen.items()):continue
            chosen[i]=(sg,d,ids)
            if visit(j+1):return True
            del chosen[i]
        return False
    if visit(0):
        return [(chosen[i][0],chosen[i][2]) for i in range(len(c))]

with (OUT/'cycles.jsonl').open('w') as f:
 for cycle in nx.chordless_cycles(G,length_bound=6):
    d=len(cycle); n[d]+=1
    if d<4:continue
    for c in (cycle,list(reversed(cycle))):
        res=find(c)
        if res is None:continue
        signs=[s for s,_ in res]; axes=list(range(d)); values={}
        for bits in itertools.product((0,1),repeat=d):
            values[frozenset(i for i,b in enumerate(bits) if b)]=int(all(b==int(s>0) for b,s in zip(bits,signs)))
        delta=connected(values,axes); assert delta==(-1)**signs.count(-1)
        row={'cycle':c,'signs':signs,'witness_fibres':[ids for _,ids in res],'representatives':[ids[0] for _,ids in res],'contrast':delta}
        found[d,signs.count(1)]+=1; f.write(json.dumps(row)+'\n')
print('chordless counts',dict(n),'compatible orientations',dict(found),flush=True)
(OUT/'cycle_summary.json').write_text(json.dumps({'cycles':dict(n),'compatible_orientations':{f'{k}:{v}':w for (k,v),w in found.items()}},indent=2))
