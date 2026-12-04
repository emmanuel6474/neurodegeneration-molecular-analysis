"""Numerical checks using mass balance, exact statistics and sparse matrices."""
import argparse
import csv
import itertools
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import fisher_exact, hypergeom, false_discovery_control
from scipy.stats.contingency import odds_ratio

from analysis.paths import ROOT
from analysis.profile_keys import profile_id, APP_SWEDISH, SNCA_E46K


def load_json(path):
    return json.loads(path.read_text())


def load_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_profiles(path):
    with path.open(encoding="utf-8") as handle:
        return {r["id"]: r for r in map(json.loads, handle)}


def catalytic_checks(root):
    rows = load_csv(ROOT / 'analysis/association/source_data.csv')
    data = {(r['study'], r['variant']): r for r in rows}
    branches = [('Ab49', 'Ab46', 'Ab43', 'Ab40'), ('Ab48', 'Ab45', 'Ab42', 'Ab38')]

    def concentrations(row, labels):
        return np.array([float(row[k]) for k in labels])

    def efficiencies(values):
        c = np.cumsum(values[::-1])[::-1]
        return np.divide(c[1:], c[:-1], out=np.zeros(3), where=c[:-1] > 0)

    def products(total, e):
        remaining = total * np.r_[1., np.cumprod(e)]
        return np.r_[remaining[:-1] - remaining[1:], remaining[-1]]

    bounds = load_csv(root / 'association/biomarker_bounds.csv')
    for r in bounds:
        x = [concentrations(data[r['study'], r['variant']], b) for b in branches]
        w = [concentrations(data[r['study'], r['reference']], b) for b in branches]
        observed = w[0][-1] + w[1][-2:].sum()
        hidden = sum(y.sum() for y in x) - observed
        wt = w[0][:-1].sum() + w[1][:-2].sum()
        np.testing.assert_allclose([float(r['hidden_min']), float(r['hidden_max']), float(r['fold'])], [hidden, hidden, hidden/wt])
        np.testing.assert_allclose([float(r['input49_reduction']), float(r['input48_reduction'])], [1-w[i].sum()/x[i].sum() for i in range(2)])
    cases = []
    for r in load_csv(root / 'association/catalytic_rescue.csv'):
        b = next(b for b in branches if b[0] == r['branch'])
        x = concentrations(data[r['study'], r['variant']], b)
        w = concentrations(data[r['study'], r['reference']], b)
        p = efficiencies(x)
        t = np.maximum(p, efficiencies(w))
        full = products(x.sum(), t)
        np.testing.assert_allclose(full, [float(r['full_'+k]) for k in b])
        np.testing.assert_allclose([products(x.sum(), np.r_[t[:2], p[2]])[2], products(x.sum(), np.r_[p[:2], t[2]])[2]], [float(r['early_penultimate']), float(r['late_penultimate'])])
        cases.append((x, p, t))
    plans = load_json(root / 'association/plans.json')
    for r in plans:
        cap = r['terminal_target']
        feasible = []
        for length in range(4):
            for seq in itertools.permutations(range(3), length):
                reductions = []
                for x, p, t in cases:
                    e = p.copy()
                    target = t.copy(); target[2] = max(target[2], cap)
                    valid = True
                    for j in seq:
                        e[j] = target[j]
                        if products(x.sum(), e)[2] > x[2] + 1e-8:
                            valid = False
                            break
                    if not valid:
                        break
                    reductions.append(1-products(x.sum(), e)[:3].sum()/x[:3].sum())
                if len(reductions) == len(cases):
                    feasible.append(min(reductions))
        np.testing.assert_allclose(max(feasible), r['worst_reduction'], atol=1e-10)
    return {'mass_balance_cases': len(bounds), 'catalytic_branches': len(cases), 'planning_scenarios': len(plans)}


def statistical_checks(root):
    d = root / 'convergence'
    pair = load_json(d / 'pair_statistics.json')
    extra = load_json(d / 'convergence_statistics.json')
    table = pair['table']
    np.testing.assert_allclose(fisher_exact(table).pvalue, pair['p_two_sided'])
    np.testing.assert_allclose(fisher_exact(table, alternative='greater').pvalue, pair['p_one_sided'])
    np.testing.assert_allclose(odds_ratio(table).confidence_interval().low, pair['conditional_OR_CI'][0])
    np.testing.assert_allclose(fisher_exact(pair['canonical_table'], alternative='greater').pvalue, pair['canonical_p'])
    all_rows = []
    two_sided = []
    profiles = load_profiles(root / 'association/imex_results/profiles.jsonl')
    app_snca = [profile_id(profiles, *k) for k in (APP_SWEDISH, SNCA_E46K)]
    pair_index = None
    for order in (2, 3, 4):
        rows = load_json(d / f'order_{order}.json')
        pvals = []
        for r in rows:
            n, m, k = r['n'], r['m'], r['k']
            if order == 2:
                p = hypergeom.sf(k-1, n, *m)
                t = [[k, m[0]-k], [m[1]-k, n-sum(m)+k]]
                two_sided.append(fisher_exact(t).pvalue)
                if r['ids'] == app_snca:
                    pair_index = len(two_sided)-1
            else:
                # Conditional intersection distribution for independently sampled sets.
                probabilities = {m[0]: 1.0}
                for size in m[1:]:
                    probabilities = intersection_distribution(probabilities, n, size)
                p = min(1., sum(w for j,w in probabilities.items() if j >= k))
            pvals.append(p)
        np.testing.assert_allclose(pvals, [r['p'] for r in rows], atol=1e-12)
        np.testing.assert_allclose(false_discovery_control(pvals), [r['q'] for r in rows], atol=1e-12)
        all_rows.extend(rows)
    if pair_index is None:
        raise ValueError('APP–SNCA pair absent from the pairwise comparison table')
    np.testing.assert_allclose(false_discovery_control(two_sided)[pair_index], extra['two_sided_pair_q'])
    np.testing.assert_allclose(false_discovery_control([r['p'] for r in all_rows])[pair_index], extra['all_orders_q'])
    return {'comparisons': len(all_rows), 'pair_p': pair['p_two_sided'], 'pair_q': extra['two_sided_pair_q'], 'all_orders_q': extra['all_orders_q']}


def intersection_distribution(previous, n, size):
    result = np.zeros(n + 1)
    for i, weight in previous.items():
        j = np.arange(min(i, size) + 1)
        result[j] += weight * hypergeom.pmf(j, n, i, size)
    return {i: result[i] for i in np.flatnonzero(result)}


def network_checks(root):
    d = root / 'association/imex_results'
    profiles = load_profiles(d / 'profiles.jsonl')
    count = 0
    for mode in ('isoform', 'canonical'):
        g = nx.read_edgelist(d / 'reference_edges.tsv')
        canon = lambda x: x.rsplit('-', 1)[0] if x.rsplit('-', 1)[-1].isdigit() and '-' in x else x
        pp = profiles
        if mode == 'canonical':
            g = nx.relabel_nodes(g, {x: canon(x) for x in g})
            pp = {}
            for i, r in profiles.items():
                effects = {}
                for q,v in r['readout'].items():
                    effects.setdefault(canon(q), set()).add(v)
                pp[i] = r | {'protein': canon(r['protein']), 'readout': {q: next(iter(v)) for q,v in effects.items() if len(v)==1 and q != canon(r['protein'])}}
        g.remove_edges_from(list(nx.selfloop_edges(g)))
        h = g.copy()
        h.add_edges_from((r['protein'], q) for r in pp.values() for q,v in r['readout'].items() if v != 'gain' and q != r['protein'])
        matrices = []
        for graph in (g,h):
            nodes = list(graph); idx = dict(zip(nodes, range(len(nodes))))
            a = nx.to_scipy_sparse_array(graph, nodelist=nodes, dtype=float, format='csr')
            degree = np.array([graph.degree(x) for x in nodes], dtype=float)
            inv = np.divide(1., degree, out=np.zeros_like(degree), where=degree>0)
            matrices.append((idx, csr_matrix(a.multiply(inv[:,None])), inv, graph))

        def arrival(sources, targets, depths, ids=()):
            removed = {tuple(sorted((pp[i]['protein'], q))) for i in ids for q,v in pp[i]['readout'].items() if v=='loss'}
            result = []
            for idx, matrix, inv, graph in matrices:
                rows=[]; cols=[]; vals=[]
                for a,b in removed:
                    if graph.has_edge(a,b):
                        i,j=idx[a],idx[b];rows.extend([i,j]);cols.extend([j,i]);vals.extend([inv[i],inv[j]])
                m = matrix - csr_matrix((vals,(rows,cols)),shape=matrix.shape)
                y=np.zeros((len(idx),len(targets)))
                fixed=[(idx[t],k) for k,t in enumerate(targets) if t in idx]
                for i,k in fixed:y[i,k]=1.
                for step in range(1,max(depths)+1):
                    y=m@y
                    for i,k in fixed:y[i,k]=1.
                    if step in depths:
                        result.extend(y[idx[s],k] if s in idx and s!=t else 0. for k,t in enumerate(targets) for s in sources)
            return np.array(result)

        def check(sources, targets, depths, ids, expected):
            base=arrival(sources,targets,depths)
            changed=arrival(sources,targets,depths,ids)
            relative=np.divide(base-changed,base,out=np.zeros_like(base),where=base>0)
            np.testing.assert_allclose(relative, expected, atol=1e-9)

        for f in (root/'network'/mode).glob('*.json'):
            result=load_json(f)
            for r in result['search']:
                target=r['goals'][0][1]
                check(['P05067','P10636','P49768'],[target],(3,4),r['ids'],r['vector'])
                count+=1
        for f in (root/'network'/f'{mode}_depth5').glob('*.json'):
            result=load_json(f)
            target=result['labels'][0][1]
            for r in result['checks']:
                check(['P05067','P10636','P49768'],[target],(3,4,5),[r['profile']['id']],r['vector'])
                count+=1
        r=load_json(d/mode/'axin1_scrib_app.json')
        check(['P49768'],['P49841','P27361'],(3,4,5),r['ids'],r['verification'])
        count+=1
    return {'propagation_vectors':count}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=ROOT/'results')
    parser.add_argument('--section',choices=['all','catalytic','statistics','network'],default='all')
    a=parser.parse_args()
    report={}
    for section,fn in [('catalytic',catalytic_checks),('statistics',statistical_checks),('network',network_checks)]:
        if a.section in ('all',section):report.update(fn(a.results))
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
