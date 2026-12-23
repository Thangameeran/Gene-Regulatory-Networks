"""Exploratory sample-level TF–target associations and predefined set scores."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import networkx as nx


def validate(expression, pairs):
    if expression.index.has_duplicates or expression.columns.has_duplicates:
        raise ValueError('Duplicate sample or gene identifiers')
    if expression.index.isna().any() or len(expression) < 4:
        raise ValueError('At least four identified independent samples required')
    x = expression.apply(pd.to_numeric, errors='raise')
    if not np.isfinite(x.to_numpy()).all():
        raise ValueError('Expression must be finite')
    if list(pairs.columns) != ['tf', 'target'] or pairs.empty:
        raise ValueError('Pairs must have tf,target columns and at least one row')
    if pairs.isna().any().any() or pairs.duplicated().any():
        raise ValueError('Missing or duplicate pairs')
    if (pairs.tf == pairs.target).any():
        raise ValueError('Self pairs are not supported')
    if not set(pairs.to_numpy().ravel()).issubset(x.columns):
        raise ValueError('Pair gene absent from expression')
    return x


def analyze(expression, pairs, threshold=0.6):
    if not 0 < threshold <= 1:
        raise ValueError('Threshold must be in (0,1]')
    x = validate(expression, pairs)
    edges = []
    for tf, target in pairs.itertuples(index=False, name=None):
        if x[tf].nunique() < 2 or x[target].nunique() < 2:
            rho = np.nan
        else:
            rho = float(spearmanr(x[tf], x[target]).statistic)
        edges.append((tf, target, rho, bool(np.isfinite(rho) and abs(rho) >= threshold)))
    assoc = pd.DataFrame(edges, columns=['tf','target','spearman_rho','selected'])
    # Scores use all predefined targets, not correlation-selected targets.
    sd = x.std(ddof=0).replace(0, np.nan)
    z = (x - x.mean()) / sd
    scores = {}
    for tf, sub in pairs.groupby('tf', sort=True):
        targets = list(sub.target)
        scores[tf] = z[targets].mean(axis=1, skipna=True)
    activity = pd.DataFrame(scores, index=x.index)
    graph = nx.DiGraph()
    graph.add_nodes_from(sorted(set(pairs.to_numpy().ravel())))
    for row in assoc[assoc.selected].itertuples(index=False):
        graph.add_edge(row.tf, row.target, weight=row.spearman_rho)
    degree = pd.DataFrame([(n, graph.in_degree(n), graph.out_degree(n)) for n in sorted(graph)], columns=['gene','in_degree','out_degree'])
    return assoc, activity, degree, graph


def plot(graph, activity, path, synthetic):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    pos = nx.spring_layout(graph, seed=17)
    colors = ['#b34b51' if graph[u][v]['weight'] < 0 else '#347c9c' for u,v in graph.edges()]
    nx.draw_networkx(graph, pos, ax=axes[0], node_color='#dce8ee', edge_color=colors, node_size=900, font_size=8, arrows=True)
    axes[0].set_title('Thresholded candidate associations')
    axes[0].axis('off')
    im = axes[1].imshow(activity.T.to_numpy(), aspect='auto', cmap='RdBu_r', interpolation='nearest')
    axes[1].set_yticks(range(len(activity.columns)), activity.columns)
    axes[1].set_xlabel('Independent samples (input order)')
    axes[1].set_title('Predefined target-set mean z-score')
    fig.colorbar(im, ax=axes[1], shrink=.75)
    fig.suptitle('Synthetic demonstration — not biological evidence' if synthetic else 'Exploratory associations — not causal evidence')
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--expression', required=True)
    p.add_argument('--pairs', required=True)
    p.add_argument('--threshold', type=float, default=.6)
    p.add_argument('--out', required=True)
    p.add_argument('--synthetic', action='store_true')
    args = p.parse_args()
    x = pd.read_csv(args.expression, index_col='sample_id')
    pairs = pd.read_csv(args.pairs)
    assoc, activity, degree, graph = analyze(x, pairs, args.threshold)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    assoc.to_csv(out/'associations.csv', index=False)
    activity.to_csv(out/'target_set_scores.csv', index_label='sample_id')
    degree.to_csv(out/'node_degrees.csv', index=False)
    pd.DataFrame([{'samples':len(x),'candidate_pairs':len(assoc),'selected_edges':int(assoc.selected.sum()),'threshold':args.threshold,'synthetic':args.synthetic}]).to_csv(out/'summary.csv', index=False)
    plot(graph, activity, out/'preview.png', args.synthetic)
    print(f'{len(x)} samples; {len(assoc)} candidate pairs; {graph.number_of_edges()} selected associations')

if __name__ == '__main__':
    main()
