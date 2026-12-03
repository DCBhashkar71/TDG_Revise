"""
R04 - Network null model, explicit modularity, Table 4 corrections, MCODE vs LCC,
      and study-bias diagnostics for the hub genes.

Answers:
  R1-M5        null = networks induced in STRING by random gene sets of the same size,
               drawn from the candidate background and matched on STRING degree;
               modularity computed and tested explicitly
  R1-M3/M5, R1-Discussion  hub genes vs study bias; degree-adjusted
               perturbation-propagation (heat diffusion) influence as an alternative hub ranking
  R1-minor-1, R2-minor-1  corrected density / clustering of the full network (Table 4)
  R1-minor-3   number of MCODE module genes lying outside the LCC

Outputs:
  R04_table4_corrected.csv
  R04_network_null.csv                 (observed vs matched random induced networks)
  R04_network_null_distributions.csv   (raw null values, for a revised Figure 5)
  R04_mcode_vs_lcc.csv
  R04_hub_bias_and_propagation.csv     (per LCC node)
  R04_hub_bias_summary.txt
"""
import os
import re
import sys

import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import rev_config as C
import rev_utils as U


def cytoscape_graph(edge_csv):
    """Rebuild a graph from a Cytoscape edge-table export (column 'name' =
    'ID1 (pp) ID2'), mapped to gene symbols with the node table."""
    edges = pd.read_csv(edge_csv)
    nodes = pd.read_csv(C.NODE_TABLE)
    id2sym = nodes.set_index("name")["display name"].to_dict()
    pairs = edges["name"].str.extract(r"(\S+)\s+\(\S+\)\s+(\S+)")
    pairs = pairs.dropna()
    G = nx.Graph()
    G.add_edges_from(zip(pairs[0].map(id2sym).fillna(pairs[0]), pairs[1].map(id2sym).fillna(pairs[1])))
    return G, nodes, id2sym


def table4(G_full, label):
    n, m = G_full.number_of_nodes(), G_full.number_of_edges()
    L = U.lcc(G_full)
    cc_all = nx.average_clustering(G_full)  # isolated / degree-1 nodes count as 0 (NetworkAnalyzer convention)
    deg2 = [v for v, d in G_full.degree() if d >= 2]
    cc_deg2 = np.mean([nx.clustering(G_full, v) for v in deg2]) if deg2 else np.nan
    rows = []
    for metric, full, lc in [
        ("Nodes", n, L.number_of_nodes()), ("Edges", m, L.number_of_edges()),
        ("Connected components", nx.number_connected_components(G_full), 1),
        ("Average degree", round(2 * m / n, 2), round(2 * L.number_of_edges() / L.number_of_nodes(), 2)),
        ("Clustering coefficient (all nodes)", round(cc_all, 3), round(nx.average_clustering(L), 3)),
        ("Clustering coefficient (nodes with degree>=2)", round(cc_deg2, 3), np.nan),
        ("Network diameter", "-", nx.diameter(L)),
        ("Network density", round(nx.density(G_full), 4), round(nx.density(L), 4)),
    ]:
        rows.append({"source": label, "metric": metric, "full_network": full, "LCC": lc})
    return pd.DataFrame(rows)


def network_null(G, observed_genes, background, cov, match_cols, n_perm, rng, label):
    strata = U.make_strata(cov.loc[[g for g in background if g in cov.index]], cols=match_cols)
    draw = U.matched_sampler(observed_genes, strata, rng)
    obs = U.network_metrics(U.induced(G, observed_genes))
    keys = ["edges", "lcc_nodes", "lcc_edges", "clustering_all_nodes", "lcc_clustering", "lcc_modularity"]
    null = {k: [] for k in keys}
    for i in range(n_perm):
        m = U.network_metrics(U.induced(G, draw()), seed=int(rng.integers(1e9)))
        for k in keys:
            null[k].append(m.get(k, np.nan))
    rows = []
    for k in keys:
        x = np.asarray(null[k], dtype=float)
        sd = np.nanstd(x, ddof=1)
        mu = np.nanmean(x)
        rows.append({"null_model": label, "metric": k, "observed": round(obs.get(k, np.nan), 4),
                     "null_mean": round(np.nanmean(x), 4), "null_sd": round(np.nanstd(x, ddof=1), 4),
                     "z": round((obs.get(k, np.nan) - mu) / sd, 2) if sd > 0 else np.nan,
                     "empirical_p": U.empirical_p(x[~np.isnan(x)], obs.get(k, np.nan)),
                     "ratio_obs_to_null": round(obs.get(k, np.nan) / mu, 3) if mu > 0 else np.nan, "n_perm": n_perm})
    dist = pd.DataFrame(null)
    dist.insert(0, "null_model", label)
    return pd.DataFrame(rows), dist


def heat_influence(G, t=1.0):
    """Perturbation propagation as heat diffusion dx/dt = -L x on the symmetric
    normalised Laplacian. Influence of node j = total heat it delivers to all other
    nodes at time t when it is perturbed alone."""
    nodes = list(G.nodes())
    A = nx.to_numpy_array(G, nodelist=nodes)
    d = A.sum(1)
    Dm = np.diag(1 / np.sqrt(np.where(d > 0, d, 1)))
    L = np.eye(len(nodes)) - Dm @ A @ Dm
    w, V = np.linalg.eigh(L)
    K = (V * np.exp(-t * w)) @ V.T
    np.fill_diagonal(K, 0)
    return pd.Series(K.sum(0), index=nodes)


def propagation_z(G, n_rewire, rng, t=1.0):
    obs = heat_influence(G, t)
    sims = []
    m = G.number_of_edges()
    for i in range(n_rewire):
        R = G.copy()
        nx.double_edge_swap(R, nswap=5 * m, max_tries=100 * m, seed=int(rng.integers(1e9)))
        sims.append(heat_influence(R, t).reindex(obs.index))
    S = pd.concat(sims, axis=1)
    return obs, (obs - S.mean(axis=1)) / S.std(axis=1, ddof=1)


def main():
    rng = np.random.default_rng(C.SEED)
    cov = U.load_covariates()
    shared = set(pd.read_csv(C.SHARED_690)["hgnc_symbol"])
    hubs17 = set(pd.read_csv(C.HUBS_17)["gene_symbol"])
    G = U.load_string_graph()

    # ---------------- Table 4 -------------------------------------------------
    print("[R04] Table 4 recomputation")
    t4 = []
    full_edge_csv = os.path.join(C.TABLES, "full_network_edges.csv")
    if os.path.exists(full_edge_csv):
        Gf, _, _ = cytoscape_graph(full_edge_csv)
        nodes = pd.read_csv(C.NODE_TABLE)
        Gf.add_nodes_from(nodes["display name"].dropna())  # keep isolated nodes
        t4.append(table4(Gf, "Cytoscape full-network export"))
    else:
        print(f"  (optional) {full_edge_csv} not found - export the full 686-node edge table from Cytoscape "
              "to recompute Table 4 on the exact published network; using local STRING v12 instead.")
    Gs = U.induced(G, shared)
    t4.append(table4(Gs, f"Local STRING v{C.STRING_VERSION} induced network (score>={C.STRING_MIN_SCORE})"))
    t4 = pd.concat(t4)
    U.save(t4, "R04_table4_corrected.csv")
    print(t4.to_string(index=False))
    print(f"  arithmetic check: 2*1012/(686*685) = {2*1012/(686*685):.4f}")

    # ---------------- network null -------------------------------------------
    print(f"\n[R04] random induced networks ({C.N_NET_PERM} per null)")
    background = set(cov.index[cov["in_evidence_universe"] & cov["in_string"]])
    res, dists = [], []
    for label, cols in [("degree-matched random gene sets (candidate background)", ["string_degree"]),
                        ("degree+length+PubMed+GWAS-matched random gene sets", U.MATCH_COLS)]:
        r, d = network_null(G, shared, background, cov, cols, C.N_NET_PERM, rng, label)
        res.append(r)
        dists.append(d)
        print(r.to_string(index=False))
    U.save(pd.concat(res), "R04_network_null.csv")
    U.save(pd.concat(dists), "R04_network_null_distributions.csv")

    # ---------------- MCODE vs LCC -------------------------------------------
    print("\n[R04] MCODE module genes vs LCC")
    lcc_genes = set(pd.read_csv(C.LCC_LIST)["hgnc_symbol"])
    mc = pd.read_csv(C.MCODE_MAPPED)
    gcol = "genes" if "genes" in mc.columns else [c for c in mc.columns if "gene" in c.lower()][0]
    rows = []
    for _, r in mc.iterrows():
        g = set(x for x in re.split(r"[,;\s]+", str(r[gcol])) if x)
        rows.append({"cluster": r["cluster"], "score": r.get("score", np.nan), "n_genes": len(g),
                     "n_outside_LCC": len(g - lcc_genes), "genes_outside_LCC": ", ".join(sorted(g - lcc_genes))})
    mcv = pd.DataFrame(rows)
    U.save(mcv, "R04_mcode_vs_lcc.csv")
    print(mcv.to_string(index=False))
    allg = set().union(*[set(re.split(r"[,;\s]+", str(x))) for x in mc[gcol]]) - {""}
    print(f"  module genes total: {len(allg)}; outside LCC: {len(allg - lcc_genes)}; "
          f"modules entirely outside LCC: {(mcv['n_outside_LCC'] == mcv['n_genes']).sum()}")

    # ---------------- hub study bias + propagation ---------------------------
    print("\n[R04] study bias of hubs and degree-adjusted propagation influence")
    Gl, _, _ = cytoscape_graph(C.LCC_EDGES)
    Gl = U.lcc(Gl)
    infl, z = propagation_z(Gl, n_rewire=200, rng=rng)
    df = pd.DataFrame({"gene": list(Gl.nodes())})
    df["degree_in_LCC"] = df["gene"].map(dict(Gl.degree()))
    df["pubmed_count"] = df["gene"].map(cov["pubmed_count"])
    df["string_degree_genome"] = df["gene"].map(cov["string_degree"])
    df["pubmed_percentile_genome"] = df["gene"].map(cov["pubmed_count"].rank(pct=True)).round(3)
    df["heat_influence"] = df["gene"].map(infl)
    df["influence_z_vs_degree_preserving"] = df["gene"].map(z).round(2)
    df["is_consensus_hub"] = df["gene"].isin(hubs17)
    df = df.sort_values("influence_z_vs_degree_preserving", ascending=False)
    U.save(df, "R04_hub_bias_and_propagation.csv")

    rho1 = spearmanr(df["degree_in_LCC"], df["pubmed_count"], nan_policy="omit")
    rho2 = spearmanr(df["influence_z_vs_degree_preserving"], df["pubmed_count"], nan_policy="omit")
    top20 = set(df.head(20)["gene"])
    hub_pct = df.loc[df["is_consensus_hub"], "pubmed_percentile_genome"]
    txt = (f"Spearman rho, LCC degree vs PubMed count: {rho1.statistic:.3f} (p={rho1.pvalue:.2e})\n"
           f"Spearman rho, degree-adjusted propagation z vs PubMed count: {rho2.statistic:.3f} (p={rho2.pvalue:.2e})\n"
           f"Median genome-wide PubMed percentile of the 17 hubs: {hub_pct.median():.3f} (min {hub_pct.min():.3f})\n"
           f"Top-20 genes by degree-adjusted propagation z: {', '.join(df.head(20)['gene'])}\n"
           f"Overlap of that top-20 with the 17 consensus hubs: {len(top20 & hubs17)} ({', '.join(sorted(top20 & hubs17))})\n")
    with open(os.path.join(C.REV, "R04_hub_bias_summary.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt)
    print(txt)


if __name__ == "__main__":
    sys.exit(main())
