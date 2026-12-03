"""Helper functions shared by the revision scripts."""
import gzip
import math
import os
import pickle
import re

import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import beta, hypergeom

import rev_config as C


# ------------------------------------------------------------- gene symbols
def load_symbol_lookup():
    m = pd.read_csv(C.SYMBOL_MAP)
    return m.dropna(subset=["hgnc_symbol"]).set_index("symbol_raw")["hgnc_symbol"].to_dict()


def extract_gwas_genes(df):
    """Identical to notebooks 01/07/11: split MAPPED_GENE, keep min p per gene."""
    d = df[["MAPPED_GENE", "P-VALUE"]].dropna(subset=["MAPPED_GENE"]).copy()
    d["gene_list"] = d["MAPPED_GENE"].astype(str).str.split(r",\s*|\s+-\s+|\s+x\s+|;\s*")
    d = d.explode("gene_list")
    d["gene_list"] = d["gene_list"].str.strip()
    d = d[d["gene_list"] != ""]
    d = d.rename(columns={"gene_list": "symbol_raw", "P-VALUE": "pvalue"})
    return d.groupby("symbol_raw", as_index=False)["pvalue"].min()


def load_gwas():
    return pd.read_csv(C.GWAS_ALL, sep="\t", low_memory=False)


def trait_mask(gwas, include, exclude=None, use_mapped_trait=True):
    inc = gwas["DISEASE/TRAIT"].str.contains(include, case=False, regex=True, na=False)
    if use_mapped_trait and "MAPPED_TRAIT" in gwas.columns:
        inc = inc | gwas["MAPPED_TRAIT"].str.contains(include, case=False, regex=True, na=False)
    if exclude:
        inc = inc & ~gwas["DISEASE/TRAIT"].str.contains(exclude, case=False, regex=True, na=False)
    return inc


def gwas_trait_gene_set(gwas, include, exclude, lookup, p=C.GWAS_P):
    sub = gwas.loc[trait_mask(gwas, include, exclude)]
    g = extract_gwas_genes(sub)
    g["hgnc_symbol"] = g["symbol_raw"].map(lookup)
    g = g.dropna(subset=["hgnc_symbol"])
    return set(g.loc[g["pvalue"] < p, "hgnc_symbol"]), int(len(sub))


# ------------------------------------------------------------- disease tables
def load_masters():
    return {k: pd.read_csv(v) for k, v in C.MASTER.items()}


def source_flags(df, ot_threshold=C.OT_SCORE):
    """Boolean significance flag for each evidence source in a master table."""
    return pd.DataFrame({
        "hgnc_symbol": df["hgnc_symbol"],
        "gwas": df["gwas_pvalue"].notna() & (df["gwas_pvalue"] < C.GWAS_P),
        "phegeni": df["phegeni_pvalue"].notna() & (df["phegeni_pvalue"] < C.PHEGENI_P),
        "ot": df["ot_score"].notna() & (df["ot_score"] >= ot_threshold),
    })


def load_ot_datatypes(lookup):
    """
    Re-read the raw Open Targets exports and return, per disease, a table of
    hgnc_symbol + every datatype column found (genetic association, literature,
    animal model, known drug, ...). Column names differ between OT releases,
    so they are detected by keyword.
    """
    out = {}
    for dis, path in C.OT_RAW.items():
        ot = pd.read_csv(path, sep="\t")
        sym_col = "symbol" if "symbol" in ot.columns else [c for c in ot.columns if "symbol" in c.lower()][0]
        ot["hgnc_symbol"] = ot[sym_col].map(lookup)
        ot = ot.dropna(subset=["hgnc_symbol"])
        num = [c for c in ot.columns if c not in (sym_col, "hgnc_symbol") and pd.api.types.is_numeric_dtype(ot[c])]
        out[dis] = ot.groupby("hgnc_symbol", as_index=False)[num].max()
    return out


def find_col(df, keywords):
    """First column whose lower-case name contains any keyword."""
    for c in df.columns:
        lc = c.lower().replace("_", "").replace(" ", "")
        if any(k in lc for k in keywords):
            return c
    return None


OT_GENETIC_KEYS = ("geneticassociation", "genetic_association", "genetic")
OT_LITERATURE_KEYS = ("literature", "europepmc", "textmining")


# ------------------------------------------------------------- statistics
def overlap_stats(a, b, universe):
    """Hypergeometric over-representation of set a in set b inside a fixed universe,
    with expected overlap, fold enrichment and a 95% CI on the fold."""
    u = set(universe)
    a, b = set(a) & u, set(b) & u
    N, K, n = len(u), len(a), len(b)
    k = len(a & b)
    expected = K * n / N if N else np.nan
    p = hypergeom.sf(k - 1, N, n, K) if k > 0 else 1.0
    # Clopper-Pearson CI for the proportion of a that falls in b, scaled by the null rate n/N
    lo = beta.ppf(0.025, k, K - k + 1) if k > 0 else 0.0
    hi = beta.ppf(0.975, k + 1, K - k) if k < K else 1.0
    rate = n / N if N else np.nan
    return {"N_universe": N, "set_A": K, "set_B": n, "observed": k,
            "expected": round(expected, 1), "fold": round(k / expected, 3) if expected else np.nan,
            "fold_CI_low": round(lo / rate, 3), "fold_CI_high": round(hi / rate, 3), "p_hypergeom": p}


def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1)
    return out


def empirical_p(null, observed, greater=True):
    null = np.asarray(null)
    if greater:
        return (1 + np.sum(null >= observed)) / (1 + len(null))
    return (1 + np.sum(null <= observed)) / (1 + len(null))


# ------------------------------------------------------------- covariates & matching
def load_covariates():
    cov = pd.read_csv(C.GENE_COVARIATES)
    return cov.drop_duplicates("hgnc_symbol").set_index("hgnc_symbol")


MATCH_COLS = ["log_length", "log_pubmed", "string_degree", "gwas_other_traits"]


def make_strata(cov, cols=MATCH_COLS, q=4):
    """Quantile bins per covariate, combined into one stratum label.
    Zero-inflated counts get their own bin for zero."""
    labels = []
    for c in cols:
        x = cov[c].fillna(0).astype(float)
        if (x == 0).mean() > 0.25:
            b = pd.Series(0, index=x.index)
            nz = x[x > 0]
            if len(nz) > q:
                b.loc[nz.index] = pd.qcut(nz.rank(method="first"), q - 1, labels=False) + 1
        else:
            b = pd.qcut(x.rank(method="first"), q, labels=False)
        labels.append(b.astype(int).astype(str))
    s = labels[0]
    for l in labels[1:]:
        s = s + "_" + l
    return s


def matched_sampler(target, strata, rng):
    """Return a function that draws one random gene set with the same
    stratum composition as `target`."""
    target = [g for g in target if g in strata.index]
    need = strata.loc[target].value_counts()
    pools = {s: strata.index[strata.values == s].to_numpy() for s in need.index}

    def draw():
        out = []
        for s, n in need.items():
            pool = pools[s]
            out.extend(rng.choice(pool, size=min(n, len(pool)), replace=False))
        return set(out)
    return draw


# ------------------------------------------------------------- STRING network
_STRING_CACHE = os.path.join(C.EXTERNAL, f"string_v{C.STRING_VERSION}_symbol_edges_{C.STRING_MIN_SCORE}.pkl")


def load_string_graph(min_score=C.STRING_MIN_SCORE):
    """Genome-wide STRING graph on gene symbols (combined score >= min_score)."""
    cache = _STRING_CACHE.replace(f"_{C.STRING_MIN_SCORE}.pkl", f"_{min_score}.pkl")
    if os.path.exists(cache):
        with open(cache, "rb") as fh:
            return pickle.load(fh)
    info = pd.read_csv(C.STRING_INFO, sep="\t", compression="gzip")
    id_col = info.columns[0]
    name_col = "preferred_name" if "preferred_name" in info.columns else info.columns[1]
    id2sym = dict(zip(info[id_col], info[name_col]))
    edges = []
    for chunk in pd.read_csv(C.STRING_LINKS, sep=" ", compression="gzip", chunksize=2_000_000):
        chunk = chunk[chunk["combined_score"] >= min_score]
        edges.append(chunk[["protein1", "protein2"]])
    e = pd.concat(edges)
    e["a"] = e["protein1"].map(id2sym)
    e["b"] = e["protein2"].map(id2sym)
    e = e.dropna(subset=["a", "b"])
    G = nx.Graph()
    G.add_nodes_from(info[name_col].dropna().unique())
    G.add_edges_from(zip(e["a"], e["b"]))
    G.remove_edges_from(nx.selfloop_edges(G))
    with open(cache, "wb") as fh:
        pickle.dump(G, fh)
    return G


def induced(G, genes):
    return G.subgraph([g for g in genes if g in G]).copy()


def lcc(G):
    if G.number_of_nodes() == 0:
        return G
    return G.subgraph(max(nx.connected_components(G), key=len)).copy()


def network_metrics(H, seed=C.SEED, with_modularity=True):
    n, m = H.number_of_nodes(), H.number_of_edges()
    L = lcc(H)
    out = {"nodes": n, "edges": m,
           "components": nx.number_connected_components(H) if n else 0,
           "avg_degree": 2 * m / n if n else 0,
           "density": nx.density(H) if n > 1 else 0,
           "clustering_all_nodes": nx.average_clustering(H) if n else 0,
           "lcc_nodes": L.number_of_nodes(), "lcc_edges": L.number_of_edges(),
           "lcc_clustering": nx.average_clustering(L) if L.number_of_nodes() else 0,
           "lcc_density": nx.density(L) if L.number_of_nodes() > 1 else 0}
    if with_modularity and L.number_of_edges() > 0:
        comms = nx.community.louvain_communities(L, seed=seed)
        out["lcc_modularity"] = nx.community.modularity(L, comms)
        out["lcc_n_communities"] = len(comms)
    return out


# ------------------------------------------------------------- cytoHubba re-implementation
def cytohubba_scores(G):
    """Degree, MCC, MNC, Betweenness and Closeness as defined in cytoHubba
    (Chin et al. 2014). Closeness in cytoHubba is the sum of inverse distances,
    i.e. harmonic centrality."""
    deg = dict(G.degree())
    mcc = {v: 0.0 for v in G}
    for clique in nx.find_cliques(G):
        w = math.factorial(len(clique) - 1)
        for v in clique:
            mcc[v] += w
    mnc = {}
    for v in G:
        nb = list(G.neighbors(v))
        if not nb:
            mnc[v] = 0
            continue
        sub = G.subgraph(nb)
        mnc[v] = max((len(c) for c in nx.connected_components(sub)), default=0)
    btw = nx.betweenness_centrality(G, normalized=False)
    clo = nx.harmonic_centrality(G)
    return pd.DataFrame({"Degree": deg, "MCC": mcc, "MNC": mnc, "Betweenness": btw, "Closeness": clo})


def consensus_hubs(G, top_n=C.CONSENSUS_TOP_N, min_methods=C.CONSENSUS_MIN_METHODS):
    s = cytohubba_scores(G)
    counts = pd.Series(0, index=s.index)
    for m in s.columns:
        counts.loc[s[m].nlargest(top_n).index] += 1
    return set(counts[counts >= min_methods].index), counts.sort_values(ascending=False)


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if a | b else np.nan


def save(df, name, index=False):
    path = os.path.join(C.REV, name)
    df.to_csv(path, index=index)
    print(f"  -> saved {path}")
    return path
