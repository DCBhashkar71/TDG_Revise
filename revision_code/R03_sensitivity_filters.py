"""
R03 - Sensitivity of the shared-gene set, network and hubs to the evidence filter.

Answers:
  R2-M1   genetics-only sets, stricter globalScore (0.5); how 690 / 374-LCC / 17 hubs change
  R1-M3(c) restrict to genetic evidence types within Open Targets / exclude literature
  R1-Methods "AND rule" sensitivity
  R1-minor-6 sensitivity to the 0.1 globalScore cut-off

Scenarios (every set restricted to protein-coding genes):
  S0 baseline        GWAS p<5e-8 OR PheGenI p<5e-8 OR OT globalScore>=0.1   (as submitted)
  S1 genetics_only   GWAS p<5e-8 OR PheGenI p<5e-8
  S2 OT>=0.5         GWAS OR PheGenI OR OT globalScore>=0.5
  S3 two_sources     at least 2 of the 3 sources significant ("AND"-type rule)
  S4 OT_genetic      GWAS OR PheGenI OR OT *genetic association* datatype score>=0.1
  S5 OT_no_literature GWAS OR PheGenI OR max(OT datatypes except literature)>=0.1

Networks are rebuilt from the local STRING v12 file at combined score >= 700 and
hubs are recomputed with a Python re-implementation of the five cytoHubba
methods. Row S0 is the reproduction check against the published 686/1,012
network, 374/983 LCC and 17 hubs.

Outputs: R03_sensitivity_summary.csv, R03_gene_sets_by_scenario.csv, R03_hubs_by_scenario.csv
"""
import sys

import numpy as np
import pandas as pd

import rev_config as C
import rev_utils as U


def sets_for(masters, otdt, pc, rule):
    out = {}
    for dis, df in masters.items():
        f = U.source_flags(df)
        f = f[f["hgnc_symbol"].isin(pc)].copy()
        gen = f["gwas"] | f["phegeni"]
        if rule == "S0_baseline":
            keep = gen | f["ot"]
        elif rule == "S1_genetics_only":
            keep = gen
        elif rule == "S2_OT_ge_0.5":
            keep = gen | U.source_flags(df[df["hgnc_symbol"].isin(pc)], C.OT_SCORE_STRICT)["ot"].to_numpy()
        elif rule == "S3_two_sources":
            keep = (f[["gwas", "phegeni", "ot"]].sum(axis=1) >= 2)
        elif rule in ("S4_OT_genetic", "S5_OT_no_literature"):
            t = otdt.get(dis)
            if t is None:
                return None
            if rule == "S4_OT_genetic":
                col = U.find_col(t, U.OT_GENETIC_KEYS)
                if col is None:
                    return None
                score = t.set_index("hgnc_symbol")[col]
            else:
                lit = U.find_col(t, U.OT_LITERATURE_KEYS)
                cols = [c for c in t.columns if c not in ("hgnc_symbol", lit) and "global" not in c.lower()
                        and "overall" not in c.lower()]
                if not cols:
                    return None
                score = t.set_index("hgnc_symbol")[cols].max(axis=1)
            ot_ok = f["hgnc_symbol"].map(score).fillna(0) >= C.OT_SCORE
            keep = gen | ot_ok
        out[dis] = set(f.loc[keep, "hgnc_symbol"])
    return out


def main():
    cov = U.load_covariates()
    pc = set(cov.index)
    masters = U.load_masters()
    lookup = U.load_symbol_lookup()
    try:
        otdt = U.load_ot_datatypes(lookup)
        print("[R03] OT datatype columns found:", {d: list(t.columns[1:]) for d, t in otdt.items()})
    except Exception as e:  # noqa
        print("[R03] could not read OT datatype columns:", e)
        otdt = {}

    gwas = U.load_gwas()
    mets, _ = U.gwas_trait_gene_set(gwas, C.METS_INCLUDE, C.METS_EXCLUDE, lookup)
    scz_cfg = C.HELDOUT_TRAITS["schizophrenia"]
    scz, _ = U.gwas_trait_gene_set(gwas, scz_cfg["include"], scz_cfg["exclude"], lookup)

    G = U.load_string_graph()
    base_690 = set(pd.read_csv(C.SHARED_690)["hgnc_symbol"])
    base_hubs = set(pd.read_csv(C.HUBS_17)["gene_symbol"])

    scenarios = ["S0_baseline", "S1_genetics_only", "S2_OT_ge_0.5", "S3_two_sources",
                 "S4_OT_genetic", "S5_OT_no_literature"]
    rows, gene_rows, hub_rows = [], [], []
    for sc in scenarios:
        s = sets_for(masters, otdt, pc, sc)
        if s is None:
            print(f"[R03] {sc}: skipped (Open Targets datatype columns not available - see README)")
            continue
        tri = s["hyp"] & s["obesity"] & s["t2d"]
        stats = U.overlap_stats(s["hyp"] & s["obesity"], s["t2d"], pc)
        H = U.induced(G, tri)
        net = U.network_metrics(H)
        L = U.lcc(H)
        hubs, counts = U.consensus_hubs(L) if L.number_of_nodes() > 5 else (set(), pd.Series(dtype=float))
        mo = U.overlap_stats(tri, mets, pc)
        so = U.overlap_stats(tri, scz, pc)
        med = cov.loc[[g for g in tri if g in cov.index], ["pubmed_count", "string_degree"]].median()
        rows.append({
            "scenario": sc,
            "hyp_set": len(s["hyp"]), "obesity_set": len(s["obesity"]), "t2d_set": len(s["t2d"]),
            "tri_disease_genes": len(tri), "in_original_690": len(tri & base_690),
            "jaccard_vs_690": round(U.jaccard(tri, base_690), 3),
            "tri_expected": stats["expected"], "tri_fold": stats["fold"],
            "tri_fold_CI": f'{stats["fold_CI_low"]}-{stats["fold_CI_high"]}',
            "string_nodes": net["nodes"], "string_edges": net["edges"],
            "lcc_nodes": net["lcc_nodes"], "lcc_edges": net["lcc_edges"],
            "lcc_clustering": round(net["lcc_clustering"], 3),
            "lcc_modularity": round(net.get("lcc_modularity", np.nan), 3),
            "n_hubs": len(hubs), "hubs_shared_with_17": len(hubs & base_hubs),
            "hubs": ", ".join(sorted(hubs)),
            "MetS_fold": mo["fold"], "SCZ_fold": so["fold"],
            "median_pubmed": med["pubmed_count"], "median_string_degree": med["string_degree"],
        })
        gene_rows += [{"scenario": sc, "hgnc_symbol": g} for g in sorted(tri)]
        hub_rows += [{"scenario": sc, "gene": g, "n_methods": int(c)} for g, c in counts.items() if c > 0]
        print(f"[R03] {sc}: tri={len(tri)}, LCC={net['lcc_nodes']}, hubs={len(hubs)} ({len(hubs & base_hubs)} of the 17)")

    summ = pd.DataFrame(rows)
    U.save(summ, "R03_sensitivity_summary.csv")
    U.save(pd.DataFrame(gene_rows), "R03_gene_sets_by_scenario.csv")
    U.save(pd.DataFrame(hub_rows), "R03_hubs_by_scenario.csv")
    print(summ.drop(columns=["hubs"]).to_string(index=False))
    print("\nReproduction check (S0 vs manuscript): network 686 nodes / 1,012 edges; LCC 374 / 983; 17 hubs.")
    print("Small differences are expected because Cytoscape stringApp maps query names slightly differently.")


if __name__ == "__main__":
    sys.exit(main())
