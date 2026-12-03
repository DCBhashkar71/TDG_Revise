"""
R05 - Metabolic-syndrome consistency check and negative-control panel with
      expected overlaps, fold enrichment and study-bias-matched permutation nulls.

Answers:
  R1-M3(a,b)  size of the schizophrenia set, expected overlap, fold enrichment;
              permutation test with gene sets matched for gene length, GWAS records,
              PubMed count and STRING degree
  R1-M4       metabolic syndrome is not independent: quantify how many MetS genes are
              already in the discovery sets (reported as a consistency check)
  R1-Results "Expected versus observed overlaps" (MetS expected ~65)

Outputs:
  R05_trait_panel.csv          -> new Table 11/15 (merged)
  R05_mets_dependence.csv      -> text for the consistency-check paragraph
  R05_hub_replication.csv
"""
import sys

import numpy as np
import pandas as pd

import rev_config as C
import rev_utils as U


def main():
    rng = np.random.default_rng(C.SEED)
    cov = U.load_covariates()
    pc = set(cov.index)
    lookup = U.load_symbol_lookup()
    gwas = U.load_gwas()
    shared = set(pd.read_csv(C.SHARED_690)["hgnc_symbol"]) & pc
    hubs = set(pd.read_csv(C.HUBS_17)["gene_symbol"])

    strata = U.make_strata(cov)
    draw = U.matched_sampler(shared, strata, rng)
    print(f"[R05] drawing {C.N_PERM} matched random gene sets of size {len(shared)}")
    null_sets = [draw() for _ in range(C.N_PERM)]

    rows, hub_rows, trait_sets = [], [], {}
    for trait, cfg in C.HELDOUT_TRAITS.items():
        genes_all, n_rec = U.gwas_trait_gene_set(gwas, cfg["include"], cfg["exclude"], lookup)
        genes = genes_all & pc
        trait_sets[trait] = genes
        st = U.overlap_stats(shared, genes, pc)
        null = np.array([len(s & genes) for s in null_sets])
        rows.append({"trait": trait, "role": cfg["role"], "gwas_records": n_rec,
                     "trait_genes_all_biotypes": len(genes_all), "trait_genes_protein_coding": len(genes),
                     "observed_overlap": st["observed"], "pct_of_690": round(100 * st["observed"] / len(shared), 1),
                     "expected_uniform": st["expected"], "fold_uniform": st["fold"],
                     "fold_CI": f'{st["fold_CI_low"]}-{st["fold_CI_high"]}', "p_hypergeom": st["p_hypergeom"],
                     "expected_matched": round(null.mean(), 1), "fold_vs_matched": round(st["observed"] / null.mean(), 3) if null.mean() else np.nan,
                     "matched_95pct_range": f"{np.percentile(null, 2.5):.0f}-{np.percentile(null, 97.5):.0f}",
                     "empirical_p_matched": U.empirical_p(null, st["observed"]),
                     "hubs_in_trait": len(hubs & genes), "hub_genes": ", ".join(sorted(hubs & genes))})
        print(f"  {trait}: {len(genes)} PC genes; overlap {st['observed']} (uniform exp {st['expected']}, "
              f"matched exp {null.mean():.1f}); fold uniform {st['fold']}, fold matched {st['observed']/max(null.mean(),1e-9):.2f}")
        for h in sorted(hubs):
            hub_rows.append({"trait": trait, "hub": h, "in_trait_set": h in genes})

    panel = pd.DataFrame(rows)
    U.save(panel, "R05_trait_panel.csv")
    U.save(pd.DataFrame(hub_rows).pivot(index="hub", columns="trait", values="in_trait_set").reset_index(),
           "R05_hub_replication.csv")
    print(panel.drop(columns=["hub_genes"]).to_string(index=False))

    # ----- how dependent is metabolic syndrome on the discovery traits? ------
    mets = trait_sets["metabolic_syndrome"]
    disc_gwas = {}
    for dis, inc in C.TRAIT_INCLUDE.items():
        disc_gwas[dis], _ = U.gwas_trait_gene_set(gwas, inc, C.EXCLUDE_COMMON, lookup)
    memb = pd.read_csv(f"{C.REV}/R02_disease_sets_protein_coding.csv").set_index("hgnc_symbol")
    in_any_gwas = set().union(*disc_gwas.values()) & pc
    in_any_set = set(memb.index[memb[["hyp", "obesity", "t2d"]].sum(axis=1) > 0])
    in_all_sets = set(memb.index[memb[["hyp", "obesity", "t2d"]].sum(axis=1) == 3])
    pmid_col = "PUBMEDID" if "PUBMEDID" in gwas.columns else None
    shared_studies = np.nan
    if pmid_col:
        mets_pm = set(gwas.loc[U.trait_mask(gwas, C.METS_INCLUDE, C.METS_EXCLUDE), pmid_col])
        disc_pm = set()
        for inc in C.TRAIT_INCLUDE.values():
            disc_pm |= set(gwas.loc[U.trait_mask(gwas, inc, C.EXCLUDE_COMMON), pmid_col])
        shared_studies = f"{len(mets_pm & disc_pm)}/{len(mets_pm)}"
    dep = pd.DataFrame([
        {"quantity": "MetS protein-coding genes (p<5e-8)", "value": len(mets)},
        {"quantity": "... also genome-wide significant for hyp/obesity/T2D in the GWAS Catalog",
         "value": f"{len(mets & in_any_gwas)} ({100*len(mets & in_any_gwas)/max(len(mets),1):.1f}%)"},
        {"quantity": "... in at least one discovery disease set", "value": f"{len(mets & in_any_set)} ({100*len(mets & in_any_set)/max(len(mets),1):.1f}%)"},
        {"quantity": "... in all three discovery sets (i.e. among the shared genes)", "value": f"{len(mets & in_all_sets)}"},
        {"quantity": "MetS GWAS publications that also report a discovery trait (PubMed IDs)", "value": shared_studies},
    ])
    U.save(dep, "R05_mets_dependence.csv")
    print(dep.to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
