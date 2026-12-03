"""
R01 - Gene universe and gene-level study-bias covariates.

Answers: R1-M2 / R2-M2 (consistent protein-coding universe and biotype),
         R1-M3 / R2-M2 (covariates for matched permutation nulls).

Produces results/revision/gene_covariates.csv with one row per human
protein-coding gene:
    hgnc_symbol, entrez_id, gene_length, log_length,
    pubmed_count, log_pubmed, string_degree, gwas_other_traits,
    in_evidence_universe (gene appears in any of the 9 source tables, unfiltered)

Downloads (once, into data/external):
    STRING v12 human links + info  (~130 MB)
    NCBI gene2pubmed               (~250 MB)
If a download fails behind a firewall, download the files in a browser
from the URLs in rev_config.py and put them in data/external.
"""
import os
import sys

import numpy as np
import pandas as pd
import requests

import rev_config as C
import rev_utils as U


def download(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        print(f"  already present: {path}")
        return
    print(f"  downloading {url}")
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(path + ".part", "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    os.replace(path + ".part", path)


def protein_coding_genes():
    """All human protein-coding genes from mygene.info (same source and field,
    type_of_gene, that the original pipeline used for the 908 -> 690 step)."""
    cache = os.path.join(C.EXTERNAL, "mygene_protein_coding.csv")
    if os.path.exists(cache):
        return pd.read_csv(cache)
    import mygene
    mg = mygene.MyGeneInfo()
    res = mg.query("type_of_gene:protein-coding", species="human", fetch_all=True,
                   fields="symbol,entrezgene,genomic_pos")
    rows = []
    for h in res:
        gp = h.get("genomic_pos")
        if isinstance(gp, list):  # keep the primary-assembly chromosome entry
            gp = next((x for x in gp if str(x.get("chr")) in [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]), gp[0])
        length = (gp["end"] - gp["start"] + 1) if isinstance(gp, dict) and "start" in gp else np.nan
        rows.append({"hgnc_symbol": h.get("symbol"), "entrez_id": h.get("entrezgene"), "gene_length": length})
    df = pd.DataFrame(rows).dropna(subset=["hgnc_symbol"]).drop_duplicates("hgnc_symbol")
    df.to_csv(cache, index=False)
    return df


def pubmed_counts():
    counts = {}
    for chunk in pd.read_csv(C.GENE2PUBMED, sep="\t", compression="gzip", chunksize=2_000_000,
                             names=["tax_id", "GeneID", "PubMed_ID"], header=0):
        chunk = chunk[chunk["tax_id"] == 9606]
        for gid, n in chunk.groupby("GeneID").size().items():
            counts[gid] = counts.get(gid, 0) + n
    return pd.Series(counts, name="pubmed_count")


def gwas_other_trait_counts(lookup):
    """Number of GWAS Catalog records mapped to each gene for traits OTHER than the
    three discovery traits and the held-out traits in rev_config.HELDOUT_TRAITS (a measure of how often a locus
    is reported in GWAS in general, independent of the labels being tested)."""
    gwas = U.load_gwas()
    disc = np.zeros(len(gwas), dtype=bool)
    # exclude the discovery traits AND every held-out trait used later as a label,
    # so the covariate never contains the outcome it is used to adjust for
    for inc in list(C.TRAIT_INCLUDE.values()) + [t["include"] for t in C.HELDOUT_TRAITS.values()]:
        disc |= U.trait_mask(gwas, inc).to_numpy()
    other = gwas.loc[~disc, ["MAPPED_GENE"]].dropna()
    g = other["MAPPED_GENE"].astype(str).str.split(r",\s*|\s+-\s+|\s+x\s+|;\s*").explode().str.strip()
    g = g[g != ""].map(lookup).dropna()
    return g.value_counts().rename("gwas_other_traits")


def evidence_universe(lookup):
    """Every gene that received any evidence (any p-value / score) in any of the
    nine source tables for the three diseases - i.e. genes that 'could have been
    selected'. Built from the unfiltered master tables."""
    genes = set()
    for df in U.load_masters().values():
        genes |= set(df["hgnc_symbol"].dropna())
    return genes


def main():
    print("[R01] downloading external resources")
    download(C.STRING_INFO_URL, C.STRING_INFO)
    download(C.STRING_LINKS_URL, C.STRING_LINKS)
    download(C.GENE2PUBMED_URL, C.GENE2PUBMED)

    lookup = U.load_symbol_lookup()
    print("[R01] protein-coding gene list (mygene.info)")
    pc = protein_coding_genes()
    print(f"  protein-coding genes: {len(pc)}")

    print("[R01] PubMed counts")
    pm = pubmed_counts()
    pc["pubmed_count"] = pd.to_numeric(pc["entrez_id"], errors="coerce").map(pm).fillna(0)

    print("[R01] STRING genome-wide degree")
    G = U.load_string_graph()
    deg = dict(G.degree())
    pc["string_degree"] = pc["hgnc_symbol"].map(deg).fillna(0)
    pc["in_string"] = pc["hgnc_symbol"].isin(set(G.nodes()))

    print("[R01] GWAS Catalog records for other traits")
    pc["gwas_other_traits"] = pc["hgnc_symbol"].map(gwas_other_trait_counts(lookup)).fillna(0)

    pc["gene_length"] = pc["gene_length"].fillna(pc["gene_length"].median())
    pc["log_length"] = np.log10(pc["gene_length"])
    pc["log_pubmed"] = np.log10(pc["pubmed_count"] + 1)
    pc["in_evidence_universe"] = pc["hgnc_symbol"].isin(evidence_universe(lookup))

    U.save(pc, "gene_covariates.csv")
    print(pc.describe().T.round(2))
    print(f"  genes in evidence universe (protein-coding): {pc['in_evidence_universe'].sum()}")

    # Quick look at the study-bias question (R1-M3): are the 690 shared genes and
    # the 17 hubs more studied than other protein-coding genes?
    shared = set(pd.read_csv(C.SHARED_690)["hgnc_symbol"])
    hubs = set(pd.read_csv(C.HUBS_17)["gene_symbol"])
    pc["group"] = np.where(pc["hgnc_symbol"].isin(hubs), "17 hubs",
                   np.where(pc["hgnc_symbol"].isin(shared), "690 shared (non-hub)",
                   np.where(pc["in_evidence_universe"], "other candidate genes", "no evidence")))
    summ = pc.groupby("group")[["gene_length", "pubmed_count", "string_degree", "gwas_other_traits"]].median()
    summ["n"] = pc.groupby("group").size()
    U.save(summ.reset_index(), "R01_study_bias_medians.csv")
    print(summ)


if __name__ == "__main__":
    sys.exit(main())
