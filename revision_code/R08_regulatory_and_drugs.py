"""
R08 - Regulatory-layer expectations, PPARG clarification and a filtered,
      mechanism-based drug analysis.

Answers:
  R1-minor-5   background expectation / fold for microRNAs regulating >50 shared genes
  R1-minor-4   which gene set each PPARG regulator statistic refers to (Table 8 vs text)
  R2-minor-3   troglitazone withdrawn; cytotoxics dominate; repeat polypharmacology with
               approved, non-withdrawn agents with a defined molecular mechanism on the hub gene
  R1-Discussion "translational claims" (DGIdb record != druggability)

Uses the ChEMBL REST API (no key needed). Results are cached in
data/external/chembl_cache.json so reruns are fast.

Outputs:
  R08_mirna_expectation.csv, R08_pparg_rows.csv
  R08_drug_annotation.csv, R08_polypharmacology_filter_cascade.csv,
  R08_polypharmacology_filtered.csv, R08_hub_druggability_filtered.csv
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import requests

import rev_config as C
import rev_utils as U

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
CACHE = os.path.join(C.EXTERNAL, "chembl_cache.json")


# ---------------------------------------------------------------- regulatory
def library_universe(name):
    try:
        import gseapy as gp
        lib = gp.get_library(name=name, organism="Human")
        return set(g for genes in lib.values() for g in genes)
    except Exception as e:  # noqa
        print(f"  could not download {name} from Enrichr ({e}); using 20,000 as background")
        return None


def regulatory():
    shared = set(pd.read_csv(C.SHARED_690)["hgnc_symbol"])
    hubs = set(pd.read_csv(C.HUBS_17)["gene_symbol"])
    out = []
    for label, path, genes in (("shared_690", C.REG_SHARED, shared), ("hub_17", C.REG_HUB, hubs)):
        df = pd.read_csv(path)
        for lib in df["Gene_set"].unique():
            uni = library_universe(lib)
            n_in = len(genes & uni) if uni else len(genes)
            N = len(uni) if uni else 20000
            sub = df[df["Gene_set"] == lib].copy()
            kk = sub["Overlap"].str.split("/", expand=True).astype(int)
            sub["k_observed"], sub["term_size"] = kk[0], kk[1]
            sub["input_genes_in_library"] = n_in
            sub["library_universe"] = N
            sub["expected"] = (sub["term_size"] * n_in / N).round(1)
            sub["fold"] = (sub["k_observed"] / sub["expected"]).round(2)
            sub["input_set"] = label
            out.append(sub)
    reg = pd.concat(out)
    cols = ["input_set", "Gene_set", "Term", "k_observed", "term_size", "input_genes_in_library",
            "library_universe", "expected", "fold", "P-value", "Adjusted P-value"]
    mir = reg[(reg["Gene_set"].str.contains("miR", case=False)) &
              ((reg["k_observed"] > 50) | (reg["Adjusted P-value"] < 0.05))][cols]
    U.save(mir.sort_values(["input_set", "k_observed"], ascending=[True, False]), "R08_mirna_expectation.csv")
    print(mir[mir["k_observed"] > 50].to_string(index=False))
    pp = reg[reg["Term"].str.upper().str.startswith("PPARG")][cols + ["Genes"]]
    U.save(pp, "R08_pparg_rows.csv")
    print("\nPPARG as regulator - which statistic belongs to which input set:")
    print(pp.to_string(index=False))


# ---------------------------------------------------------------- ChEMBL
def load_cache():
    if os.path.exists(CACHE):
        with open(CACHE) as fh:
            return json.load(fh)
    return {}


def get(url, cache, params=None):
    key = url + json.dumps(params or {}, sort_keys=True)
    if key in cache:
        return cache[key]
    for attempt in range(3):
        try:
            r = requests.get(url, params=params, timeout=60, headers={"Accept": "application/json"})
            if r.status_code == 200:
                cache[key] = r.json()
                time.sleep(0.15)
                return cache[key]
            if r.status_code == 404:
                cache[key] = None
                return None
        except requests.RequestException:
            time.sleep(2)
    return None


def target_symbols(tid, cache):
    t = get(f"{CHEMBL}/target/{tid}.json", cache)
    syms = set()
    if t:
        for comp in t.get("target_components", []) or []:
            for s in comp.get("target_component_synonyms", []) or []:
                if s.get("syn_type") == "GENE_SYMBOL":
                    syms.add(s["component_synonym"].upper())
    return syms


def annotate_drug(name, cache):
    res = get(f"{CHEMBL}/molecule.json", cache, {"pref_name__iexact": name, "limit": 5})
    mols = (res or {}).get("molecules", [])
    if not mols:
        res = get(f"{CHEMBL}/molecule/search.json", cache, {"q": name, "limit": 1})
        mols = (res or {}).get("molecules", [])
    if not mols:
        return {"drug": name, "chembl_id": None}
    m = mols[0]
    cid = m["molecule_chembl_id"]
    # salt forms (e.g. DOXORUBICIN HYDROCHLORIDE) carry no ATC code / mechanism in ChEMBL;
    # those annotations sit on the parent molecule, so query both
    pid = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id") or cid
    ids = [cid] if pid == cid else [cid, pid]
    atc, wtypes, tsyms, withdrawn, phase = [], set(), set(), bool(m.get("withdrawn_flag")), m.get("max_phase")
    for x in ids:
        mx = m if x == cid else get(f"{CHEMBL}/molecule/{x}.json", cache) or {}
        atc += mx.get("atc_classifications") or []
        withdrawn = withdrawn or bool(mx.get("withdrawn_flag"))
        if x != cid and mx.get("max_phase") is not None:
            phase = mx.get("max_phase")
        warn = get(f"{CHEMBL}/drug_warning.json", cache, {"molecule_chembl_id": x, "limit": 50})
        wtypes |= {w.get("warning_type") for w in (warn or {}).get("drug_warnings", [])}
        mech = get(f"{CHEMBL}/mechanism.json", cache, {"molecule_chembl_id": x, "limit": 100})
        for mm in (mech or {}).get("mechanisms", []):
            if mm.get("target_chembl_id"):
                tsyms |= target_symbols(mm["target_chembl_id"], cache)
    atc = sorted(set(atc))
    return {"drug": name, "chembl_id": cid, "parent_chembl_id": pid, "pref_name": m.get("pref_name"),
            "max_phase": phase,
            "withdrawn": withdrawn or ("Withdrawn" in wtypes),
            "atc_codes": ";".join(atc),
            "antineoplastic_ATC_L01": any(a.startswith("L01") for a in atc),
            "mechanism_target_symbols": ";".join(sorted(tsyms))}


def drugs():
    if not os.path.exists(C.DGIDB_HUB):
        print(f"[R08] {C.DGIDB_HUB} not found - run notebook 08 first; drug analysis skipped")
        return
    dg = pd.read_csv(C.DGIDB_HUB)
    dg["drug_u"] = dg["drug"].str.upper().str.strip()
    approved = dg[dg["fda_approved"] == True]  # noqa: E712
    names = sorted(approved["drug_u"].unique())
    print(f"\n[R08] annotating {len(names)} DGIdb-approved drugs with ChEMBL (cached)")
    cache = load_cache()
    ann = []
    for i, n in enumerate(names):
        ann.append(annotate_drug(n, cache))
        if i % 50 == 0:
            with open(CACHE, "w") as fh:
                json.dump(cache, fh)
            print(f"  {i}/{len(names)}")
    with open(CACHE, "w") as fh:
        json.dump(cache, fh)
    ann = pd.DataFrame(ann)
    U.save(ann, "R08_drug_annotation.csv")

    # oncology agents: ATC L01 (antineoplastic) or L02 (endocrine cancer therapy), plus a curated
    # list for agents whose ChEMBL record carries no ATC code
    ONCO_NO_ATC = (r"TAXEL|RIBOCICLIB|PALBOCICLIB|ABEMACICLIB|CAMPTOTHECIN|IRINOTECAN|TOPOTECAN|SAPANISERTIB|"
                   r"DORDAVIPRONE|FENRETINIDE|ABIRATERONE|PLATIN|RUBICIN|TINIB\b|INAVOLISIB|MAB VEDOTIN|"
                   r"FLUOROURACIL|GEMCITABINE|METHOTREXATE|ETOPOSIDE|VINCRISTINE|VINBLASTINE|BORTEZOMIB|LENALIDOMIDE|"
                   r"THALIDOMIDE|POMALIDOMIDE|ENZALUTAMIDE|BICALUTAMIDE|ANASTROZOLE|LETROZOLE|EXEMESTANE")
    ann["oncology"] = (ann["atc_codes"].fillna("").str.contains(r"(^|;)L0[12]")
                       | ann["drug"].str.contains(ONCO_NO_ATC, regex=True, na=False))
    ann["chembl_phase4"] = pd.to_numeric(ann["max_phase"], errors="coerce") >= 4
    U.save(ann, "R08_drug_annotation.csv")
    a = ann.set_index("drug")
    dg["withdrawn"] = dg["drug_u"].map(a["withdrawn"]).fillna(False).astype(bool)
    dg["antineoplastic"] = dg["drug_u"].map(a["oncology"]).fillna(False).astype(bool)
    # "approved" = DGIdb approval flag AND ChEMBL max_phase 4 (removes investigational agents
    # that DGIdb flags as approved)
    dg["fda_approved"] = (dg["fda_approved"] == True) & dg["drug_u"].map(a["chembl_phase4"]).fillna(False).astype(bool)  # noqa: E712
    dg["mech_targets"] = dg["drug_u"].map(a["mechanism_target_symbols"]).fillna("")
    dg["mechanism_on_this_hub"] = [g.upper() in set(t.split(";")) for g, t in zip(dg["gene"], dg["mech_targets"])]

    levels = [
        ("1. all DGIdb interactions", dg),
        ("2. approved (DGIdb flag + ChEMBL phase 4)", dg[dg["fda_approved"] == True]),  # noqa: E712
        ("3. + not withdrawn (ChEMBL)", dg[(dg["fda_approved"] == True) & ~dg["withdrawn"]]),  # noqa: E712
        ("4. + not oncology (ATC L01/L02 or curated)", dg[(dg["fda_approved"] == True) & ~dg["withdrawn"] & ~dg["antineoplastic"]]),  # noqa: E712
        ("5. + ChEMBL mechanism of action on the hub gene", dg[(dg["fda_approved"] == True) & ~dg["withdrawn"] &  # noqa: E712
                                                               ~dg["antineoplastic"] & dg["mechanism_on_this_hub"]]),
    ]
    rows, final = [], None
    for name, sub in levels:
        per_drug = sub.groupby("drug_u")["gene"].nunique()
        rows.append({"filter_level": name, "interactions": len(sub), "unique_drugs": sub["drug_u"].nunique(),
                     "hub_genes_with_any_drug": sub["gene"].nunique(),
                     "drugs_hitting_>=2_hubs": int((per_drug >= 2).sum())})
        final = sub
    casc = pd.DataFrame(rows)
    U.save(casc, "R08_polypharmacology_filter_cascade.csv")
    print(casc.to_string(index=False))

    lvl4 = levels[3][1]
    poly = (lvl4.groupby("drug_u").agg(n_hubs_DGIdb=("gene", "nunique"),
                                         hubs_DGIdb=("gene", lambda x: ", ".join(sorted(set(x)))),
                                         n_hubs_mechanism=("mechanism_on_this_hub", "sum"))
            .sort_values("n_hubs_DGIdb", ascending=False))
    poly = poly[poly["n_hubs_DGIdb"] >= 2]
    U.save(poly.reset_index(), "R08_polypharmacology_filtered.csv")
    hubd = final.groupby("gene").agg(n_mechanism_drugs=("drug_u", "nunique"),
                                       drugs=("drug_u", lambda x: ", ".join(sorted(set(x))[:15])))
    hubs = pd.read_csv(C.HUBS_17)["gene_symbol"]
    hubd = hubd.reindex(hubs).fillna({"n_mechanism_drugs": 0, "drugs": ""})
    U.save(hubd.reset_index().rename(columns={"index": "gene"}), "R08_hub_druggability_filtered.csv")
    print(hubd.to_string())
    tro = ann[ann["drug"].str.contains("TROGLITAZONE", na=False)]
    if len(tro):
        print("\nTroglitazone annotation:", tro.to_dict("records"))


def main():
    print("[R08] regulatory expectations")
    regulatory()
    drugs()


if __name__ == "__main__":
    sys.exit(main())
