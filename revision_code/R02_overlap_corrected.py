"""
R02 - Corrected overlap statistics.

Answers:
  R1-M2, R2-M2  consistent universe and biotype; expected overlap, fold enrichment + 95% CI
  R1-M3(b), R2-M2  study-bias-matched null for the tri-disease overlap
  R2-M1         breakdown of each disease set by evidence route
  R2-minor-10 / Fig 2 vs Table 2 harmonisation (all counts now protein-coding)

Outputs (results/revision):
  R02_evidence_route_breakdown.csv   -> new Table 1 (replaces old Table 1)
  R02_overlap_table.csv              -> new Table 2
  R02_matched_null_triple.csv        -> text / supplementary table
  R02_disease_sets_protein_coding.csv (gene x disease membership; used by later scripts)
"""
import sys

import numpy as np
import pandas as pd

import rev_config as C
import rev_utils as U


def disease_sets(masters, pc, ot_threshold=C.OT_SCORE):
    sets, flags = {}, {}
    for dis, df in masters.items():
        f = U.source_flags(df, ot_threshold)
        f = f[f["hgnc_symbol"].isin(pc)]
        flags[dis] = f
        sets[dis] = set(f.loc[f["gwas"] | f["phegeni"] | f["ot"], "hgnc_symbol"])
    return sets, flags


def route_breakdown(masters, pc):
    rows = []
    for dis, df in masters.items():
        f_all = U.source_flags(df)
        for label, f in (("all biotypes", f_all), ("protein-coding", f_all[f_all["hgnc_symbol"].isin(pc)])):
            gen = f["gwas"] | f["phegeni"]
            ot = f["ot"]
            rows.append({"disease": dis, "biotype": label,
                         "unfiltered": len(f),
                         "genetic_only (GWAS/PheGenI p<5e-8, OT<0.1)": int((gen & ~ot).sum()),
                         "OT_only (globalScore>=0.1, no p<5e-8)": int((~gen & ot).sum()),
                         "both": int((gen & ot).sum()),
                         "total_filtered": int((gen | ot).sum()),
                         "pct_of_protein_coding_genome": round(100 * (gen | ot).sum() / len(pc), 1) if label == "protein-coding" else np.nan})
    return pd.DataFrame(rows)


def overlap_table(sets, universes):
    rows = []
    H, O, T = sets["hyp"], sets["obesity"], sets["t2d"]
    for uname, U_ in universes.items():
        comps = [("Hypertension vs Obesity", H, O), ("Hypertension vs T2D", H, T),
                 ("Obesity vs T2D", O, T), ("(Hyp ∩ Obesity) vs T2D", H & O, T)]
        for name, a, b in comps:
            r = U.overlap_stats(a, b, U_)
            r.update({"universe": uname, "comparison": name})
            rows.append(r)
        # three-way expectation under full independence
        N = len(U_)
        h, o, t = (len(x & U_) for x in (H, O, T))
        k3 = len(H & O & T & U_)
        rows.append({"universe": uname, "comparison": "Three-way (independence: N·pH·pO·pT)",
                     "N_universe": N, "set_A": np.nan, "set_B": np.nan, "observed": k3,
                     "expected": round(N * (h / N) * (o / N) * (t / N), 1),
                     "fold": round(k3 / (N * (h / N) * (o / N) * (t / N)), 3)})
    df = pd.DataFrame(rows)
    for un in df["universe"].unique():  # BH across the four tests within each universe
        m = df["p_hypergeom"].notna() & (df["universe"] == un)
        df.loc[m, "p_FDR_BH"] = U.bh(df.loc[m, "p_hypergeom"])
    cols = ["universe", "comparison", "N_universe", "set_A", "set_B", "observed", "expected",
            "fold", "fold_CI_low", "fold_CI_high", "p_hypergeom", "p_FDR_BH"]
    return df[cols]


def within_strata_shuffle_index(codes, rng):
    base = np.argsort(codes, kind="stable")
    order = np.lexsort((rng.random(len(codes)), codes))
    idx = np.empty(len(codes), dtype=int)
    idx[base] = order
    return idx


def matched_null(sets, cov, universe, n_perm, rng):
    """Shuffle each disease's membership independently WITHIN study-bias strata
    (gene length x PubMed count x STRING degree x GWAS records for other traits).
    This keeps how 'well-studied' each disease set is, but breaks any gene-specific
    sharing beyond that. Expected overlap is the covariate-adjusted expectation."""
    genes = [g for g in universe if g in cov.index]
    strata = U.make_strata(cov.loc[genes])
    codes = pd.factorize(strata)[0]
    lab = {d: np.array([g in sets[d] for g in genes]) for d in ("hyp", "obesity", "t2d")}
    obs = {"H∩O": (lab["hyp"] & lab["obesity"]).sum(), "H∩T": (lab["hyp"] & lab["t2d"]).sum(),
           "O∩T": (lab["obesity"] & lab["t2d"]).sum(),
           "H∩O∩T": (lab["hyp"] & lab["obesity"] & lab["t2d"]).sum()}
    null = {k: np.empty(n_perm) for k in obs}
    for i in range(n_perm):
        p = {d: lab[d][within_strata_shuffle_index(codes, rng)] for d in lab}
        null["H∩O"][i] = (p["hyp"] & p["obesity"]).sum()
        null["H∩T"][i] = (p["hyp"] & p["t2d"]).sum()
        null["O∩T"][i] = (p["obesity"] & p["t2d"]).sum()
        null["H∩O∩T"][i] = (p["hyp"] & p["obesity"] & p["t2d"]).sum()
    rows = []
    for k in obs:
        rows.append({"overlap": k, "observed": int(obs[k]), "matched_expected_mean": round(null[k].mean(), 1),
                     "matched_null_2.5%": np.percentile(null[k], 2.5), "matched_null_97.5%": np.percentile(null[k], 97.5),
                     "fold_vs_matched": round(obs[k] / null[k].mean(), 3),
                     "z": round((obs[k] - null[k].mean()) / null[k].std(ddof=1), 2) if null[k].std() > 0 else np.nan,
                     "empirical_p": U.empirical_p(null[k], obs[k]), "n_perm": n_perm, "n_strata": int(codes.max() + 1)})
    return pd.DataFrame(rows)


def main():
    rng = np.random.default_rng(C.SEED)
    cov = U.load_covariates()
    pc = set(cov.index)
    masters = U.load_masters()

    print("[R02] evidence-route breakdown")
    rb = route_breakdown(masters, pc)
    U.save(rb, "R02_evidence_route_breakdown.csv")
    print(rb.to_string(index=False))

    sets, _ = disease_sets(masters, pc)
    universes = {"all protein-coding genes": pc,
                 "protein-coding genes with any evidence": set(cov.index[cov["in_evidence_universe"]])}
    print("\n[R02] corrected overlap table")
    ot = overlap_table(sets, universes)
    U.save(ot, "R02_overlap_table.csv")
    print(ot.to_string(index=False))

    shared = sets["hyp"] & sets["obesity"] & sets["t2d"]
    old = set(pd.read_csv(C.SHARED_690)["hgnc_symbol"])
    print(f"\n  tri-disease protein-coding set recomputed here: {len(shared)} "
          f"(original 690; identical genes: {len(shared & old)})")

    memb = pd.DataFrame({"hgnc_symbol": sorted(pc)})
    for d in sets:
        memb[d] = memb["hgnc_symbol"].isin(sets[d]).astype(int)
    U.save(memb, "R02_disease_sets_protein_coding.csv")

    print(f"\n[R02] study-bias-matched null ({C.N_PERM} permutations)")
    for uname, U_ in universes.items():
        mn = matched_null(sets, cov, U_, C.N_PERM, rng)
        mn.insert(0, "universe", uname)
        U.save(mn, f"R02_matched_null_triple_{'all' if 'all' in uname else 'evidence'}.csv")
        print(mn.to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
