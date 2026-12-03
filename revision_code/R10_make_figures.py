"""
R10 - Revised figures, drawn from the results/revision outputs (R02-R08).

Saves PNG (300 dpi) + PDF into results/revision/figures/:
  Fig2_venn_protein_coding        replaces Fig 2 (908 -> protein-coding counts, matches Table 2)  [R2-M2]
  Fig3_overlap_fold_CI            replaces Fig 3 (-log10 p -> fold enrichment with 95% CI, uniform vs matched null) [R1-M2/M3, R2-M2]
  Fig4_lcc_hub_labels             replaces Fig 4 (hub labels with leader lines, no overlap) [R2-minor-6]
  Fig5_network_null               replaces Fig 5 (matched random induced STRING networks, modularity) [R1-M5]
  Fig10_hub_direction_heatmap     replaces Fig 10 (all 3 cohorts, direction of change) [R1-M7]
  Fig11_ml_redesigned             replaces Fig 11 (held-out-trait task vs bias-only baseline; leave-one-source-out) [R1-M1]
  Fig13_drug_filter_cascade       replaces Fig 13 (DGIdb -> approved -> not withdrawn -> non-cytotoxic -> mechanism) [R2-minor-3]
  Fig15_expression_set_tests      replaces Fig 15 (correlation-aware tests per cohort + meta; no pooled binomial) [R1-M6]
  Fig16_trait_panel               replaces Fig 16 (MetS / CAD / negative controls, uniform vs matched fold) [R1-M3/M4]
  FigS1_sensitivity_filters       new supplementary figure (R03) [R2-M1]
  FigS2_hub_study_bias            new supplementary figure (R04) [R1-M3/M5]
Figures 1, 6, 7, 8, 9, 12 and 14 do not need re-drawing (see README; Fig 1 needs text edits only,
Fig 12 SHAP moves to the supplement as a descriptive plot).
"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

import rev_config as C

R = lambda f: os.path.join(C.REV, f)  # noqa: E731
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.bbox": "tight", "font.family": "DejaVu Sans"})
C_OBS, C_NULL, C_ALT, C_GREY = "#C0392B", "#7F8C8D", "#2E86C1", "#BDC3C7"


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(C.REV_FIG, f"{name}.{ext}"), dpi=300)
    plt.close(fig)
    print("  saved", name)


def ci(s):
    lo, hi = str(s).split("-")[:2]
    return float(lo), float(hi)


def run(fn):
    try:
        fn()
    except Exception as e:  # keep going if one input is missing
        print(f"  !! {fn.__name__} skipped: {type(e).__name__}: {e}")


# ------------------------------------------------------------------ Fig 2
def fig2():
    from matplotlib_venn import venn3
    m = pd.read_csv(R("R02_disease_sets_protein_coding.csv")).set_index("hgnc_symbol")
    s = [set(m.index[m[c] == 1]) for c in ("hyp", "obesity", "t2d")]
    fig, ax = plt.subplots(figsize=(5, 4.5))
    v = venn3(s, set_labels=(f"Hypertension\n(n={len(s[0]):,})", f"Obesity\n(n={len(s[1]):,})", f"Type 2 diabetes\n(n={len(s[2]):,})"),
              set_colors=("#E74C3C", "#3498DB", "#27AE60"), alpha=0.45, ax=ax)
    ax.set_title("Significance-filtered protein-coding genes", fontsize=10)
    save(fig, "Fig2_venn_protein_coding")


# ------------------------------------------------------------------ Fig 3
def fig3():
    t = pd.read_csv(R("R02_overlap_table.csv"))
    t = t[(t["universe"] == "all protein-coding genes") & t["fold_CI_low"].notna()]
    mn = pd.read_csv(R("R02_matched_null_triple_all.csv"))
    names = {"H∩O": "Hypertension vs Obesity", "H∩T": "Hypertension vs T2D", "O∩T": "Obesity vs T2D", "H∩O∩T": "(Hyp ∩ Obesity) vs T2D"}
    mn["comparison"] = mn["overlap"].map(names)
    fig, ax = plt.subplots(figsize=(6.2, 3))
    y = np.arange(len(t))
    ax.errorbar(t["fold"], y + 0.15, xerr=[t["fold"] - t["fold_CI_low"], t["fold_CI_high"] - t["fold"]],
                fmt="o", color=C_ALT, capsize=3, label="vs uniform null (hypergeometric)")
    mm = mn.set_index("comparison").reindex(t["comparison"])
    lo = mm["observed"] / mm["matched_null_97.5%"]
    hi = mm["observed"] / mm["matched_null_2.5%"]
    ax.errorbar(mm["fold_vs_matched"], y - 0.15, xerr=[mm["fold_vs_matched"] - lo, hi - mm["fold_vs_matched"]],
                fmt="s", color=C_OBS, capsize=3, label="vs study-bias-matched null")
    for yi, (o, e) in enumerate(zip(t["observed"], t["expected"])):
        ax.annotate(f"obs {o:,} / exp {e:,.0f}", (1.0, yi), xycoords=("axes fraction", "data"),
                    xytext=(5, 0), textcoords="offset points", va="center", fontsize=7, color="#555")
    ax.axvline(1, color=C_NULL, ls="--", lw=1)
    ax.set_yticks(y, t["comparison"])
    ax.invert_yaxis()
    ax.set_xlabel("Fold enrichment (observed / expected), 95% CI")
    ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    save(fig, "Fig3_overlap_fold_CI")


# ------------------------------------------------------------------ Fig 4
def fig4():
    from R04_network_null_and_hubs import cytoscape_graph
    G, _, _ = cytoscape_graph(C.LCC_EDGES)
    G = G.subgraph(max(nx.connected_components(G), key=len)).copy()
    hubs = set(pd.read_csv(C.HUBS_17)["gene_symbol"]) & set(G)
    pos = nx.spring_layout(G, seed=C.SEED, k=0.18, iterations=200)
    P = np.array(list(pos.values()))
    c = P.mean(0)
    rad = np.abs(P - c).max() * 1.25
    fig, ax = plt.subplots(figsize=(8, 8))
    nx.draw_networkx_edges(G, pos, ax=ax, edge_color="#D5D8DC", width=0.4)
    others = [n for n in G if n not in hubs]
    nx.draw_networkx_nodes(G, pos, nodelist=others, node_size=12, node_color="#5DADE2", ax=ax, linewidths=0)
    nx.draw_networkx_nodes(G, pos, nodelist=list(hubs), node_size=70, node_color=C_OBS, ax=ax,
                           edgecolors="black", linewidths=0.6)
    # labels on an outer ring, sorted by angle, evenly spaced -> never overlap
    ang = {h: np.arctan2(pos[h][1] - c[1], pos[h][0] - c[0]) for h in hubs}
    order = sorted(hubs, key=lambda h: ang[h])
    slots = np.linspace(-np.pi, np.pi, len(order), endpoint=False)
    shift = np.mean(np.array([ang[h] for h in order]) - slots)
    for h, a in zip(order, slots + shift):
        xy = c + rad * np.array([np.cos(a), np.sin(a)])
        ax.annotate(h, pos[h], xytext=xy, fontsize=9, fontweight="bold",
                    ha="left" if np.cos(a) >= 0 else "right", va="center",
                    arrowprops=dict(arrowstyle="-", color="#555", lw=0.6, shrinkA=0, shrinkB=3))
    ax.set_xlim(c[0] - rad * 1.45, c[0] + rad * 1.45)
    ax.set_ylim(c[1] - rad * 1.2, c[1] + rad * 1.2)
    ax.set_aspect("equal")
    ax.axis("off")
    save(fig, "Fig4_lcc_hub_labels")


# ------------------------------------------------------------------ Fig 5
def fig5():
    obs = pd.read_csv(R("R04_network_null.csv"))
    d = pd.read_csv(R("R04_network_null_distributions.csv"))
    metrics = [("lcc_nodes", "LCC size (nodes)"), ("edges", "Edges among shared genes"),
               ("lcc_clustering", "LCC average clustering"), ("lcc_modularity", "LCC modularity (Louvain)")]
    models = d["null_model"].unique()
    cols = [C_GREY, C_ALT]
    fig, axs = plt.subplots(1, 4, figsize=(12, 2.8))
    for ax, (m, lab) in zip(axs, metrics):
        for mod, col in zip(models, cols):
            x = d.loc[d["null_model"] == mod, m].dropna()
            ax.hist(x, bins=30, color=col, alpha=0.7, label=("degree-matched" if "degree-matched" in mod else "degree+length+PubMed+GWAS-matched"))
        o = obs.loc[obs["metric"] == m, "observed"].iloc[0]
        ax.axvline(o, color=C_OBS, lw=2, label="observed")
        zs = obs.loc[obs["metric"] == m, ["z", "empirical_p"]].values
        ax.set_title(f"{lab}\n" + "; ".join(f"z={z:.1f}, p={p:.3g}" for z, p in zs), fontsize=8)
        ax.set_yticks([])
    axs[0].legend(frameon=False, fontsize=7)
    fig.suptitle("Shared-gene STRING network vs networks induced by matched random gene sets", fontsize=10, y=1.05)
    save(fig, "Fig5_network_null")


# ------------------------------------------------------------------ Fig 10
def fig10():
    h = pd.read_csv(R("R07_hub_direction_all_datasets.csv"))
    h = h[h["model"].str.contains("primary")]
    lab = {"GSE27951": "GSE27951\nadipose, T2D", "GSE24752": "GSE24752\nblood, HTN", "GSE75360": "GSE75360\nPBMC, HTN"}
    L = h.pivot_table(index="Gene.symbol", columns="dataset", values="logFC")
    P = h.pivot_table(index="Gene.symbol", columns="dataset", values="P.Value")
    L = L[[c for c in lab if c in L.columns]]
    P = P.reindex_like(L)
    v = np.nanmax(np.abs(L.values))
    fig, ax = plt.subplots(figsize=(3.8, 6))
    im = ax.imshow(L.values, cmap="RdBu_r", vmin=-v, vmax=v, aspect="auto")
    for i in range(L.shape[0]):
        for j in range(L.shape[1]):
            p = P.values[i, j]
            if np.isnan(L.values[i, j]):
                ax.text(j, i, "n/a", ha="center", va="center", fontsize=6, color="#999")
            else:
                ax.text(j, i, f"{L.values[i, j]:.2f}" + ("*" if p < 0.05 else ""), ha="center", va="center", fontsize=7)
    ax.set_xticks(range(L.shape[1]), [lab[c] for c in L.columns], fontsize=7)
    ax.set_yticks(range(L.shape[0]), L.index)
    fig.colorbar(im, ax=ax, label="log2 fold change (disease vs control)", shrink=0.6)
    ax.set_title("Hub genes: direction of change\n(* nominal p < 0.05, unadjusted)", fontsize=9)
    save(fig, "Fig10_hub_direction_heatmap")


# ------------------------------------------------------------------ Fig 11
def fig11():
    b = pd.read_csv(R("R06_task_B_heldout_traits.csv"))
    a = pd.read_csv(R("R06_task_A_leave_one_source_out.csv"))
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.6), gridspec_kw={"width_ratios": [1.6, 1]})
    traits = b["trait"].unique()
    feats = [("bias only", C_GREY), ("evidence", C_ALT), ("evidence + bias", C_OBS)]
    w = 0.26
    for k, (f, col) in enumerate(feats):
        sub = b[b["features"] == f].set_index("trait").reindex(traits)
        cis = np.array([ci(s) for s in sub["AUC_CI"]])
        axs[0].bar(np.arange(len(traits)) + (k - 1) * w, sub["AUC"], w, color=col, label=f,
                   yerr=[sub["AUC"] - cis[:, 0], cis[:, 1] - sub["AUC"]], capsize=2)
    gain = b[b["features"].str.startswith("GAIN")].set_index("trait").reindex(traits)
    for i, t in enumerate(traits):
        axs[0].text(i, 1.01, f"Δ={gain.loc[t, 'AUC']:+.3f}\n[{gain.loc[t, 'AUC_CI']}]", ha="center", fontsize=6.5)
    axs[0].set_xticks(range(len(traits)), [t.replace("_", "\n") for t in traits], fontsize=7)
    axs[0].set_ylim(0.4, 1.1)
    axs[0].axhline(0.5, color=C_NULL, ls="--", lw=0.8)
    axs[0].set_ylabel("Cross-validated AUC (95% CI)")
    axs[0].set_title("(A) Predicting genes of held-out GWAS traits\nΔ = gain of evidence+bias over bias-only", fontsize=9)
    axs[0].legend(frameon=False, fontsize=7, loc="lower left")
    srcs = a["label_source"].unique()
    fA = [("bias only", C_GREY), ("evidence (other 2 sources)", C_ALT), ("evidence + bias", C_OBS)]
    for k, (f, col) in enumerate(fA):
        sub = a[a["features"] == f].set_index("label_source").reindex(srcs)
        cis = np.array([ci(s) for s in sub["AUC_CI"]])
        axs[1].bar(np.arange(len(srcs)) + (k - 1) * w, sub["AUC"], w, color=col, label=f,
                   yerr=[sub["AUC"] - cis[:, 0], cis[:, 1] - sub["AUC"]], capsize=2)
    axs[1].set_xticks(range(len(srcs)), [f"label from\n{s.upper()}" for s in srcs], fontsize=7)
    axs[1].set_ylim(0.4, 1.0)
    axs[1].axhline(0.5, color=C_NULL, ls="--", lw=0.8)
    axs[1].set_title("(B) Leave-one-source-out", fontsize=9)
    axs[1].legend(frameon=False, fontsize=6.5, loc="lower left")
    save(fig, "Fig11_ml_redesigned")


# ------------------------------------------------------------------ Fig 13
def fig13():
    c = pd.read_csv(R("R08_polypharmacology_filter_cascade.csv"))
    h = pd.read_csv(R("R08_hub_druggability_filtered.csv"))
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.4))
    y = np.arange(len(c))
    axs[0].barh(y + 0.2, c["unique_drugs"], 0.4, color=C_ALT, label="unique drugs")
    axs[0].barh(y - 0.2, c["drugs_hitting_>=2_hubs"], 0.4, color=C_OBS, label="drugs hitting ≥2 hubs")
    for yi, (u, m) in enumerate(zip(c["unique_drugs"], c["drugs_hitting_>=2_hubs"])):
        axs[0].text(u, yi + 0.2, f" {u}", va="center", fontsize=7)
        axs[0].text(m, yi - 0.2, f" {m}", va="center", fontsize=7)
    axs[0].set_yticks(y, [re.sub(r"^\d\. ", "", s) for s in c["filter_level"]], fontsize=7)
    axs[0].invert_yaxis()
    axs[0].set_xscale("symlog")
    axs[0].set_title("(A) Effect of successive drug filters", fontsize=9)
    axs[0].legend(frameon=False, fontsize=7)
    gcol = h.columns[0]
    h = h.sort_values("n_mechanism_drugs")
    axs[1].barh(h[gcol], h["n_mechanism_drugs"], color=C_OBS)
    axs[1].set_xlabel("Approved, non-withdrawn, non-oncology drugs\nwith a ChEMBL mechanism on the gene")
    axs[1].set_title("(B) Hub genes with mechanism-based approved drugs", fontsize=9)
    save(fig, "Fig13_drug_filter_cascade")


# ------------------------------------------------------------------ Fig 15
def fig15():
    e = pd.read_csv(R("R07_expression_gene_set_tests.csv"))
    e = e[(e["set"] == "shared") & e["model"].str.contains("primary")]
    meta = pd.read_csv(R("R07_hypertension_meta.csv"))
    tests = [("camera_p_cor_estimated", "CAMERA (directional)"), ("cameraPR_absT_onesided_cor_estimated", "cameraPR on |t|"),
             ("fry_p_mixed_selfcontained", "fry (mixed, self-contained)"), ("perm_p", "label permutation")]
    fig, ax = plt.subplots(figsize=(7.5, 3.2))
    ds = list(e["dataset"]) + ["HTN meta\n(Fisher)"]
    w = 0.2
    cols = [C_GREY, C_OBS, C_ALT, "#F39C12"]
    for k, (col, lab) in enumerate(tests):
        vals = list(-np.log10(e[col].astype(float))) + ([-np.log10(meta["fisher_p"].iloc[0])] if k == 1 else [np.nan])
        ax.bar(np.arange(len(ds)) + (k - 1.5) * w, vals, w, color=cols[k], label=lab)
    ax.axhline(-np.log10(0.05), color="black", ls="--", lw=0.8)
    ax.text(len(ds) - 0.5, -np.log10(0.05), " p = 0.05", va="bottom", fontsize=7)
    ax.set_xticks(range(len(ds)), ds, fontsize=8)
    ax.set_ylabel("−log10 p")
    ax.set_title("Shared-gene set: correlation-aware gene-set tests per cohort (estimated inter-gene correlation)", fontsize=9)
    ax.legend(frameon=False, fontsize=7, ncol=2)
    save(fig, "Fig15_expression_set_tests")


# ------------------------------------------------------------------ Fig 16
def fig16():
    t = pd.read_csv(R("R05_trait_panel.csv"))
    fig, ax = plt.subplots(figsize=(6.5, 3))
    y = np.arange(len(t))
    cu = np.array([ci(s) for s in t["fold_CI"]])
    ax.errorbar(t["fold_uniform"], y + 0.15, xerr=[t["fold_uniform"] - cu[:, 0], cu[:, 1] - t["fold_uniform"]],
                fmt="o", color=C_ALT, capsize=3, label="vs uniform null")
    rng = np.array([[float(x) for x in s.split("-")] for s in t["matched_95pct_range"]])
    lo, hi = t["observed_overlap"] / np.maximum(rng[:, 1], 1), t["observed_overlap"] / np.maximum(rng[:, 0], 1)
    ax.errorbar(t["fold_vs_matched"], y - 0.15, xerr=[t["fold_vs_matched"] - lo, hi - t["fold_vs_matched"]],
                fmt="s", color=C_OBS, capsize=3, label="vs study-bias-matched null")
    for yi, p in enumerate(t["empirical_p_matched"]):
        ax.annotate(f"matched p={p:.3g}", (1.0, yi), xycoords=("axes fraction", "data"), xytext=(5, 0),
                    textcoords="offset points", va="center", fontsize=7, color="#555")
    ax.axvline(1, color=C_NULL, ls="--", lw=1)
    ax.set_yticks(y, [f"{a.replace('_', ' ')}\n({r})" for a, r in zip(t["trait"], t["role"])], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Fold enrichment of the shared genes in trait GWAS genes")
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    save(fig, "Fig16_trait_panel")


# ------------------------------------------------------------------ Supplementary
def figS1():
    s = pd.read_csv(R("R03_sensitivity_summary.csv"))
    fig, axs = plt.subplots(1, 3, figsize=(11, 3))
    lab = s["scenario"].str.replace("_", " ", n=1)
    axs[0].barh(lab, s["tri_disease_genes"], color=C_ALT)
    axs[0].barh(lab, s["in_original_690"], color=C_OBS, alpha=0.8)
    axs[0].set_title("Tri-disease genes (red: also in original set)", fontsize=8)
    axs[1].barh(lab, s["lcc_nodes"], color=C_ALT)
    axs[1].set_title("STRING LCC size", fontsize=8)
    axs[2].barh(lab, s["n_hubs"], color=C_GREY)
    axs[2].barh(lab, s["hubs_shared_with_17"], color=C_OBS)
    axs[2].set_title("Consensus hubs (red: among original 17)", fontsize=8)
    for ax in axs[1:]:
        ax.set_yticklabels([])
    for ax in axs:
        ax.invert_yaxis()
    save(fig, "FigS1_sensitivity_filters")


def figS2():
    d = pd.read_csv(R("R04_hub_bias_and_propagation.csv"))
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
    for ax, ycol, lab in ((axs[0], "degree_in_LCC", "Degree in LCC"), (axs[1], "influence_z_vs_degree_preserving", "Degree-adjusted propagation z")):
        nh = d[~d["is_consensus_hub"]]
        hb = d[d["is_consensus_hub"]]
        ax.scatter(np.log10(nh["pubmed_count"] + 1), nh[ycol], s=8, color=C_GREY)
        ax.scatter(np.log10(hb["pubmed_count"] + 1), hb[ycol], s=25, color=C_OBS)
        for _, r in hb.iterrows():
            ax.annotate(r["gene"], (np.log10(r["pubmed_count"] + 1), r[ycol]), fontsize=6, xytext=(2, 2), textcoords="offset points")
        ax.set_xlabel("log10(PubMed articles + 1)")
        ax.set_ylabel(lab)
    axs[0].set_title("(A) Hub degree tracks publication count", fontsize=9)
    axs[1].set_title("(B) Propagation influence after degree adjustment", fontsize=9)
    save(fig, "FigS2_hub_study_bias")


def main():
    print("[R10] drawing revised figures into", C.REV_FIG)
    for fn in (fig2, fig3, fig4, fig5, fig10, fig11, fig13, fig15, fig16, figS1, figS2):
        run(fn)


if __name__ == "__main__":
    sys.exit(main())
