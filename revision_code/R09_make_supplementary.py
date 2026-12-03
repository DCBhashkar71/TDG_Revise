"""
R09 - Build the supplementary workbook the reviewers could not find.

Answers R2-minor-2 (690-gene ranked list and 230-drug table missing from the
submission) and collects every revision table into one Excel file:
    results/revision/Supplementary_Tables_RINENG-D-26-25189.xlsx
Upload this file (not the LaTeX class files) as Supplementary Material.
"""
import os
import sys

import pandas as pd

import rev_config as C

SHEETS = [
    ("S1_shared_690_ranked", C.SHARED_RANKED),
    ("S2_multi_target_drugs_230", os.path.join(C.TABLES, "multi_target_drugs.csv")),
    ("S3_evidence_routes", os.path.join(C.REV, "R02_evidence_route_breakdown.csv")),
    ("S4_overlap_corrected", os.path.join(C.REV, "R02_overlap_table.csv")),
    ("S5_matched_null_overlap", os.path.join(C.REV, "R02_matched_null_triple_all.csv")),
    ("S6_sensitivity_filters", os.path.join(C.REV, "R03_sensitivity_summary.csv")),
    ("S7_sensitivity_gene_sets", os.path.join(C.REV, "R03_gene_sets_by_scenario.csv")),
    ("S8_table4_corrected", os.path.join(C.REV, "R04_table4_corrected.csv")),
    ("S9_network_null", os.path.join(C.REV, "R04_network_null.csv")),
    ("S10_mcode_vs_lcc", os.path.join(C.REV, "R04_mcode_vs_lcc.csv")),
    ("S11_hub_bias_propagation", os.path.join(C.REV, "R04_hub_bias_and_propagation.csv")),
    ("S12_trait_panel", os.path.join(C.REV, "R05_trait_panel.csv")),
    ("S13_mets_dependence", os.path.join(C.REV, "R05_mets_dependence.csv")),
    ("S14_ml_leave_one_source", os.path.join(C.REV, "R06_task_A_leave_one_source_out.csv")),
    ("S15_ml_heldout_traits", os.path.join(C.REV, "R06_task_B_heldout_traits.csv")),
    ("S16_expression_set_tests", os.path.join(C.REV, "R07_expression_gene_set_tests.csv")),
    ("S17_hub_direction", os.path.join(C.REV, "R07_hub_direction_all_datasets.csv")),
    ("S18_cell_composition", os.path.join(C.REV, "R07_cell_composition_markers.csv")),
    ("S19_mirna_expectation", os.path.join(C.REV, "R08_mirna_expectation.csv")),
    ("S20_drug_filter_cascade", os.path.join(C.REV, "R08_polypharmacology_filter_cascade.csv")),
    ("S21_drugs_filtered", os.path.join(C.REV, "R08_polypharmacology_filtered.csv")),
    ("S22_hub_druggability", os.path.join(C.REV, "R08_hub_druggability_filtered.csv")),
]


def main():
    out = os.path.join(C.REV, "Supplementary_Tables_RINENG-D-26-25189.xlsx")
    with pd.ExcelWriter(out) as xw:
        index = []
        for sheet, path in SHEETS:
            if os.path.exists(path):
                df = pd.read_csv(path)
                df.to_excel(xw, sheet_name=sheet[:31], index=False)
                index.append({"sheet": sheet, "rows": len(df), "source": os.path.basename(path)})
            else:
                index.append({"sheet": sheet, "rows": "MISSING", "source": os.path.basename(path)})
        pd.DataFrame(index).to_excel(xw, sheet_name="README", index=False)
    print(pd.DataFrame(index).to_string(index=False))
    print(f"\nWrote {out}")


if __name__ == "__main__":
    sys.exit(main())
