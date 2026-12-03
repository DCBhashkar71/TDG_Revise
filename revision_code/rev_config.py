"""
Shared configuration for the revision analyses (RINENG-D-26-25189R1).

Edit BASE if your project folder is somewhere else. Every script reads and
writes relative to BASE, using the same folder layout as the original
notebooks (data/raw, data/interim, data/processed, results/tables).
"""
import os

# ------------------------------------------------------------------ paths
BASE = os.environ.get("TRI_BASE", r"C:\tri_disease_project")

RAW = os.path.join(BASE, "data", "raw")
INTERIM = os.path.join(BASE, "data", "interim")
PROCESSED = os.path.join(BASE, "data", "processed")
TABLES = os.path.join(BASE, "results", "tables")

# all new outputs go here, so nothing from the original submission is overwritten
REV = os.path.join(BASE, "results", "revision")
REV_FIG = os.path.join(REV, "figures")
EXTERNAL = os.path.join(BASE, "data", "external")   # STRING, gene2pubmed downloads

for d in (REV, REV_FIG, EXTERNAL, INTERIM):
    os.makedirs(d, exist_ok=True)

# original inputs (produced by notebooks 01-11)
GWAS_ALL = os.path.join(RAW, "gwas_all.tsv")
OT_RAW = {"hyp": os.path.join(RAW, "OT_Hypertension.tsv"),
          "obesity": os.path.join(RAW, "OT_Obesity.tsv"),
          "t2d": os.path.join(RAW, "OT_Diabetes.tsv")}
PHEGENI_RAW = {"hyp": os.path.join(RAW, "PheGenI_Hypertension.tab"),
               "obesity": os.path.join(RAW, "PheGenI_Obesity.tab"),
               "t2d": os.path.join(RAW, "PheGenI_Diabetes.tab")}
MASTER = {"hyp": os.path.join(PROCESSED, "hypertension_master.csv"),
          "obesity": os.path.join(PROCESSED, "obesity_master.csv"),
          "t2d": os.path.join(PROCESSED, "t2d_master.csv")}
SYMBOL_MAP = os.path.join(INTERIM, "gene_symbol_mapping.csv")
SHARED_690 = os.path.join(PROCESSED, "shared_genes_protein_coding.csv")
SHARED_RANKED = os.path.join(PROCESSED, "shared_genes_ranked.csv")
LCC_LIST = os.path.join(PROCESSED, "lcc_gene_list.csv")
HUBS_17 = os.path.join(TABLES, "hub_genes_final.csv")
MCODE_MAPPED = os.path.join(TABLES, "mcode_clusters_mapped.csv")
LCC_EDGES = os.path.join(TABLES, "lcc_edges.csv")
NODE_TABLE = os.path.join(TABLES, "node_table_with_clusters.csv")
REG_HUB = os.path.join(TABLES, "regulatory_hub_human_only.csv")
REG_SHARED = os.path.join(TABLES, "regulatory_shared_human_only.csv")
DGIDB_HUB = os.path.join(TABLES, "dgidb_hub_gene_interactions.csv")
FEATURES_V4 = os.path.join(PROCESSED, "ml_feature_matrix_v4.csv")
MODEL_V4 = os.path.join(TABLES, "stacking_model_v4.pkl")

# external resources (downloaded by R01; you can also download them by hand)
STRING_VERSION = "12.0"
STRING_LINKS = os.path.join(EXTERNAL, f"9606.protein.links.v{STRING_VERSION}.txt.gz")
STRING_INFO = os.path.join(EXTERNAL, f"9606.protein.info.v{STRING_VERSION}.txt.gz")
STRING_LINKS_URL = f"https://stringdb-downloads.org/download/protein.links.v{STRING_VERSION}/9606.protein.links.v{STRING_VERSION}.txt.gz"
STRING_INFO_URL = f"https://stringdb-downloads.org/download/protein.info.v{STRING_VERSION}/9606.protein.info.v{STRING_VERSION}.txt.gz"
GENE2PUBMED = os.path.join(EXTERNAL, "gene2pubmed.gz")
GENE2PUBMED_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz"

# file produced by R01 and used by every later script
GENE_COVARIATES = os.path.join(REV, "gene_covariates.csv")

# ------------------------------------------------------------- parameters
SEED = 42
N_PERM = int(os.environ.get("N_PERM", 10000))            # matched-null permutations (set N_PERM=1000 for a quick trial)
N_NET_PERM = int(os.environ.get("N_NET_PERM", 1000))     # random induced STRING subnetworks
STRING_MIN_SCORE = 700    # same as the manuscript (confidence >= 0.7)

GWAS_P = 5e-8
PHEGENI_P = 5e-8
OT_SCORE = 0.1
OT_SCORE_STRICT = 0.5

# trait regexes, copied from notebooks 01, 07 and 11 so the revision uses identical definitions
EXCLUDE_COMMON = (r'pleiotropy| or | and |pairwise|multimorbidity|response to|treated|therapy|'
                  r'medication|drug|in type 2 diabetes|adjusted for (?!bmi|body mass index)')
TRAIT_INCLUDE = {
    "hyp": r'\bhypertension\b|blood pressure|\bpulse pressure\b|mean arterial pressure',
    "obesity": r'\bobesity\b|body mass index|\bbmi\b|waist circumference|waist-to-hip|waist-hip|hip circumference',
    "t2d": r'type 2 diabetes|type ii diabetes',
}
METS_INCLUDE = r'metabolic syndrome|cardiometabolic multimorbidity'
METS_EXCLUDE = r'taste perception|bilirubin|fatty acid|antipsychotic-induced'

# held-out traits for the replication/specificity panel and for the redesigned ML task.
# "role" is only a label for the tables; edit or extend freely.
HELDOUT_TRAITS = {
    "metabolic_syndrome": {"include": METS_INCLUDE, "exclude": METS_EXCLUDE, "role": "consistency check (not independent)"},
    "coronary_artery_disease": {"include": r'coronary artery disease|coronary heart disease|myocardial infarction',
                                "exclude": r'pleiotropy| or | and |response to|x sex|interaction|MTAG', "role": "held-out cardiometabolic outcome"},
    "schizophrenia": {"include": r'schizophrenia',
                      "exclude": r'pleiotropy| or | and |,|response to|x sex|x .* interaction|combined|MTAG|diabetes|obesity|metabolic|weight|adverse drug|agranulocytosis|clozapine|aripiprazole|BMI',
                      "role": "negative control"},
    "multiple_sclerosis": {"include": r'multiple sclerosis', "exclude": r'pleiotropy| or | and |response to|interaction|MTAG', "role": "negative control"},
    "myopia_refractive_error": {"include": r'myopia|refractive error', "exclude": r'pleiotropy| or | and |interaction|MTAG', "role": "negative control"},
}

CONSENSUS_TOP_N = 20      # cytoHubba top-N per method
CONSENSUS_MIN_METHODS = 3
