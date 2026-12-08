"""
ecdf_one_genome.py
------------------
Relative gene expression for ONE genome from JGI RNA-seq data.
Workflow:

  1. Read tpm_counts.txt (genes = rows, samples = columns).
  2. Use asm_notes.txt to find the CONTROL samples (fungus grown alone);
     co-culture samples are excluded.
  3. For each control sample separately, convert TPM to a 0-1 ECDF score
     with scipy.stats.ecdf. Ranking is done WITHIN each sample.
     0.75 = gene is expressed at least as highly as ~75% of genes in that sample.
  4. (Optional) Compare the control replicates: mean and SD of the ECDF scores,
     and check against JGI's replicate_analysis.txt.
  5. Save the results.

Folder layout (one folder per genome, named by its JGI ID):
  data/Xylcub1/tpm_counts.txt
  data/Xylcub1/asm_notes.txt
  data/Xylcub1/replicate_analysis.txt

Requirements: Python 3 with pandas and SciPy >= 1.11 (for scipy.stats.ecdf).

Run it from the folder that contains data/ :
  python ecdf_one_genome.py               -> uses the GENOME setting below (Xylcub1)
  python ecdf_one_genome.py Bisme1        -> runs another genome with the same script

Output: results/<JGI ID>/<JGI ID>_expression_ecdf.tsv, plus a log printed to the screen
(or to the SLURM .out file when run as a job).
"""

import sys
import os
import pandas as pd
from scipy import stats


# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
GENOME = "Xylcub1"                 # JGI ID (Xylcub1 = Xylaria flabelliformis NC1011)

# Tip: start with one replicate to test, then run all replicates.
# True  -> only the first control replicate is analysed (good for a first test)
# False -> all control replicates are analysed
ONLY_FIRST_REPLICATE = False

# Genes with TPM = 0 in every control are tied, so they all get the same
# ECDF score (about 0.13 for NC1011) instead of 0.
# False -> keep them (default);  True -> remove them before the ECDF.
REMOVE_UNEXPRESSED_GENES = False

# A genome name typed on the command line overrides the setting above
if len(sys.argv) > 1:
    GENOME = sys.argv[1]

DATA_FOLDER = os.path.join("data", GENOME)
RESULTS_FOLDER = os.path.join("results", GENOME)
TPM_FILE = os.path.join(DATA_FOLDER, "tpm_counts.txt")
FPKM_FILE = os.path.join(DATA_FOLDER, "fpkm_counts.txt")
ASM_NOTES_FILE = os.path.join(DATA_FOLDER, "asm_notes.txt")
REPLICATE_FILE = os.path.join(DATA_FOLDER, "replicate_analysis.txt")

print("Genome:", GENOME)
print()


# ---------------------------------------------------------------------------
# Step 1: read the expression table (TPM preferred, FPKM if TPM is missing)
# ---------------------------------------------------------------------------
if os.path.exists(TPM_FILE):
    expression_file, metric = TPM_FILE, "TPM"
elif os.path.exists(FPKM_FILE):
    expression_file, metric = FPKM_FILE, "FPKM"
else:
    sys.exit("ERROR: no tpm_counts.txt or fpkm_counts.txt in " + DATA_FOLDER)

expr = pd.read_csv(expression_file, sep="\t", index_col=0)

print("Step 1: read", expression_file)
print("  genes:  ", expr.shape[0])
print("  samples:", list(expr.columns))
print()


# ---------------------------------------------------------------------------
# Step 2: find the control samples from asm_notes.txt
# ---------------------------------------------------------------------------
# asm_notes has a "SAMPLE SUMMARY" table. Column 1 = libraryName (e.g. HWNHS),
# column 7 = groupName, e.g.
#   "Xylaria flabelliformis NC1011 control"                          -> control
#   "Xylaria flabelliformis NC1011 vs Poronia punctata CBS 180.79"  -> co-culture
def find_controls(asm_notes_file, sample_names):
    """Return (controls, excluded) by reading groupName for each sample in asm_notes."""
    groups = {}                                   # dictionary: sample -> groupName
    in_sample_summary = False
    with open(asm_notes_file) as f:
        for line in f:
            # only read the SAMPLE SUMMARY table (later tables also list the samples)
            if "SAMPLE SUMMARY" in line:
                in_sample_summary = True
                continue
            if in_sample_summary and line.startswith("====="):
                if groups:                        # reached the next section -> stop
                    break
                continue
            fields = line.rstrip("\n").split("\t")
            if in_sample_summary and len(fields) >= 7 and fields[0] in sample_names:
                groups[fields[0]] = fields[6]

    controls, excluded = [], []
    for sample in sample_names:
        group = groups.get(sample, "")
        is_coculture = " vs " in group or " vs. " in group
        if "control" in group.lower() and not is_coculture:
            controls.append(sample)
        else:
            excluded.append(sample)
        print("  {:8s} {:12s} {}".format(sample, "CONTROL" if sample in controls else "excluded", group))
    return controls, excluded


print("Step 2: control samples from", ASM_NOTES_FILE)
controls, excluded = find_controls(ASM_NOTES_FILE, list(expr.columns))

if len(controls) == 0:
    sys.exit("ERROR: no control samples found. Check asm_notes.txt by eye.")

if ONLY_FIRST_REPLICATE:
    controls = controls[:1]
    print("  ONLY_FIRST_REPLICATE = True -> using only", controls)

control_data = expr[controls]

if REMOVE_UNEXPRESSED_GENES:
    expressed = control_data.sum(axis=1) > 0
    print("  removing", (~expressed).sum(), "genes with", metric, "= 0 in all controls")
    control_data = control_data[expressed]
print()


# ---------------------------------------------------------------------------
# Step 3: ECDF score for each control sample, one sample at a time
# ---------------------------------------------------------------------------
def ecdf_scores(values):
    """Take the values of ONE sample and return each gene's ECDF score (0-1)."""
    result = stats.ecdf(values)              # ECDF built from all genes in this sample
    return result.cdf.evaluate(values)       # each gene's own position in it


results = pd.DataFrame(index=control_data.index)

# JGI gene IDs look like "jgi.p|Xylcub1|100044" (jgi.p = protein model ID).
# Keep the number on its own; it will help when matching to the estAI table later.
results["protein_id"] = [gene_id.split("|")[-1] for gene_id in control_data.index]

for sample in controls:
    results[sample + "_" + metric] = control_data[sample]
    results[sample + "_ECDF"] = ecdf_scores(control_data[sample].to_numpy())
    print("Step 3: ECDF done for", sample)
print()


# ---------------------------------------------------------------------------
# Step 4 (optional): compare the control replicates
# ---------------------------------------------------------------------------
ecdf_columns = [sample + "_ECDF" for sample in controls]
results["mean_ECDF"] = results[ecdf_columns].mean(axis=1)

if len(controls) > 1:
    results["sd_ECDF"] = results[ecdf_columns].std(axis=1)

    print("Step 4: comparing", len(controls), "control replicates")
    print("  Spearman correlation (compares gene ranks, like the ECDF):")
    print(control_data.corr(method="spearman").round(3))
    print("  average SD of ECDF:", round(results["sd_ECDF"].mean(), 4))
    print("  genes with SD above 0.10:", (results["sd_ECDF"] > 0.10).sum())

    if os.path.exists(REPLICATE_FILE):
        print()
        print("  JGI replicate_analysis.txt, for comparison (Pearson r on raw counts):")
        with open(REPLICATE_FILE) as f:
            print(f.read())
else:
    print("Step 4: skipped (only one replicate, so no mean/SD)")
print()

results = results.sort_values("mean_ECDF", ascending=False)
print("Top 10 most highly expressed genes:")
print(results[["mean_ECDF"] + (["sd_ECDF"] if "sd_ECDF" in results else [])].head(10))
print()


# ---------------------------------------------------------------------------
# Step 5: save the results
# ---------------------------------------------------------------------------
os.makedirs(RESULTS_FOLDER, exist_ok=True)
output_file = os.path.join(RESULTS_FOLDER, GENOME + "_expression_ecdf.tsv")
results.to_csv(output_file, sep="\t")
print("Step 5: saved", output_file)
