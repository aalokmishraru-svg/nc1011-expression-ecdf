# Relative gene expression in *Xylaria flabelliformis* NC1011

Scores how highly each gene is expressed, compared with the other genes in the same sample, using public RNA-seq data from the DOE Joint Genome Institute (JGI). The analysis runs as a batch job on WSU's **Kamiak** HPC cluster.

---

## Purpose

Some genes in a cell are expressed (turned on) much more strongly than others. This code gives every gene of the fungus *Xylaria flabelliformis* NC1011 a **relative expression score between 0 and 1**:

- **0** = among the lowest-expressed genes in the sample
- **1** = among the highest-expressed genes in the sample
- **0.75** = expressed at least as highly as about 75% of the genes in that sample

The score is calculated **within each sample** using an *empirical cumulative distribution function* (ECDF), which is a way of turning values into percentile ranks. The code:

1. Reads JGI's table of expression values (TPM) for every gene.
2. Keeps only the **control** samples (the fungus grown alone) and leaves out co-culture samples.
3. Converts each control sample's values to 0–1 ECDF scores.
4. Compares the three control replicates (mean and standard deviation of each gene's score, and how well the replicates agree).
5. Saves one results table.

These scores are meant to be compared later with a measure of **codon optimization** (estAI) for the same genes. Highly expressed genes are expected to be more codon-optimized.

---

## Repository contents

| File | What it is |
|---|---|
| `README.md` | This guide |
| `ecdf_one_genome.py` | The Python script that does the analysis (heavily commented) |
| `run_ecdf.slurm` | Job script that runs the Python script on Kamiak with SLURM |
| `ecdf_NC1011_Kamiak.ipynb` | Jupyter notebook showing the full run on Kamiak, step by step, with output |
| `.gitignore` | Keeps data, results and logs out of the repository |

---

## Setup

### Prerequisites

- An account on the **Kamiak** cluster (or any Linux machine with Python 3).
- **Python 3** with:
  - **pandas** (reading and writing tables)
  - **SciPy 1.11 or newer** (`scipy.stats.ecdf` was added in SciPy 1.11)
- Versions used for this project: Python 3.14.6, pandas 3.1.2, SciPy 1.18.1, NumPy 2.5.5.

### Install steps on Kamiak

On Kamiak, the Python environment used by **Jupyter on Open OnDemand** worked without problems:

```
/opt/apps/conda/envs/jupyter_kernels/bin/python
```

1. Open **Jupyter** from Kamiak Open OnDemand and start a Python notebook.
2. In a notebook cell, install the two packages into your user folder (one time only):

   ```python
   %pip install --user scipy pandas
   ```

3. Restart the notebook kernel (**Kernel → Restart Kernel**) and check the versions:

   ```python
   import scipy, pandas
   print(scipy.__version__, pandas.__version__)
   ```

> **Note:** The terminal module `module load python3` (Python 3.11.4) failed to import SciPy on the Kamiak login node, with `ImportError: libffi.so.6`. That is why `run_ecdf.slurm` points to the Jupyter environment's Python instead of loading a module. Also, Kamiak asks users not to install software or run analyses on the login nodes; use Jupyter (Open OnDemand), `idev` or `sbatch`.

### Get the code

```bash
git clone https://github.com/aalokmishraru-svg/nc1011-expression-ecdf.git
cd nc1011-expression-ecdf
```

---

## Input

The input files come from JGI's **"Xylaria flabelliformis NC1011 Gene Expression Profiling"** dataset (JGI sequencing project 1305194), on the [JGI Data Portal](https://data.jgi.doe.gov).

**Where to find them:** search the portal for `Xylaria flabelliformis NC1011 Gene Expression Profiling`, open the dataset, and go to the folder **Transcriptome Analysis → RNA Expression Summary**.

| File | What it contains |
|---|---|
| `tpm_counts.txt` | Expression value (TPM, transcripts per million) of each gene (12,391 rows) in each of 7 samples (columns) |
| `asm_notes` | JGI's notes on the experiment, including a **SAMPLE SUMMARY** table that says which samples are controls |
| `replicate_analysis.txt` | JGI's correlation between samples, used here as a check |

**TPM** values already correct for gene length and sequencing depth, so no extra normalization is needed before ranking.

The data files are **not included** in this repository. Download them from JGI (a free JGI account is needed) and place them like this, renaming `asm_notes` to `asm_notes.txt`:

```
nc1011-expression-ecdf/
└── data/
    └── Xylcub1/                  <- folder name = the genome's JGI ID
        ├── tpm_counts.txt
        ├── asm_notes.txt
        └── replicate_analysis.txt
```

**Samples in the NC1011 dataset** (from `asm_notes`):

| Sample | Condition | Used? |
|---|---|---|
| HWNHC | co-culture with *X. cubensis* CBS 116.85 | No |
| HWNHN, HWNHO, HWNHP | co-culture with *Poronia punctata* CBS 180.79 | No |
| HWNHS, HWNHT, HWNHU | **control** (NC1011 grown alone), 3 replicates | **Yes** |

The script finds the control samples on its own by reading the `groupName` column of the SAMPLE SUMMARY table in `asm_notes.txt`: a sample is a control if its group name contains "control" and does not contain "vs".

---

## Usage

Run the steps in this order. All commands are run on Kamiak, from the repository folder (the one that contains `data/`).

### Step 1: Copy the repository and data to Kamiak

From your own computer (Mac Terminal or Windows PowerShell):

```bash
scp -r nc1011-expression-ecdf your_username@kamiak.wsu.edu:~/
```

### Step 2: Check the input files

```bash
cd ~/nc1011-expression-ecdf
ls data/Xylcub1
# asm_notes.txt  replicate_analysis.txt  tpm_counts.txt
```

### Step 3: Submit the analysis as a SLURM job

```bash
sbatch run_ecdf.slurm
# Submitted batch job 32061419
```

To analyse a different genome placed in `data/<JGI ID>/`, give its folder name:

```bash
sbatch run_ecdf.slurm Bisme1
```

### Step 4: Check the job

```bash
squeue -u $USER
```

`PD` means the job is waiting in the queue and `R` means it is running. When the job no longer appears in the list, it has finished (usually within a minute of starting).

### Step 5: Read the job log

```bash
cat ecdf_<jobID>.out
```

Example (shortened) from the NC1011 run:

```
Step 2: control samples from data/Xylcub1/asm_notes.txt
  HWNHC    excluded     Xylaria cubensis CBS 116.85 vs Xylaria flabelliformis NC1011
  HWNHN    excluded     Xylaria flabelliformis NC1011 vs Poronia punctata CBS 180.79
  ...
  HWNHS    CONTROL      Xylaria flabelliformis NC1011 control
  HWNHT    CONTROL      Xylaria flabelliformis NC1011 control
  HWNHU    CONTROL      Xylaria flabelliformis NC1011 control

Step 4: comparing 3 control replicates
  Spearman correlation (compares gene ranks, like the ECDF):
       HWNHS  HWNHT  HWNHU
HWNHS  1.000  0.968  0.936
HWNHT  0.968  1.000  0.978
HWNHU  0.936  0.978  1.000
  average SD of ECDF: 0.0374
  genes with SD above 0.10: 824

Step 5: saved results/Xylcub1/Xylcub1_expression_ecdf.tsv
```

### Alternative: run from Jupyter

The notebook `ecdf_NC1011_Kamiak.ipynb` shows the same run inside Jupyter on Open OnDemand: it checks the Python environment, writes and submits the SLURM job from a cell, and then shows the job log and the results table.

### Optional settings

Near the top of `ecdf_one_genome.py`:

| Setting | Default | What it does |
|---|---|---|
| `GENOME` | `"Xylcub1"` | Genome folder to analyse (can also be given on the command line) |
| `ONLY_FIRST_REPLICATE` | `False` | `True` analyses only the first control replicate (useful for a quick test) |
| `REMOVE_UNEXPRESSED_GENES` | `False` | `True` removes genes with TPM = 0 in all controls before scoring |

---

## Output

### 1. Results table: `results/Xylcub1/Xylcub1_expression_ecdf.tsv`

A tab-separated table (opens in Excel) with **one row per gene** (12,391 rows), sorted from most to least expressed.

| Column | Meaning |
|---|---|
| `GeneID` | JGI gene ID, e.g. `jgi.p\|Xylcub1\|435283` (a protein model ID) |
| `protein_id` | The number at the end of the gene ID (e.g. `435283`), for matching with other tables |
| `HWNHS_TPM`, `HWNHT_TPM`, `HWNHU_TPM` | Expression (TPM) in each control replicate |
| `HWNHS_ECDF`, `HWNHT_ECDF`, `HWNHU_ECDF` | Relative expression score (0–1) in each control replicate |
| `mean_ECDF` | Average score across the 3 replicates |
| `sd_ECDF` | Standard deviation of the score across replicates (small = consistent) |

First rows:

**Top 10 most highly expressed genes in NC1011** (from the results table; TPM rounded):

| Rank | GeneID | HWNHS TPM | HWNHT TPM | HWNHU TPM | mean_ECDF | sd_ECDF |
|---|---|---|---|---|---|---|
| 1 | jgi.p\|Xylcub1\|435283 | 42,687 | 41,840 | 18,536 | 1.0000 | 0.0000 |
| 2 | jgi.p\|Xylcub1\|86 | 23,137 | 26,094 | 26,492 | 0.9999 | 0.0000 |
| 3 | jgi.p\|Xylcub1\|480427 | 13,030 | 15,338 | 13,195 | 0.9998 | 0.0000 |
| 4 | jgi.p\|Xylcub1\|9481 | 7,854 | 7,460 | 6,933 | 0.9997 | 0.0002 |
| 5 | jgi.p\|Xylcub1\|99568 | 8,057 | 6,131 | 4,728 | 0.9996 | 0.0000 |
| 6 | jgi.p\|Xylcub1\|404443 | 6,131 | 5,040 | 3,890 | 0.9993 | 0.0002 |
| 7 | jgi.p\|Xylcub1\|100678 | 4,382 | 4,353 | 4,200 | 0.9992 | 0.0003 |
| 8 | jgi.p\|Xylcub1\|477530 | 9,166 | 4,323 | 2,892 | 0.9991 | 0.0007 |
| 9 | jgi.p\|Xylcub1\|52215 | 3,820 | 5,058 | 3,913 | 0.9991 | 0.0005 |
| 10 | jgi.p\|Xylcub1\|485249 | 4,850 | 3,656 | 3,636 | 0.9990 | 0.0001 |

### 2. Job log: `ecdf_<jobID>.out`

Everything the script prints: which samples were used as controls, how well the replicates agree, JGI's own replicate correlations for comparison, the top 10 genes, and where the results were saved.

### Results summary (NC1011)

- 12,391 genes were scored in 3 control replicates (HWNHS, HWNHT, HWNHU).
- Replicates ranked genes very consistently: Spearman ρ = 0.94–0.98, and the mean SD of a gene's score was 0.037.
- 824 genes (~7%) varied by more than 0.10 between replicates.
- 1,153 genes (~9%) had no expression in any control replicate; they all share the same low score (about 0.13) because they are tied at zero.

---

## Limitations and next steps

- Only NC1011 was analysed. Three other endophyte genomes on JGI (Bisme1, XylarbFL1030, Nemdif1) also have expression tables, but JGI downloads were unavailable during this project. The script can analyse them unchanged once their files are placed in `data/<JGI ID>/`.
- Genes with zero expression receive a tied score above 0; use `REMOVE_UNEXPRESSED_GENES = True` to exclude them.
- Next step: merge these scores with estAI codon optimization values by `protein_id` and test whether highly expressed genes are more codon-optimized.

---

## Acknowledgments and references

- RNA-seq data: *Xylaria flabelliformis* NC1011 Gene Expression Profiling, JGI project 1305194 (PI: Dr. Jana U'Ren), DOE Joint Genome Institute.
- Genome list and project guidance: Dr. Jana U'Ren and Roxanne (U'Ren lab).
- ECDF normalization approach: LaBella, A. L., et al. (2021). Signatures of optimal codon usage in metabolic genes inform budding yeast ecology. *PLoS Biology*, 19(4), e3001185.
- Grigoriev, I. V., et al. (2014). MycoCosm portal: gearing up for 1000 fungal genomes. *Nucleic Acids Research*, 42(D1), D699–D704.
- Virtanen, P., et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods*, 17, 261–272.
- McKinney, W. (2010). Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61.

**Author:** Aalok Mishra, Washington State University
