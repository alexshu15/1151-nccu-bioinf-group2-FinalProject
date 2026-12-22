# Software user guide

This guide explains how to rerun our reproduction of the Hi-C part of Szabo *et al.* (2018), from the raw SRA reads to the figures in `results/`. The code has two parts:

* **`pipeline.py`** (with its settings in `config.py`) does the preprocessing, steps 1 to 5: download, quality control, alignment, contact matrices.
* **`03_analysis.ipynb`** does the downstream analysis, steps 6 to 9: domains, WT vs *ph505*, the paper's figures.

`01_download.ipynb` and `02_process.ipynb` are small notebooks that start and monitor `pipeline.py` from JupyterLab.

## 1. Requirements

### Computer
We ran everything on the course JupyterLab server (Ubuntu 24.04, 5 CPUs through a cgroup quota). Any Linux machine with the tools below should work.

| Resource | Needed |
|---|---|
| Disk | about 250 GB: SRA files ~190 GB, plus temporary FASTQ, reference and matrices |
| CPU | 5 or more; `config.py` reads the cgroup quota and sets the thread counts from it |
| Time | days, not hours. The 19 runs make 163 chunks of 20 M read pairs; each chunk is saved, so the work can be spread over many sessions |

### Command-line tools
`pipeline.py` uses only the Python standard library and calls these tools. `python3 pipeline.py setup` checks that they are all on the `PATH`, and installs MultiQC with `pip --user` if it is missing.

| Tool | Version we used | Used for |
|---|---|---|
| sra-tools (`prefetch`, `fastq-dump`) | 3.0.3 | download runs, extract one chunk of reads |
| FastQC | | read quality |
| Bowtie2 (`bowtie2`, `bowtie2-build`) | 2.5.2 | alignment, `--local` |
| samtools | 1.19.2 | BAM files, genome index |
| HiCExplorer (`hicFindRestSite`, `hicBuildMatrix`, `hicFindTADs`) | 3.7.6 | DpnII sites, pairing and filtering, comparison domains |
| cooler | 0.12.1 | merge, multi-resolution files, ICE balancing |
| MultiQC | | QC report |

### Python packages for the analysis notebook
numpy, pandas, scipy, matplotlib, cooler and cooltools (0.7.1).

## 2. Setting up the project folder

All scripts expect one project folder, `~/group2-Hi-C`, laid out like this. `config.py` finds the folder from its own location, and the notebooks use `~/group2-Hi-C`.

```
~/group2-Hi-C/
├── pipeline.py
├── config.py
├── metadata/
│   ├── runs.tsv                  # the 19 runs, from data/ in this repository
│   └── sexton2012_domains.tsv    # Sexton et al. 2012 Table S1, from data/
└── notebooks/
    ├── 01_download.ipynb
    ├── 02_process.ipynb
    └── 03_analysis.ipynb
```

From a copy of this repository:

```bash
mkdir -p ~/group2-Hi-C/metadata ~/group2-Hi-C/notebooks
cp code/pipeline.py code/config.py ~/group2-Hi-C/
cp data/runs.tsv data/sexton2012_domains.tsv ~/group2-Hi-C/metadata/
cp code/*.ipynb ~/group2-Hi-C/notebooks/
cd ~/group2-Hi-C
```

Everything else (`reference/`, `data/`, `tmp/`, `results/`, `logs/`) is created by the pipeline.

## 3. Running the preprocessing (steps 1 to 5)

Run the commands from `~/group2-Hi-C`. Each one skips work that is already finished, so any command can be run again after an interruption.

| Command | What it does | Output |
|---|---|---|
| `python3 pipeline.py setup` | makes the folders, installs MultiQC if needed, checks the tools and free disk | |
| `python3 pipeline.py reference` | downloads dm3 from UCSC (drops `chrUextra`), builds the Bowtie2 index, lists DpnII (`GATC`) sites | `reference/` |
| `python3 pipeline.py author` | downloads the authors' matrices from GEO (GSE99104–99106, 5–160 kb) | `data/author_matrices/` |
| `python3 pipeline.py download` | downloads the 19 SRA files only | `data/sra/<run>/` |
| `python3 pipeline.py run SRR5579177 --test-reads 1000000` | quick test: the first 1 M read pairs of one run, read directly from NCBI | `results/test/SRR5579177/` |
| `python3 pipeline.py run SRR5579177` | one full run, in 20 M-pair chunks | `results/runs/<run>/<run>.cool` |
| `python3 pipeline.py merge` | sums runs into replicates and samples, makes 5–160 kb files with ICE weights | `results/samples/*.mcool` |
| `python3 pipeline.py multiqc` | collects FastQC and hicBuildMatrix QC | `results/qc/multiqc/multiqc_report.html` |
| `python3 pipeline.py all` | all of the above in order | |

`download` and `all` take `--samples` to limit the work, for example `--samples S2R` (choices: `S2R`, `male`, `ph505`).

### Recommended order
1. `setup`, then `reference` (the Bowtie2 index takes a while).
2. The quick test: `run SRR5579177 --test-reads 1000000`. Check `results/test/SRR5579177/bowtie2_R1.log` (alignment rate) and the end of `hicBuildMatrix.log` (valid pairs).
3. Start everything in the background, so it keeps running when the notebook or terminal is closed:
   ```bash
   nohup python3 pipeline.py all > logs/all.log 2>&1 &
   ```
   Cell 7 of `02_process.ipynb` does the same and refuses to start a second copy.
4. Watch the progress with `tail logs/all.log`, or cell 8 of `02_process.ipynb`, which lists finished chunks per run. The last lines read `ALL DONE` when everything is finished.

### What happens to each chunk
For each block of 20 M read pairs:

1. `fastq-dump -N first -X last --split-files` writes R1 and R2 FASTQ for that block only.
2. FastQC runs on the first chunk of each run.
3. Bowtie2 `--local --reorder` aligns R1 and R2 separately; samtools writes BAM.
4. `hicBuildMatrix` pairs the mates at DpnII fragments, removes dangling-end, self-ligation, same-fragment, low-MAPQ and duplicate pairs, and writes a 5 kb `.cool` plus a `hicQC/` folder.
5. A `.done` file marks the chunk as finished; BAM and FASTQ are deleted.

Chunks are then merged into a run, runs into replicates, and replicates into samples with `cooler merge`.

### Settings (`config.py`)
Change settings here, not in `pipeline.py`.

| Setting | Our value | Meaning |
|---|---|---|
| `GENOME`, `DROP_CHROMS` | `dm3`, `chrUextra` | reference, as in the paper |
| `BT2_MODE` | `--local` | keeps reads that cross the ligation junction |
| `RESTRICTION_SEQ` | `GATC` | DpnII |
| `CHUNK_PAIRS` | 20,000,000 | read pairs per chunk; a server session that ends loses at most one chunk |
| `BASE_BIN`, `RESOLUTIONS` | 5 kb; 5, 10, 20, 40, 80, 160 kb | same resolutions as the authors' GEO files |
| `KEEP_BAM`, `KEEP_SRA` | `False`, `True` | delete BAM after each chunk; keep SRA files |
| `SAMPLES` | `S2R`, `male`, `ph505` | processing order |

## 4. Running the analysis (steps 6 to 9)

Open `notebooks/03_analysis.ipynb` once `results/samples/` holds the `.mcool` files and `data/author_matrices/` the authors' matrices, then choose **Kernel → Restart Kernel and Run All Cells**. Every code cell has a note above it that says what it does.

| Cells | Step | Main output |
|---|---|---|
| 1–9 | QC summary; comparison with the authors' matrices (Spearman 0.97, O/E 0.811) | `hicQC_summary_percent.csv`, `compare_authors_40kb.png`, `fig1A_*.png` |
| 10 | Fig 3A and the chr3R WT / *ph505* maps | `fig3A.png`, `fig5A.png` |
| 11–16 | step 6: domains with hicFindTADs and insulation score; comparison with Sexton *et al.* borders; Fig 1A with ChIP tracks | `results/tads/*.bed`, `domains_methods_compare.png`, `fig1A_with_chip.png`, `fig3A_domains.png` |
| 17–19 | step 7: contacts between domains in WT vs *ph505* (Fig 5F), each replicate separately, contacts inside domains | `fig5F_domain_pairs.png`, `fig5F_replicates.png`, `intra_domain_replicates.png` |
| 20 | Fig 5G | `fig5G.png` |

Figures and tables go to `results/figures/`, domain files to `results/tads/`. Cell 11 runs hicFindTADs only when its output is missing. Cell 14 downloads two small S2 ChIP files (about 46 MB) from GEO into `data/chip/`.

## 5. Troubleshooting

| Problem | Cause and fix |
|---|---|
| `setup` stops with `Missing tools: ...` | install the listed tools, or add them to the `PATH` |
| The server session ended during a run | run the same command again (`python3 pipeline.py all`); finished chunks and runs are skipped |
| `fastq-dump wrote no ..._2.fastq` | `read_pairs` in `runs.tsv` must be the SRA `spots_with_mates` count. In *ph505* rep1 (SRR5579160–166) about 18% of spots have no mate and are left out |
| A run seems stuck | look at the newest lines of `logs/pipeline.log` and the `*.log` files in that chunk's folder under `results/runs/<run>/chunks/` |
| `hicSumMatrices` fails with "Pixel columns not found" | HiCExplorer 3.7.6 does not work with newer cooler versions; `pipeline.py` already uses `cooler merge` instead |
| The notebook cannot find a `.mcool` file | `python3 pipeline.py merge` skips a sample until all its runs are finished; check `results/runs/<run>/.done` |
| Running out of disk | set `KEEP_SRA = False` in `config.py` to delete each SRA file once its run is done |

Logs: `logs/pipeline.log` (every command that was run), `logs/all.log` (background run), plus one log per tool in each chunk folder.
