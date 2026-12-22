# Reproducing *Drosophila* Hi-C from raw reads: Szabo et al. 2018

We reproduce the Hi-C part of Szabo Q. *et al.* (2018) *TADs are 3D structural units of higher-order chromosome organization in Drosophila*. Science Advances 4: eaar8082. We start from the raw sequencing reads in GEO, build our own contact maps, and check the paper's Hi-C results one by one.

### Members
* [name], [student ID]
* [name], [student ID]
* [name], [student ID]
* ...

### Demo
The pipeline runs on the course JupyterLab server (Ubuntu 24.04, 5 CPUs). The scripts expect one project folder, `~/group2-Hi-C`, so first download this repository and copy the files there:

```bash
git clone https://github.com/alexshu15/1151-nccu-bioinf-group2-FinalProject.git
cd 1151-nccu-bioinf-group2-FinalProject
mkdir -p ~/group2-Hi-C/metadata ~/group2-Hi-C/notebooks
cp code/pipeline.py code/config.py ~/group2-Hi-C/
cp data/runs.tsv data/sexton2012_domains.tsv ~/group2-Hi-C/metadata/
cp code/*.ipynb ~/group2-Hi-C/notebooks/
cd ~/group2-Hi-C
```

Then run the preprocessing (steps 1 to 5). Every command skips finished work, so it can be run again after an interruption.

```bash
python3 pipeline.py setup                  # folders, MultiQC, tool check
python3 pipeline.py reference              # dm3 genome, Bowtie2 index, DpnII sites
python3 pipeline.py run SRR5579177 --test-reads 1000000   # quick test on one run
nohup python3 pipeline.py all > logs/all.log 2>&1 &       # everything: authors' matrices, 19 runs, merge, MultiQC
```

The downstream analysis (steps 6 to 9 below) is in `notebooks/03_analysis.ipynb`: open it and run all cells. It reads the `.mcool` files and writes the figures and tables in `results/`. The full instructions, settings and troubleshooting are in `docs/software_user_guide.md`.

## Folder organization and its related information
idea by Noble WS (2009) [A Quick Guide to Organizing Computational Biology Projects.](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1000424) PLoS Comput Biol 5(7): e1000424.

### docs
* Presentation: `1151_bioinformatics_FP_group2.pdf`
* Software user guide: `software_user_guide.md` (setup, commands, settings, troubleshooting)

### data
FASTQ and SRA files are not uploaded. They are downloaded by `pipeline.py`.

| Data | Source | Format | Size |
|---|---|---|---|
| Hi-C, S2R+ cells (2 replicates) | GEO GSE99104: SRR5579177, SRR5579178 | SRA → paired-end FASTQ | 612 M read pairs, 32.4 GB |
| Hi-C, male WT embryos (2 replicates) | GEO GSE99105: SRR5579170–176 | SRA → paired-end FASTQ | 1,175 M read pairs, 71.5 GB |
| Hi-C, male *ph505* embryos (2 replicates) | GEO GSE99106: SRR5579160–169 | SRA → paired-end FASTQ | 1,304 M read pairs, 86.9 GB |
| Authors' contact matrices | GEO supplementary files of GSE99104–99106 | text, 5–160 kb | ~1.45 GB |
| Reference genome | UCSC dm3 (`dm3.fa.gz`), `chrUextra` removed | FASTA | ~170 MB |
| Reference domains and classes | Sexton *et al.* 2012, Table S1 (`data/sexton2012_domains.tsv`) | TSV | small |
| ChIP tracks for the chr2L map | S2 Pc (GSM604723), S2 H3K4me3 (GSE20787) | signal | small |

Files in this folder:
* `runs.tsv`: the 19 runs with sample, replicate, GEO sample, read-pair count and SRA size; `pipeline.py` reads it.
* `sexton2012_domains.tsv`: the 1,169 domains and classes of Sexton *et al.* 2012, Table S1 (dm3).

The library is in situ Hi-C with DpnII (`GATC`). In *ph505* replicate 1 (SRR5579160–166), about 18% of spots have no mate; these single reads are left out, because Hi-C needs both ends.

### code

#### Packages
* **In the paper:** the paper processes Hi-C with the probabilistic normalisation of Sexton *et al.* 2012 and calls domains from fragment-level scores (top 5%). The main text names no Hi-C software. Microscopy (not reproduced) used Imaris, ImageJ and CellProfiler.
* **What we used:**

| Package | Version | Used for |
|---|---|---|
| sra-tools (prefetch, fastq-dump) | 3.0.3 | download and split runs into 20 M-pair chunks |
| FastQC, MultiQC | | read quality control |
| Bowtie2 | 2.5.2 | align R1 and R2 separately, `--local` |
| samtools | 1.19.2 | BAM files |
| HiCExplorer (hicFindRestSite, hicBuildMatrix, hicFindTADs) | 3.7.6 | DpnII sites, pairing and filtering, 5 kb matrices |
| cooler | 0.12.1 | merge, zoomify (5–160 kb), ICE balancing |
| cooltools | 0.7.1 | insulation score and domain borders |
| Python: numpy, pandas, scipy, matplotlib | | analysis, Mann-Whitney test, figures |

#### Files
* `pipeline.py`: steps 1 to 5 (Python standard library only; it calls the tools above)
* `config.py`: all settings (genome, chunk size, resolutions, threads, folders)
* `01_download.ipynb`: starts the download in the background from JupyterLab
* `02_process.ipynb`: runs and monitors the processing
* `03_analysis.ipynb`: steps 6 to 9

#### Analysis steps
1. **Hi-C raw reads**: download 19 SRA runs (about 190 GB).
2. **Quality control**: cut each run into 20 M-pair chunks (163 chunks), FastQC on every chunk, MultiQC summary.
3. **Build index**: dm3 genome, Bowtie2 index, list of DpnII (GATC) sites.
4. **Alignment and filtering**: Bowtie2 `--local` on R1 and R2 separately; hicBuildMatrix pairs the ends at DpnII fragments and removes same-fragment, dangling-end, self-ligation and PCR-duplicate pairs; 5 kb bins.
5. **Contact maps**: `cooler merge` (chunk → run → replicate → sample), `cooler zoomify` at 5, 10, 20, 40, 80 and 160 kb, ICE balancing.
6. **Call domains**: insulation score (cooltools, 20 kb window) on 5 kb maps; local minima are borders. Compared with hicFindTADs, a 40 kb window, the paper's top-5% rule and random borders.
7. **WT vs *ph505***: for every pair of Sexton *et al.* 2012 domains on the same chromosome, coloured by Sexton's classes (Red = active, Blue = Polycomb, Black = inactive), observed contacts ÷ expected contacts at that distance (10 kb ICE maps); log2(*ph505* ÷ WT) per pair; median per colour pair; one-sided Mann-Whitney test of Blue-Blue against all other pairs; replicates checked separately.
8. **Reproduce the paper's results**: six results checked one by one (table below).
9. **Compare and conclude**: differences from the paper's methods.

### results

#### Which part of the paper do we reproduce?

| # | Result in the paper | Our result | Status |
|---|---|---|---|
| 1 | Contact maps | Spearman 0.97 with the authors' raw matrices (40 kb, genome-wide); 0.81 for distance-normalised O/E in S2R+ chr2L 9.94–12.97 Mb | Reproduced |
| 2 | Active marks between domains, Polycomb inside (Fig. 1A) | Same pattern on S2R+ chr2L 9.94–12.97 Mb | Reproduced |
| 3 | Domain borders | 62% of Sexton borders found within 10 kb | Partly |
| 4 | Two chrX domains up close (Fig. 3A) | Borders within 5–20 kb of Sexton's; domain 1 ≈ 210 kb (paper 198 kb), domain 2 ≈ 175 kb (paper 110 kb) | Partly |
| 5 | ***ph505* weakens contacts between Blue domains (Fig. 5F)** | **Blue-Blue −0.096 log2 (about 6% fewer contacts), p = 1.2 × 10⁻⁵⁶; other pairs −0.010 to +0.011** | Reproduced |
| 6 | WT and *ph505* look alike along a chromosome (Fig. 5G) | Same domain pattern on chr3R 0.5–14 Mb | Reproduced |

Result 5, the paper's main Hi-C result, holds in both *ph505* replicates:

| Comparison | Blue-Blue | Other pairs | Mann-Whitney p (Blue-Blue < others) |
|---|---|---|---|
| WT rep2 / WT rep1 (control) | +0.040 | −0.003 | 1.0 |
| *ph505* rep1 / WT | −0.115 | −0.007 | 2.7 × 10⁻⁵⁰ |
| *ph505* rep2 / WT | −0.092 | +0.016 | 9.3 × 10⁻⁴⁵ |

As an extra check, we also looked inside domains: *ph505* shows no consistent change there. A drop appears only in replicate 1 (the one with 18% single-end spots), and the two *ph505* replicates differ more from each other (Red +0.280) than from WT. The paper does not report a change inside domains either.

Not reproduced: the microscopy and polymer modelling parts of the paper.

#### Any improvement or change in our pipeline?

| Step | Paper | Ours | Effect |
|---|---|---|---|
| PCR duplicates | removed over all reads | removed within each 20 M-pair chunk, so a 4-hour server session loses at most one chunk | 20–65% more contacts |
| Normalisation | unbalanced matrices plus expected counts | ICE balancing | O/E correlation 0.81 |
| Domain borders | fragment-level score, top 5% | insulation local minima on 5 kb maps (the top-5% rule found only 32% of borders at 5 kb) | 62% of borders found |
| Domains for the main test | Sexton *et al.* 2012 method | Sexton *et al.* 2012 Table S1 | same domains compared |

Files in this folder, all made by `03_analysis.ipynb` (except the MultiQC report, made by `pipeline.py multiqc`):

| File | Content |
|---|---|
| `figures/hicQC_summary_percent.csv` | hicBuildMatrix filtering summary per sample |
| `figures/compare_authors_40kb.png` | our raw and O/E contacts against the authors', genome-wide |
| `figures/fig1A_compare.png`, `fig1A_authors_oe.png`, `fig1A_oe_compare.png` | S2R+ chr2L 9.94–12.97 Mb: our map and the authors' |
| `figures/fig1A_with_chip.png` | Fig 1A with S2 Pc and H3K4me3 tracks |
| `figures/fig3A.png`, `fig3A_domains.png` | Fig 3A, male embryo chrX, with our and Sexton's domains |
| `figures/fig5A.png` | chr3R 0.5–14 Mb: WT, *ph505* and log2(*ph505*/WT) |
| `figures/tads_fig1A_fig3A.png`, `domains_methods_compare.png` | domain calls compared with Sexton's borders |
| `figures/fig5F_domain_pairs.png`, `fig5F_replicates.png` | Fig 5F: contacts between domains, merged and per replicate |
| `figures/intra_domain_replicates.png` | contacts inside domains, per replicate |
| `figures/fig5G.png` | Fig 5G: WT and *ph505* side by side |
| `tads/*_ins20kb_domains.bed` | our final domains (insulation, 20 kb window) for the three samples |
| `tads/*_ins5kb_domains.bed` | domains from the top-5% rule (S2R+ and male), for comparison |
| `tads/*_10kb_domains.bed`, `*_10kb_boundaries.bed`, `*_10kb_boundaries.gff`, `*_10kb_score.bedgraph`, `*_10kb_tad_score.bm` | hicFindTADs output (10 kb): domains, borders and scores, for comparison |
| `qc/multiqc/multiqc_report.html` | MultiQC report (FastQC and hicBuildMatrix) |

Contact matrices (`.mcool`), BAM and SRA files are too large for GitHub and are not uploaded.

## References
* **Packages:**
  * Langmead B, Salzberg SL (2012). Fast gapped-read alignment with Bowtie 2. *Nat Methods* 9: 357–359.
  * Wolff J *et al.* (2020). Galaxy HiCExplorer 3: a web server for reproducible Hi-C, capture Hi-C and single-cell Hi-C data analysis, quality control and visualization. *Nucleic Acids Res* 48: W177–W184.
  * Abdennur N, Mirny LA (2020). Cooler: scalable storage for Hi-C data and other genomically labeled arrays. *Bioinformatics* 36: 311–316.
  * Open2C *et al.* (2024). Cooltools: enabling high-resolution Hi-C analysis in Python. *PLoS Comput Biol* 20: e1012067.
  * Imakaev M *et al.* (2012). Iterative correction of Hi-C data reveals hallmarks of chromosome organization. *Nat Methods* 9: 999–1003.
  * Ewels P *et al.* (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 32: 3047–3048.
* **Related publications:**
  * Szabo Q *et al.* (2018). TADs are 3D structural units of higher-order chromosome organization in *Drosophila*. *Sci Adv* 4: eaar8082.
  * Sexton T *et al.* (2012). Three-dimensional folding and functional organization principles of the *Drosophila* genome. *Cell* 148: 458–472.
  * modENCODE Consortium *et al.* (2010). Identification of functional elements and regulatory circuits by *Drosophila* modENCODE. *Science* 330: 1787–1797.
  * Noble WS (2009). A quick guide to organizing computational biology projects. *PLoS Comput Biol* 5: e1000424.
