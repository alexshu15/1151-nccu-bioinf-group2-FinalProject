"""Settings shared by pipeline.py. Edit here, not in the pipeline code."""
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent

import os


def cpu_quota():
    """CPUs we may really use. The course server shows 32 cores (nproc), but the
    container is limited by cgroup to 5 (cpu.max = "500000 100000"). Starting more
    threads than that only makes them wait, so read the limit instead of nproc."""
    try:
        quota, period = open("/sys/fs/cgroup/cpu.max").read().split()
        if quota != "max":
            return max(1, int(quota) // int(period))
    except (OSError, ValueError):
        pass
    return os.cpu_count() or 1


CPUS = cpu_quota()
THREADS = max(1, CPUS - 1)   # bowtie2 (one CPU left for samtools in the same pipe)
SAMTOOLS_THREADS = 1         # BAM compression next to bowtie2
DUMP_THREADS = CPUS          # fasterq-dump
HIC_THREADS = max(3, CPUS)   # hicBuildMatrix (needs >= 3) and cooler zoomify

# Reference: the paper uses dm3 (FlyBase R5) coordinates
GENOME = "dm3"
GENOME_URL = f"https://hgdownload.soe.ucsc.edu/goldenPath/{GENOME}/bigZips/{GENOME}.fa.gz"
DROP_CHROMS = {"chrUextra"}          # 29 Mb of unassembled sequence
BT2_MODE = "--local"                 # local alignment keeps chimeric Hi-C reads;
                                     # ~2-3x faster than --very-sensitive-local
RESTRICTION_SEQ = "GATC"             # DpnII (GEO library protocol)
DANGLING_SEQ = "GATC"

# Each run is processed in chunks of this many read pairs. A finished chunk is
# saved, so a session that ends (the server's ~4 h runtime) loses at most one chunk.
CHUNK_PAIRS = 20_000_000

# Matrix resolutions (same set as the authors' GEO files)
BASE_BIN = 5000
RESOLUTIONS = [5000, 10000, 20000, 40000, 80000, 160000]

# Authors' processed matrices on GEO
GEO_SUBSERIES = ["GSE99104", "GSE99105", "GSE99106"]
GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/{gse}/suppl/{name}"

# Folders
META = PROJECT_DIR / "metadata" / "runs.tsv"
REF_DIR = PROJECT_DIR / "reference"
GENOME_FA = REF_DIR / f"{GENOME}.fa"
BT2_INDEX = REF_DIR / "bowtie2" / GENOME
REST_SITES = REF_DIR / f"{GENOME}_DpnII.bed"
SRA_DIR = PROJECT_DIR / "data" / "sra"        # downloaded SRA files (~190 GB)
TMP_DIR = PROJECT_DIR / "tmp"                 # FASTQ, deleted after each run
RUN_DIR = PROJECT_DIR / "results" / "runs"    # per-run matrices
TEST_DIR = PROJECT_DIR / "results" / "test"
SAMPLE_DIR = PROJECT_DIR / "results" / "samples"
QC_DIR = PROJECT_DIR / "results" / "qc"
AUTHOR_DIR = PROJECT_DIR / "data" / "author_matrices"
LOG_DIR = PROJECT_DIR / "logs"

# Keep per-run BAM files after the matrix is built? (they are large)
KEEP_BAM = False
# Keep the downloaded SRA files after a run is processed? (re-downloading is slow)
KEEP_SRA = True

# Order in which samples are processed (S2R+ first: needed for Fig 1A)
SAMPLES = ["S2R", "male", "ph505"]
