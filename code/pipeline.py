#!/usr/bin/env python3
"""Upstream Hi-C pipeline for Szabo et al. 2018 (GSE99107).

Steps for each SRA run:
    prefetch / fasterq-dump -> FastQC -> Bowtie2 (R1, R2 separately)
    -> hicBuildMatrix (DpnII, 5 kb .cool)
then runs are summed into replicates and samples, zoomified to 5-160 kb and
ICE-balanced with cooler, and MultiQC collects the QC.

Usage (run from anywhere):
    python3 pipeline.py setup                    # folders, MultiQC, tool check
    python3 pipeline.py reference                # dm3, Bowtie2 index, DpnII sites
    python3 pipeline.py author                   # authors' GEO matrices
    python3 pipeline.py download [--samples S2R] # SRA files only (~190 GB)
    python3 pipeline.py run SRR5579177 --test-reads 1000000   # quick test
    python3 pipeline.py run SRR5579177           # one full run
    python3 pipeline.py merge                    # replicate / sample .mcool
    python3 pipeline.py multiqc                  # QC report
    python3 pipeline.py all [--samples S2R]      # everything, restartable

Long jobs: nohup python3 pipeline.py all > logs/all.log 2>&1 &
Only the Python standard library is used; the work is done by the command-line
tools already installed on the server.
"""
import argparse
import csv
import gzip
import logging
import os
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

import config as C

TOOLS = ["prefetch", "fasterq-dump", "fastq-dump", "fastqc", "bowtie2",
         "bowtie2-build", "samtools", "hicFindRestSite", "hicBuildMatrix",
         "cooler", "multiqc"]

log = logging.getLogger("pipeline")

# pip --user installs (MultiQC) land here
os.environ["PATH"] = f"{Path.home() / '.local' / 'bin'}{os.pathsep}{os.environ['PATH']}"


# --------------------------------------------------------------------------- helpers
def setup_logging():
    if log.handlers:        # already set up (e.g. called again from a notebook)
        return
    C.LOG_DIR.mkdir(parents=True, exist_ok=True)
    fmt = logging.Formatter("[%(asctime)s] %(message)s", "%Y-%m-%d %H:%M:%S")
    for h in (logging.StreamHandler(sys.stdout),
              logging.FileHandler(C.LOG_DIR / "pipeline.log")):
        h.setFormatter(fmt)
        log.addHandler(h)
    log.setLevel(logging.INFO)


def sh(cmd, log_file=None, cwd=None):
    """Run a command; stop the pipeline if it fails."""
    cmd = [str(c) for c in cmd]
    log.info("$ %s", " ".join(cmd))
    if log_file:
        with open(log_file, "w") as fh:
            subprocess.run(cmd, check=True, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT)
    else:
        subprocess.run(cmd, check=True, cwd=cwd)


def free_space():
    return f"{shutil.disk_usage(C.PROJECT_DIR).free / 1e9:.0f} GB free"


def download(url, dest):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return
    log.info("Downloading %s", url)
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url) as r, open(tmp, "wb") as out:
        shutil.copyfileobj(r, out, length=1 << 20)
    tmp.rename(dest)


def read_runs():
    with open(C.META) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# --------------------------------------------------------------------------- steps
def cmd_setup(args=None):
    for d in (C.REF_DIR, C.TMP_DIR, C.RUN_DIR, C.SAMPLE_DIR, C.QC_DIR / "fastqc",
              C.AUTHOR_DIR, C.LOG_DIR):
        d.mkdir(parents=True, exist_ok=True)
    if not shutil.which("multiqc"):
        log.info("Installing MultiQC with pip --user")
        sh([sys.executable, "-m", "pip", "install", "--user", "--quiet", "multiqc"])
    missing = [t for t in TOOLS if not shutil.which(t)]
    for t in TOOLS:
        log.info("  %-16s %s", t, shutil.which(t) or "MISSING")
    log.info("Disk: %s", free_space())
    if missing:
        sys.exit(f"Missing tools: {', '.join(missing)}")
    log.info("Setup OK")


def cmd_reference(args=None):
    (C.REF_DIR / "bowtie2").mkdir(parents=True, exist_ok=True)

    if not C.GENOME_FA.exists():
        gz = C.REF_DIR / f"{C.GENOME}.full.fa.gz"
        download(C.GENOME_URL, gz)
        log.info("Writing %s without %s", C.GENOME_FA.name, ", ".join(C.DROP_CHROMS))
        keep = False
        tmp = C.GENOME_FA.with_suffix(".fa.part")
        with gzip.open(gz, "rt") as src, open(tmp, "w") as out:
            for line in src:
                if line.startswith(">"):
                    keep = line[1:].split()[0] not in C.DROP_CHROMS
                if keep:
                    out.write(line)
        tmp.rename(C.GENOME_FA)
        gz.unlink()
        sh(["samtools", "faidx", C.GENOME_FA])

    with open(f"{C.GENOME_FA}.fai") as fh:
        log.info("Chromosomes: %s", ", ".join(l.split()[0] for l in fh))

    if not Path(f"{C.BT2_INDEX}.1.bt2").exists():
        log.info("Building Bowtie2 index")
        sh(["bowtie2-build", "--threads", C.THREADS, C.GENOME_FA, C.BT2_INDEX],
           log_file=C.LOG_DIR / "bowtie2-build.log")

    if not C.REST_SITES.exists():
        sh(["hicFindRestSite", "--fasta", C.GENOME_FA,
            "--searchPattern", C.RESTRICTION_SEQ, "-o", C.REST_SITES])
    with open(C.REST_SITES) as fh:
        log.info("DpnII sites: %d", sum(1 for _ in fh))
    log.info("Reference ready")


def cmd_author(args=None):
    C.AUTHOR_DIR.mkdir(parents=True, exist_ok=True)
    for gse in C.GEO_SUBSERIES:
        for res in C.RESOLUTIONS:
            for kind in ("bins", "n_contact"):
                name = f"{gse}_nm_none_{res}.{kind}.txt.gz"
                download(C.GEO_URL.format(gse=gse, name=name), C.AUTHOR_DIR / name)
    log.info("Format of the authors' files (first lines):")
    for kind in ("bins", "n_contact"):
        with gzip.open(C.AUTHOR_DIR / f"GSE99104_nm_none_160000.{kind}.txt.gz", "rt") as fh:
            for _ in range(3):
                log.info("  %s: %s", kind, fh.readline().rstrip())


def sra_file(run):
    """The downloaded .sra / .sralite file of a run, or None."""
    # Only the finished file counts, not prefetch's .lock / .prf / .tmp leftovers.
    for name in (f"{run}.sra", f"{run}.sralite"):
        f = C.SRA_DIR / run / name
        if f.is_file():
            return f
    return None


def download_sra(run):
    """prefetch one run into data/sra/<run>/ (skipped if already there).
    prefetch checks the file's MD5 itself, and resumes a broken download."""
    if sra_file(run):
        return
    C.SRA_DIR.mkdir(parents=True, exist_ok=True)
    sh(["prefetch", "--max-size", "100G", "-O", C.SRA_DIR, run])
    f = sra_file(run)
    if not f:
        sys.exit(f"prefetch finished but no SRA file found for {run}")
    log.info("%s downloaded: %.1f GB | %s", run, f.stat().st_size / 1e9, free_space())


def cmd_download(args):
    """Download the SRA files only (no FASTQ, no alignment)."""
    runs = [r for s in args.samples for r in read_runs() if r["sample"] == s]
    total = sum(int(r["sra_mb"]) for r in runs) / 1000
    log.info("Downloading %d runs (~%.0f GB) | %s", len(runs), total, free_space())
    for i, r in enumerate(runs, 1):
        log.info("[%d/%d] %s (%s %s)", i, len(runs), r["run"], r["sample"], r["replicate"])
        download_sra(r["run"])
    for r in runs:
        f = sra_file(r["run"])
        log.info("  %s  %s", r["run"], f"{f.stat().st_size / 1e9:.1f} GB" if f else "MISSING")
    log.info("Download finished")


def bowtie2_to_bam(fastq, bam, bt2_log):
    """bowtie2 ... | samtools view -b, without a shell."""
    tmp = Path(f"{bam}.tmp")
    cmd1 = ["bowtie2", "-p", C.THREADS, C.BT2_MODE, "--reorder",
            "-x", C.BT2_INDEX, "-U", fastq]
    # -1 = fast BAM compression: the BAM is temporary, CPU time matters more than size
    cmd2 = ["samtools", "view", "-@", C.SAMTOOLS_THREADS, "-1", "-o", tmp, "-"]
    log.info("$ %s | %s", " ".join(map(str, cmd1)), " ".join(map(str, cmd2)))
    with open(bt2_log, "w") as err:
        p1 = subprocess.Popen([str(c) for c in cmd1], stdout=subprocess.PIPE, stderr=err)
        p2 = subprocess.Popen([str(c) for c in cmd2], stdin=p1.stdout)
        p1.stdout.close()
        rc2, rc1 = p2.wait(), p1.wait()
    if rc1 or rc2:
        raise subprocess.CalledProcessError(rc1 or rc2, "bowtie2 | samtools")
    tmp.rename(bam)


def merge_cools(inputs, output):
    """Sum contact matrices that share the same bins (chunks -> run -> replicate -> sample).
    Uses `cooler merge`: HiCExplorer 3.7.6's hicSumMatrices fails with the server's
    newer cooler ("Pixel columns not found in input: ['bin1_id', 'bin2_id', 'count']").
    Written to a temporary name first, so an interrupted merge never leaves a
    half-written matrix that a restart would take for a finished one."""
    output = Path(output)
    tmp = output.with_name(output.name + ".part")
    tmp.unlink(missing_ok=True)
    if len(inputs) == 1:
        shutil.copy(inputs[0], tmp)
    else:
        sh(["cooler", "merge", tmp, *inputs])
    tmp.rename(output)


def read_pairs(run):
    for r in read_runs():
        if r["run"] == run:
            return int(r["read_pairs"])
    sys.exit(f"{run} is not in {C.META}")


def process_chunk(run, out, first, last, fastqc=False, remote=False):
    """Read pairs first..last (1-based, inclusive) of a run -> <out>/<name>.cool.
    Everything is kept in <out>, which gets a .done file when the chunk is finished."""
    done = out / ".done"
    if done.exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    work = C.TMP_DIR / f"{run}_{out.name}"
    work.mkdir(parents=True, exist_ok=True)
    r1, r2 = work / f"{run}_1.fastq", work / f"{run}_2.fastq"
    bam1, bam2 = out / "R1.bam", out / "R2.bam"
    cool = out / f"{out.name}.cool"
    log.info("--- %s %s: pairs %s-%s | %s", run, out.name, f"{first:,}", f"{last:,}", free_space())

    if not cool.exists() and not (bam1.exists() and bam2.exists()):
        # 1. reads -> FASTQ (only this chunk's pairs). The .fastq_ok marker is
        # written only after fastq-dump finishes: FASTQ left by an interrupted
        # session is incomplete (bowtie2 then aborts), so it is made again.
        fq_ok = work / ".fastq_ok"
        if not fq_ok.exists():
            shutil.rmtree(work, ignore_errors=True)
            work.mkdir(parents=True)
            cmd = ["fastq-dump", "-N", first, "-X", last, "--split-files", "-O", work, run]
            # Run inside SRA_DIR so the local ./<run> download is used.
            sh(cmd, cwd=None if remote else C.SRA_DIR)
            if not (r1.exists() and r2.exists()):
                raise RuntimeError(f"{run} {out.name}: fastq-dump wrote no {r2.name}. These "
                                   "spots have no mate: read_pairs in runs.tsv must be the "
                                   "SRA spots_with_mates count, not all spots.")
            fq_ok.touch()
        # 2. FastQC (first chunk of each run only: the quality profile is the same)
        if fastqc:
            sh(["fastqc", "-q", "-t", "2", "-o", C.QC_DIR / "fastqc", r1, r2])
        # 3. Bowtie2, each mate on its own (HiCExplorer pairs them later)
        for fq, bam, m in ((r1, bam1, 1), (r2, bam2, 2)):
            if not bam.exists():
                bowtie2_to_bam(fq, bam, out / f"bowtie2_R{m}.log")

    # 4. Hi-C matrix (written under a temporary name, renamed when complete)
    if not cool.exists():
        tmp_cool = out / f"{out.name}.tmp.cool"
        tmp_cool.unlink(missing_ok=True)
        sh(["hicBuildMatrix", "--samFiles", bam1, bam2,
            "--binSize", C.BASE_BIN,
            "--restrictionCutFile", C.REST_SITES,
            "--restrictionSequence", C.RESTRICTION_SEQ,
            "--danglingSequence", C.DANGLING_SEQ,
            "--threads", C.HIC_THREADS,
            "--QCfolder", out / "hicQC",
            "--outFileName", tmp_cool],
           log_file=out / "hicBuildMatrix.log")
        tmp_cool.rename(cool)

    done.touch()
    if not C.KEEP_BAM:
        bam1.unlink(missing_ok=True); bam2.unlink(missing_ok=True)
    shutil.rmtree(work, ignore_errors=True)


def process_run(run, test_reads=None):
    """One SRA run -> results/runs/<run>/<run>.cool, in chunks of CHUNK_PAIRS pairs.
    test_reads=N: only the first N pairs, streamed from NCBI, into results/test/."""
    (C.QC_DIR / "fastqc").mkdir(parents=True, exist_ok=True)
    if test_reads:
        out = C.TEST_DIR / run
        process_chunk(run, out, 1, test_reads, fastqc=True, remote=True)
        log.info("Test matrix: %s", out / f"{run}.cool")
        return

    out = C.RUN_DIR / run
    done, cool = out / ".done", out / f"{run}.cool"
    if done.exists():
        log.info("%s already done, skipping", run)
        return
    download_sra(run)
    n = read_pairs(run)
    starts = range(1, n + 1, C.CHUNK_PAIRS)
    log.info("=== %s: %s read pairs in %d chunks | %s ===", run, f"{n:,}", len(starts), free_space())

    chunk_cools = []
    for i, first in enumerate(starts):
        last = min(first + C.CHUNK_PAIRS - 1, n)
        cdir = out / "chunks" / f"c{i:03d}"
        process_chunk(run, cdir, first, last, fastqc=(i == 0))
        chunk_cools.append(cdir / f"{cdir.name}.cool")
        log.info("%s: %d/%d chunks done", run, i + 1, len(starts))

    if not cool.exists():
        merge_cools(chunk_cools, cool)
    done.touch()
    if not C.KEEP_SRA:
        shutil.rmtree(C.SRA_DIR / run, ignore_errors=True)
    log.info("=== %s done | %s ===", run, free_space())


def run_status():
    """Per run: chunks finished / total. Used by the progress notebook cell."""
    rows = []
    for r in read_runs():
        run, n = r["run"], int(r["read_pairs"])
        total = -(-n // C.CHUNK_PAIRS)
        cdir = C.RUN_DIR / run / "chunks"
        done = sum(1 for d in cdir.glob("c*") if (d / ".done").exists()) if cdir.is_dir() else 0
        rows.append((run, r["sample"], r["replicate"], done, total,
                     (C.RUN_DIR / run / ".done").exists()))
    return rows


def cmd_run(args):
    process_run(args.run, args.test_reads)


def sum_and_zoom(name, inputs):
    cool = C.SAMPLE_DIR / f"{name}.5kb.cool"
    mcool = C.SAMPLE_DIR / f"{name}.mcool"
    if mcool.exists():
        log.info("%s exists, skipping", mcool.name)
        return cool
    if not cool.exists():
        merge_cools(inputs, cool)
    sh(["cooler", "zoomify", "-p", C.HIC_THREADS, "--balance",
        "-r", ",".join(map(str, C.RESOLUTIONS)), "-o", mcool, cool])
    return cool


def cmd_merge(args=None):
    C.SAMPLE_DIR.mkdir(parents=True, exist_ok=True)
    runs = read_runs()
    for sample in dict.fromkeys(r["sample"] for r in runs):
        reps = {}
        for r in runs:
            if r["sample"] == sample:
                reps.setdefault(r["replicate"], []).append(r["run"])
        unfinished = [x for ids in reps.values() for x in ids
                      if not (C.RUN_DIR / x / ".done").exists()]
        if unfinished:
            log.info("%s: runs not finished (%s), skipping", sample, ", ".join(unfinished))
            continue
        rep_cools = [sum_and_zoom(f"{sample}_{rep}",
                                  [C.RUN_DIR / x / f"{x}.cool" for x in ids])
                     for rep, ids in reps.items()]
        sum_and_zoom(sample, rep_cools)
    for f in sorted(C.SAMPLE_DIR.iterdir()):
        log.info("  %s  %.1f MB", f.name, f.stat().st_size / 1e6)


def cmd_multiqc(args=None):
    sh(["multiqc", "-f", "-o", C.QC_DIR / "multiqc", C.QC_DIR / "fastqc", C.RUN_DIR])
    log.info("Report: %s", C.QC_DIR / "multiqc" / "multiqc_report.html")


def cmd_all(args):
    cmd_setup()
    cmd_reference()
    cmd_author()
    runs = read_runs()
    for sample in args.samples:
        for r in runs:
            if r["sample"] == sample:
                process_run(r["run"])
    cmd_merge()
    cmd_multiqc()
    log.info("ALL DONE")


# --------------------------------------------------------------------------- CLI
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="step", required=True)
    sub.add_parser("setup").set_defaults(func=cmd_setup)
    sub.add_parser("reference").set_defaults(func=cmd_reference)
    sub.add_parser("author").set_defaults(func=cmd_author)
    d = sub.add_parser("download")
    d.add_argument("--samples", nargs="+", default=C.SAMPLES, choices=C.SAMPLES)
    d.set_defaults(func=cmd_download)
    r = sub.add_parser("run")
    r.add_argument("run", help="SRA run accession, e.g. SRR5579177")
    r.add_argument("--test-reads", type=int, help="only the first N read pairs")
    r.set_defaults(func=cmd_run)
    sub.add_parser("merge").set_defaults(func=cmd_merge)
    sub.add_parser("multiqc").set_defaults(func=cmd_multiqc)
    a = sub.add_parser("all")
    a.add_argument("--samples", nargs="+", default=C.SAMPLES, choices=C.SAMPLES)
    a.set_defaults(func=cmd_all)

    args = p.parse_args()
    setup_logging()
    try:
        args.func(args)
    except subprocess.CalledProcessError as e:
        log.error("FAILED: %s (exit code %s) - see the log files above", e.cmd, e.returncode)
        sys.exit(1)


if __name__ == "__main__":
    main()
