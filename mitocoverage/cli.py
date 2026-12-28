"""Command line: mitocoverage --fasta genomes.fasta --table species.csv -o out/"""
from __future__ import annotations

import argparse
import json
import logging
import os
import re
import shutil
import sys
import tempfile
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from . import __version__, analysis, coverage_stats, fetch, inputs, mapping, plots, report
from . import nuclear as nuclear_mod

log = logging.getLogger("mitocoverage")


def parse_args(argv=None):
    p = argparse.ArgumentParser(prog="mitocoverage", description=__doc__)
    p.add_argument("--fasta", required=True, help="multi-FASTA with the mitogenomes")
    p.add_argument("--table", required=True, help="CSV/TSV/XLSX: species + SRA")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--nuclear", help="nuclear genome FASTA to BLAST the mitogenome against, instead of fetching the species' genome")
    p.add_argument("--no-nuclear-search", action="store_true",
                   help="do not look for the species' nuclear genome assembly at NCBI (BLAST of NUMTs is skipped)")
    p.add_argument("--genome-cache", default=os.environ.get("MITOCOVERAGE_GENOME_CACHE")
                   or os.environ.get("NUMTTRACE_CACHE") or "~/.cache/mitocoverage/genomes",
                   help="where nuclear genomes are kept between runs: <accession>.fna.gz, as NumtTrace keeps them "
                        "(the same folder can serve both tools), and the BLAST database built from it")
    p.add_argument("--nuclear-max-gb", type=float, default=6.0, help="skip genome assemblies larger than this (Gb)")
    p.add_argument("--reads-dir", help="(optional) folder with <SRA>_1.fastq.gz/_2.fastq.gz or <SRA>.fastq.gz; skips the download")
    p.add_argument("--max-reads", type=int, default=5_000_000, help="max reads (spots) downloaded per SRA; 0 = all")
    p.add_argument("--source", choices=["auto", "ncbi", "ena"], default="auto",
                   help="read source: auto = NCBI SRA (sra-tools) and, if it fails, ENA; or only one of them")
    p.add_argument("--prefetch", type=int, default=3, help="libraries downloaded in parallel while the previous one is analysed")
    p.add_argument("--escalate-below", type=float, default=0,
                   help="if mean depth falls below this (x) and the library has more reads, download 4x more and redo (0 = off)")
    p.add_argument("--escalate-max", type=int, default=40_000_000, help="read ceiling when escalating")
    p.add_argument("--platform", choices=["auto", "short", "hifi", "ont"], default="auto")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-depth", type=int, help="minimum depth to call heteroplasmy")
    p.add_argument("--min-maf", type=float, help="minimum minor-allele frequency (0-1)")
    p.add_argument("--error-rate", type=float, help="sequencing error rate for the binomial test")
    p.add_argument("--no-species-check", action="store_true", help="do not check the species registered in the SRA")
    p.add_argument("--mito-reads", action="store_true",
                   help="write the reads that aligned to each mitogenome (both mates) to <out>/mito_reads/<label>[_1|_2].fastq.gz, "
                        "mtDNA and NUMT reads together (input of numttrace parse / screen --reads)")
    p.add_argument("--keep-work", action="store_true", help="keep FASTQ/BAM in <out>/work")
    p.add_argument("--zip", action="store_true", help="zip per_sample/ into details.zip")
    p.add_argument("-v", "--verbose", action="store_true")
    return p.parse_args(argv)


EXTRA_STATS = ["p5_depth", "p95_depth", "pct_ge5x", "pct_ge20x", "pct_ge50x", "fold80", "uniformity_pct", "longest_gap_bp",
               "n_low_regions", "low_region_bp", "min_window_mean", "min_window_start", "gc_depth_r"]


def run_job(job, a, work: Path, out: Path, nuclear: Path | None, reads_future):
    wd = work / job.label
    wd.mkdir(parents=True, exist_ok=True)
    lib_name, lib_taxid = (None, None) if a.no_species_check else fetch.library_species(job.sra)
    sp_status, sp_note = inputs.species_check(lib_name, job.species, job.genome.header)
    if sp_status in ("MISMATCH", "SAME_GENUS"):
        log.warning("%s: species %s - %s", job.sra, sp_status, sp_note)
    reads = reads_future.result()
    cap = a.max_reads or None
    L = len(job.genome.seq)
    while True:
        rclass = a.platform if a.platform != "auto" else mapping.read_class(reads.platform, reads.files)
        mean_len, max_len = mapping.sniff_reads(reads.files[0])
        pad = mapping.pad_length(L, rclass, max_len)
        ref = wd / "ref_padded.fa"
        mapping.write_padded_ref(job.genome.seq, "mito", pad, ref)
        bam = wd / "aln.bam"
        aligner = mapping.map_reads(ref, reads.files, rclass, bam, a.threads)
        res = analysis.analyze(bam, "mito", job.genome.seq, pad, rclass, None,
                               dict(min_depth=a.min_depth, min_maf=a.min_maf, err=a.error_rate))
        # low depth with a truncated library: download more reads and redo (only if requested)
        truncated = (cap and reads.n_spots and reads.n_spots >= cap and reads.source != "local"
                     and (reads.total_spots is None or reads.total_spots > reads.n_spots))   # there are more reads to download
        if a.escalate_below and res.summary["mean_depth"] < a.escalate_below and truncated and cap < a.escalate_max:
            cap = min(cap * 4, a.escalate_max)
            log.info("%s: mean depth %.1fx < %.0fx; downloading up to %d reads", job.sra, res.summary["mean_depth"],
                     a.escalate_below, cap)
            for f in reads.files:
                if wd in f.parents:      # an earlier escalation's reads; the first download may serve other genomes
                    f.unlink(missing_ok=True)
            reads = fetch.get_reads(job.sra, wd, cap, None, a.source)
            continue
        break
    if a.mito_reads:
        rd = out / "mito_reads"
        rd.mkdir(parents=True, exist_ok=True)
        mapping.write_mapped_reads(bam, reads.files, rd / job.label)
    nuc_acc, nuc_note = "", ""
    if not nuclear and not a.no_nuclear_search:   # the species' own nuclear genome, if NCBI has an assembly
        ng = nuclear_mod.get_nuclear_genome(lib_taxid or lib_name or job.species, Path(a.genome_cache).expanduser(), a.nuclear_max_gb)
        nuclear, nuc_acc, nuc_note = ng.db, ng.accession, ng.reason
        if not ng.db:
            log.info("%s: BLAST of NUMTs skipped: %s", job.sra, ng.reason)
    elif nuclear:
        nuc_acc = Path(nuclear).name
    if nuclear:                                   # BLAST once, on the final version of the analysis
        single = wd / "mito.fa"
        single.write_text(f">mito\n{job.genome.seq}\n")
        try:
            res.blast = analysis.blast_numts(single, nuclear, threads=a.threads)
            res.summary["n_numt_blast"] = len(res.blast)
            org = res.blast.attrs.get("organelle_contigs", [])
            if org:
                nuc_note = (nuc_note + "; " if nuc_note else "") + (
                    f"{len(org)} contig(s) of the assembly are the mitogenome itself (left out of the NUMT hits): "
                    + ", ".join(org[:5]) + ("..." if len(org) > 5 else ""))
            analysis.call_numt_haplotypes(res.haplotypes, nuclear, set(org), threads=a.threads)
        except Exception as exc:  # noqa: BLE001 - BLAST problems never fail the sample
            nuc_note = f"BLAST failed ({exc})"
            log.warning("%s: %s", job.sra, nuc_note)
    res.summary["n_numt_haplotypes"] = sum(1 for h in res.haplotypes for side in ("minor", "major")
                                           if h[side] and h[side].get("call") == "NUMT")
    sd = out / "per_sample" / job.label
    sd.mkdir(parents=True, exist_ok=True)
    plots.coverage_fig(res, f"{job.species} ({job.sra})", sd / "coverage.png")
    plots.hetero_fig(res, f"{job.species} ({job.sra})", sd / "heteroplasmy.png")
    cst = coverage_stats.compute(res.depth.tolist(), job.genome.seq)
    plots.coverage_stats_fig(res.depth, cst, f"{job.species} ({job.sra})", sd / "coverage_stats.png")
    pd.DataFrame({"pos": range(1, L + 1), "depth": res.depth}).to_csv(sd / "depth.tsv", sep="\t", index=False)
    res.summary.update({k: cst[k] for k in EXTRA_STATS})
    res.summary.update(label=job.label, species=job.species, sra=job.sra, genome=job.genome.name,
                       platform=rclass, aligner=aligner, library_species=lib_name or "", library_taxid=lib_taxid or "",
                       species_check=sp_status, species_note=sp_note,
                       nuclear_genome=nuc_acc, nuclear_note=nuc_note)
    return dict(species=job.species, sra=job.sra, genome=job.genome.name, platform=rclass, aligner=aligner,
                n_reads=reads.n_spots or "?", summary=res.summary, res=res,
                cov_png=sd / "coverage.png", het_png=sd / "heteroplasmy.png", cst_png=sd / "coverage_stats.png",
                cst=cst)


def write_numt_fasta(samples, path: Path, all_path: Path):
    """The NUMTs seen in each library's reads, for NumtTrace (search, screen, pannumt, parse): per linked block,
    the haplotype the nuclear genome calls NUMT (path); both haplotypes of every block, with the call, go to
    all_path (without a nuclear genome every call is 'undetermined')."""
    with open(path, "w") as numt, open(all_path, "w") as both:
        for s in samples:
            lab = re.sub(r"[^A-Za-z0-9_.-]", "_", s["summary"]["label"])
            sp = s["summary"].get("library_species") or s["species"]
            for k, h in enumerate(s["res"].haplotypes, 1):
                for side in ("minor", "major"):
                    x = h[side]
                    if not x:
                        continue
                    nid = x.get("nuclear_identity")
                    head = (f"{sp} [mito={s['genome']}:{h['start']}-{h['end']}] [allele={side}] [reads={x['reads']}] "
                            f"[identity_to_assembly={x['identity_to_assembly']}%] "
                            f"[nuclear_identity={'%.2f%%' % nid if nid is not None else 'NA'}] "
                            f"[mito_identity={'%.2f%%' % x['mito_identity'] if x.get('mito_identity') is not None else 'NA'}] "
                            f"[call={x.get('call', 'undetermined')}] [library={s['sra']}]")
                    body = "\n".join(x["seq"][i:i + 70] for i in range(0, len(x["seq"]), 70)) + "\n"
                    both.write(f">{lab}_block{k}_{side} {head}\n{body}")
                    if x.get("call") == "NUMT":
                        numt.write(f">{lab}_numt{k} {head}\n{body}")


def numt_table(samples) -> pd.DataFrame:
    rows = []
    for s in samples:
        r, lab = s["res"], s["summary"]["label"]
        for x in r.numt.itertuples():
            rows.append((lab, "divergent_reads", x.start, x.end, f"{x.n_divergent_reads} reads; max {x.max_frac_divergent:.1%}"))
        for g in filter(None, s["summary"]["numt_blocks"].split(";")):
            a, b = g.split("-")
            rows.append((lab, "linked_variants", int(a), int(b), ">=3 minor alleles co-occurring on the same reads"))
        for x in r.breakpoints.itertuples():
            rows.append((lab, "recurrent_clipping", x.pos, x.pos, f"{x.side} side; {x.n_clipped} reads ({x.frac:.1%})"))
        if r.blast is not None:
            for x in r.blast.itertuples():
                rows.append((lab, "nuclear_blast", min(x.mito_start, x.mito_end), max(x.mito_start, x.mito_end),
                             f"{x.nuclear_contig}:{min(x.sstart, x.send)}-{max(x.sstart, x.send)}; {x.pident:.1f}% id; "
                             f"{x.length} bp"))
    return pd.DataFrame(rows, columns=["sample", "evidence", "start", "end", "detail"])


def main(argv=None) -> int:
    a = parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if a.verbose else logging.INFO, format="%(asctime)s %(message)s", stream=sys.stderr)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs, warnings = inputs.build_jobs(a.fasta, a.table)
    for w in warnings:
        log.warning(w)
    work = out / "work" if a.keep_work else Path(tempfile.mkdtemp(prefix="mitocoverage_"))
    nuclear = Path(a.nuclear) if a.nuclear else None
    samples, errors = [], []
    reads_dir = Path(a.reads_dir) if a.reads_dir else None
    # downloads (the bottleneck: network) run in parallel, ahead of the analysis, which proceeds in order
    # a library shared by several genomes (e.g. one mitogenome assembled several ways) is downloaded once,
    # and deleted after the last genome that uses it
    pool = ThreadPoolExecutor(max(1, a.prefetch))
    downloads = {}

    def lib_dir(sra):
        return work / "_reads" / re.sub(r"[^\w.-]", "_", sra)

    def prefetch(k):
        if k < len(jobs) and jobs[k].sra not in downloads:
            sra = jobs[k].sra
            downloads[sra] = pool.submit(fetch.get_reads, sra, lib_dir(sra), a.max_reads or None, reads_dir, a.source)

    for k in range(max(1, a.prefetch)):
        prefetch(k)
    for i, job in enumerate(jobs, 1):
        prefetch(i - 1 + max(1, a.prefetch))
        log.info("[%d/%d] %s (%s)", i, len(jobs), job.species, job.sra)
        try:
            samples.append(run_job(job, a, work, out, nuclear, downloads[job.sra]))
        except Exception as exc:     # one failing library does not bring down the others
            log.exception("failure in %s", job.label)
            errors.append(f"{job.species} ({job.sra}): {exc}")
        if not a.keep_work:
            shutil.rmtree(work / job.label, ignore_errors=True)
        if all(j.sra != job.sra for j in jobs[i:]):
            downloads.pop(job.sra, None)
            if not a.keep_work:
                shutil.rmtree(lib_dir(job.sra), ignore_errors=True)
    pool.shutdown(wait=False)
    if not a.keep_work:
        shutil.rmtree(work, ignore_errors=True)
    cols = ["label", "species", "sra", "genome", "library_species", "species_check", "status", "status_reason", "platform", "aligner", "length", "mean_depth", "median_depth",
            "sd_depth", "min_depth", "max_depth", "cv", "pct_ge1", "pct_ge10", "pct_ge30", "pct_ge100", "uniformity_0.2x",
            "junction_reads", "circular_support", "n_gaps", "gap_bp", "n_alignments", "median_divergence",
            "n_heteroplasmy", "n_numt_sites", "n_linked_haplotype", "n_artifact_sites", "n_unsupported_bases", "n_consensus_mismatch", "n_numt_regions_reads",
            "n_breakpoints", "n_numt_blast", "nuclear_genome", "numt_blocks", "n_numt_haplotypes", "n_possible_mixture", "mixture_maf_median", "n_spikes",
            "spike_bp", "spike_max_fold", "spike_adapter", "mean_depth_no_spike"] + EXTRA_STATS
    summ = pd.DataFrame([s["summary"] for s in samples]).reindex(columns=cols)
    summ.to_csv(out / "summary.tsv", sep="\t", index=False)
    coverage_stats.write_tsv(out / "coverage_stats.tsv", [
        {"sample": s["summary"]["label"], "contig": s["genome"], **s["cst"]} for s in samples])
    pd.concat([s["res"].spikes.assign(sample=s["summary"]["label"]) for s in samples] or [pd.DataFrame()],
              ignore_index=True).to_csv(out / "depth_spikes.tsv", sep="\t", index=False)
    sites = pd.concat([s["res"].sites.assign(sample=s["summary"]["label"], genome=s["genome"]) for s in samples if len(s["res"].sites)] or
                      [pd.DataFrame()], ignore_index=True)
    sites.to_csv(out / "heteroplasmy_sites.tsv", sep="\t", index=False)
    numt_table(samples).to_csv(out / "numt_candidates.tsv", sep="\t", index=False)
    write_numt_fasta(samples, out / "numt_haplotypes.fasta", out / "block_haplotypes.fasta")
    pd.concat([s["res"].windows.assign(sample=s["summary"]["label"]) for s in samples] or [pd.DataFrame()]).to_csv(
        out / "coverage_windows.tsv", sep="\t", index=False)
    overview = None
    if samples:
        overview = out / "overview.png"
        plots.overview_fig([s["summary"] for s in samples], overview)
    (out / "summary.json").write_text(json.dumps({"version": __version__, "warnings": warnings, "errors": errors,
                                                  "samples": [s["summary"] for s in samples]}, indent=1, default=str))
    report.build(out, summ, samples, overview, warnings, errors, __version__)
    if a.zip:
        with zipfile.ZipFile(out / "details.zip", "w", zipfile.ZIP_DEFLATED) as z:
            for f in (out / "per_sample").rglob("*"):
                if f.is_file():
                    z.write(f, f.relative_to(out))
    return 1 if errors and not samples else 0     # no matches: report with warnings only, exit code 0


if __name__ == "__main__":
    sys.exit(main())
