"""Linha de comando: mitocoverage --fasta genomas.fasta --table especies.csv -o saida/"""
from __future__ import annotations

import argparse
import json
import logging
import shutil
import sys
import tempfile
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from . import __version__, analysis, coverage_stats, fetch, inputs, mapping, plots, report

log = logging.getLogger("mitocoverage")


def parse_args(argv=None):
    p = argparse.ArgumentParser(prog="mitocoverage", description=__doc__)
    p.add_argument("--fasta", required=True, help="multifasta com os mitogenomas")
    p.add_argument("--table", required=True, help="CSV/TSV/XLSX: espécie + SRA")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--nuclear", help="(opcional) genoma nuclear em FASTA, para BLAST de NUMTs")
    p.add_argument("--reads-dir", help="(opcional) pasta com <SRA>_1.fastq.gz/_2.fastq.gz ou <SRA>.fastq.gz; evita download")
    p.add_argument("--max-reads", type=int, default=5_000_000, help="máx. de reads (spots) baixadas por SRA; 0 = todas")
    p.add_argument("--source", choices=["auto", "ncbi", "ena"], default="auto",
                   help="origem das reads: auto = NCBI SRA (sra-tools) e, se falhar, ENA; ou só uma das duas")
    p.add_argument("--prefetch", type=int, default=3, help="amostras baixadas em paralelo enquanto a anterior é analisada")
    p.add_argument("--escalate-below", type=float, default=0,
                   help="se a profundidade média ficar abaixo disto (x) e a biblioteca tiver mais reads, baixa 4x mais e refaz (0 = desligado)")
    p.add_argument("--escalate-max", type=int, default=40_000_000, help="teto de reads ao escalar")
    p.add_argument("--platform", choices=["auto", "short", "hifi", "ont"], default="auto")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--min-depth", type=int, help="profundidade mínima para chamar heteroplasmia")
    p.add_argument("--min-maf", type=float, help="frequência mínima do alelo menor (0-1)")
    p.add_argument("--error-rate", type=float, help="taxa de erro de sequenciamento p/ teste binomial")
    p.add_argument("--no-species-check", action="store_true", help="não consulta a espécie registrada no SRA")
    p.add_argument("--keep-work", action="store_true", help="mantém FASTQ/BAM em <out>/work")
    p.add_argument("--zip", action="store_true", help="compacta per_sample/ em details.zip")
    p.add_argument("-v", "--verbose", action="store_true")
    return p.parse_args(argv)


EXTRA_STATS = ["p5_depth", "p95_depth", "pct_ge5x", "pct_ge20x", "pct_ge50x", "fold80", "uniformity_pct", "longest_gap_bp",
               "n_low_regions", "low_region_bp", "min_window_mean", "min_window_start", "gc_depth_r"]


def run_job(job, a, work: Path, out: Path, nuclear: Path | None, reads_future):
    wd = work / job.label
    wd.mkdir(parents=True, exist_ok=True)
    lib_name, lib_taxid = (None, None) if a.no_species_check else fetch.library_species(job.sra)
    sp_status, sp_note = inputs.species_check(lib_name, job.species, job.genome.header)
    if sp_status in ("DIVERGENTE", "MESMO_GENERO"):
        log.warning("%s: espécie %s — %s", job.sra, sp_status, sp_note)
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
        # profundidade baixa com a biblioteca truncada: baixa mais reads e refaz (só se pedido)
        truncated = (cap and reads.n_spots and reads.n_spots >= cap and reads.source != "local"
                     and (reads.total_spots is None or reads.total_spots > reads.n_spots))   # há mais reads a baixar
        if a.escalate_below and res.summary["mean_depth"] < a.escalate_below and truncated and cap < a.escalate_max:
            cap = min(cap * 4, a.escalate_max)
            log.info("%s: profundidade média %.1fx < %.0fx; baixando até %d reads", job.sra, res.summary["mean_depth"],
                     a.escalate_below, cap)
            for f in reads.files:
                f.unlink(missing_ok=True)
            reads = fetch.get_reads(job.sra, wd, cap, None, a.source)
            continue
        break
    if nuclear:                                   # BLAST uma vez, na versão final da análise
        single = wd / "mito.fa"
        single.write_text(f">mito\n{job.genome.seq}\n")
        res.blast = analysis.blast_numts(single, nuclear)
        res.summary["n_numt_blast"] = len(res.blast)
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
                       species_check=sp_status, species_note=sp_note)
    return dict(species=job.species, sra=job.sra, genome=job.genome.name, platform=rclass, aligner=aligner,
                n_reads=reads.n_spots or "?", summary=res.summary, res=res,
                cov_png=sd / "coverage.png", het_png=sd / "heteroplasmy.png", cst_png=sd / "coverage_stats.png",
                cst=cst)


def numt_table(samples) -> pd.DataFrame:
    rows = []
    for s in samples:
        r, lab = s["res"], s["summary"]["label"]
        for x in r.numt.itertuples():
            rows.append((lab, "reads_divergentes", x.start, x.end, f"{x.n_divergent_reads} reads; máx {x.max_frac_divergent:.1%}"))
        for g in filter(None, s["summary"]["numt_blocks"].split(";")):
            a, b = g.split("-")
            rows.append((lab, "variantes_ligadas", int(a), int(b), "≥3 alelos menores co-ocorrentes nas mesmas reads"))
        for x in r.breakpoints.itertuples():
            rows.append((lab, "clipagem_recorrente", x.pos, x.pos, f"lado {x.side}; {x.n_clipped} reads ({x.frac:.1%})"))
        if r.blast is not None:
            for x in r.blast.itertuples():
                rows.append((lab, "blast_nuclear", min(x.mito_start, x.mito_end), max(x.mito_start, x.mito_end),
                             f"{x.nuclear_contig}; {x.pident:.1f}% id; {x.length} pb"))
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
    # os downloads (gargalo: rede/ENA) correm em paralelo, à frente da análise, que segue em ordem
    pool = ThreadPoolExecutor(max(1, a.prefetch))
    futures = {}

    def prefetch(k):
        if k < len(jobs) and k not in futures:
            j = jobs[k]
            futures[k] = pool.submit(fetch.get_reads, j.sra, work / j.label, a.max_reads or None, reads_dir, a.source)

    for k in range(max(1, a.prefetch)):
        prefetch(k)
    for i, job in enumerate(jobs, 1):
        prefetch(i - 1 + max(1, a.prefetch))
        log.info("[%d/%d] %s (%s)", i, len(jobs), job.species, job.sra)
        try:
            samples.append(run_job(job, a, work, out, nuclear, futures.pop(i - 1)))
        except Exception as exc:     # uma biblioteca com problema não derruba as demais
            log.exception("falha em %s", job.label)
            errors.append(f"{job.species} ({job.sra}): {exc}")
        if not a.keep_work:
            shutil.rmtree(work / job.label, ignore_errors=True)
    pool.shutdown(wait=False)
    if not a.keep_work:
        shutil.rmtree(work, ignore_errors=True)
    cols = ["label", "species", "sra", "genome", "library_species", "species_check", "status", "status_reason", "platform", "aligner", "length", "mean_depth", "median_depth",
            "sd_depth", "min_depth", "max_depth", "cv", "pct_ge1", "pct_ge10", "pct_ge30", "pct_ge100", "uniformity_0.2x",
            "junction_reads", "circular_support", "n_gaps", "gap_bp", "n_alignments", "median_divergence",
            "n_heteroplasmy", "n_numt_sites", "n_linked_haplotype", "n_artifact_sites", "n_consensus_mismatch", "n_numt_regions_reads",
            "n_breakpoints", "n_numt_blast", "numt_blocks"] + EXTRA_STATS
    summ = pd.DataFrame([s["summary"] for s in samples]).reindex(columns=cols)
    summ.to_csv(out / "summary.tsv", sep="\t", index=False)
    coverage_stats.write_tsv(out / "coverage_stats.tsv", [
        {"sample": s["summary"]["label"], "contig": s["genome"], **s["cst"]} for s in samples])
    sites = pd.concat([s["res"].sites.assign(sample=s["summary"]["label"]) for s in samples if len(s["res"].sites)] or
                      [pd.DataFrame()], ignore_index=True)
    sites.to_csv(out / "heteroplasmy_sites.tsv", sep="\t", index=False)
    numt_table(samples).to_csv(out / "numt_candidates.tsv", sep="\t", index=False)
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
    return 1 if errors and not samples else 0     # sem correspondências: relatório só com avisos, saída 0


if __name__ == "__main__":
    sys.exit(main())
