"""Obtenção das reads: pasta local -> ENA (streaming parcial) -> sra-tools."""
from __future__ import annotations

import gzip
import logging
import shutil
import subprocess
import time
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

log = logging.getLogger("mitocoverage")
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
RETRIES = 3


class FetchError(RuntimeError):
    pass


@dataclass
class Reads:
    accession: str
    files: List[Path]         # 1 (single/long) ou 2 (R1,R2) arquivos
    platform: str             # ILLUMINA | PACBIO | ONT | UNKNOWN
    paired: bool
    n_spots: Optional[int] = None
    source: str = ""


def _open_url(url: str, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "mitocoverage"})
    return urllib.request.urlopen(req, timeout=timeout)


def ena_metadata(acc: str) -> dict:
    q = urllib.parse.urlencode({
        "accession": acc, "result": "read_run", "format": "tsv",
        "fields": "run_accession,instrument_platform,instrument_model,library_layout,fastq_ftp,fastq_bytes,read_count",
    })
    with _open_url(f"{ENA}?{q}") as r:
        lines = r.read().decode().strip().splitlines()
    if len(lines) < 2:
        raise FetchError(f"{acc}: não encontrado no ENA")
    return dict(zip(lines[0].split("\t"), lines[1].split("\t")))


def library_species(acc: str):
    """(nome científico, tax_id) registrados no ENA/SRA para a corrida; (None, None) se indisponível."""
    q = urllib.parse.urlencode({"accession": acc, "result": "read_run", "format": "tsv",
                                "fields": "run_accession,scientific_name,tax_id"})
    try:
        with _open_url(f"{ENA}?{q}", timeout=30) as r:
            lines = r.read().decode().strip().splitlines()
        row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
        return row.get("scientific_name") or None, row.get("tax_id") or None
    except Exception as exc:
        log.warning("%s: não consegui obter a espécie registrada (%s)", acc, exc)
        return None, None


def normalize_platform(platform: str, model: str = "") -> str:
    p = (platform + " " + model).upper()
    if "OXFORD" in p or "NANOPORE" in p or "MINION" in p or "PROMETHION" in p:
        return "ONT"
    if "PACBIO" in p or "SEQUEL" in p or "REVIO" in p:
        return "PACBIO"
    if any(k in p for k in ("ILLUMINA", "HISEQ", "NOVASEQ", "NEXTSEQ", "BGI", "DNBSEQ", "MISEQ")):
        return "ILLUMINA"
    return "UNKNOWN"


def _stream(url: str, dest: Path, max_reads: Optional[int]) -> int:
    n = 0
    with _open_url(url) as resp, gzip.GzipFile(fileobj=resp) as gz, gzip.open(dest, "wb", compresslevel=1) as out:
        while True:
            rec = [gz.readline() for _ in range(4)]
            if not rec[0] or not rec[3]:
                break
            out.writelines(rec)
            n += 1
            if max_reads and n >= max_reads:
                break
    return n


def fetch_ena(acc: str, dest: Path, max_reads: Optional[int]) -> Reads:
    meta = ena_metadata(acc)
    urls = [u for u in meta.get("fastq_ftp", "").split(";") if u]
    if not urls:
        raise FetchError(f"{acc}: sem FASTQ no ENA")
    platform = normalize_platform(meta.get("instrument_platform", ""), meta.get("instrument_model", ""))
    paired = sorted(u for u in urls if u.endswith(("_1.fastq.gz", "_2.fastq.gz")))
    if len(paired) == 2:
        urls, is_paired = paired, True
    else:
        urls = [u for u in urls if not u.endswith("_2.fastq.gz")][:1] or urls[:1]
        is_paired = False
    files, counts = [], []
    for i, u in enumerate(urls, 1):
        out = dest / f"{acc}_{i}.fastq.gz"
        for attempt in range(1, RETRIES + 1):
            try:
                log.info("%s: baixando %s (%s) do ENA", acc, Path(u).name,
                         f"primeiras {max_reads} reads" if max_reads else "completo")
                counts.append(_stream("https://" + u, out, max_reads))
                break
            except Exception as exc:       # rede instável: tenta de novo
                if attempt == RETRIES:
                    raise FetchError(f"{acc}: falha no ENA: {exc}") from exc
                time.sleep(5 * attempt)
        files.append(out)
    if is_paired and counts[0] != counts[1]:
        raise FetchError(f"{acc}: R1/R2 com números de reads diferentes ({counts[0]} vs {counts[1]})")
    return Reads(acc, files, platform, is_paired, counts[0], "ENA")


def fetch_sratools(acc: str, dest: Path, max_reads: Optional[int]) -> Reads:
    tool = shutil.which("fastq-dump") if max_reads else (shutil.which("fasterq-dump") or shutil.which("fastq-dump"))
    if not tool:
        raise FetchError(f"{acc}: sra-tools não instalado")
    tmp = dest / f"{acc}_sra"
    tmp.mkdir(parents=True, exist_ok=True)
    cmd = [tool, "--split-3", "--skip-technical", "-O", str(tmp)]
    if Path(tool).name == "fastq-dump" and max_reads:
        cmd += ["-X", str(max_reads)]
    elif Path(tool).name == "fasterq-dump":
        cmd += ["-t", str(tmp)]
    proc = subprocess.run(cmd + [acc], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        raise FetchError(f"{acc}: {Path(tool).name} falhou: {proc.stdout[-300:]}")
    fq = sorted(tmp.glob(f"{acc}*.fastq"))
    pair = [f for f in fq if f.name.endswith(("_1.fastq", "_2.fastq"))]
    use, paired = (pair, True) if len(pair) == 2 else ([f for f in fq if f.name == f"{acc}.fastq"] or fq[:1], False)
    if not use:
        raise FetchError(f"{acc}: sra-tools não gerou FASTQ")
    files = []
    for f in use:
        g = dest / (f.name + ".gz")
        with open(f, "rb") as fi, gzip.open(g, "wb", compresslevel=1) as fo:
            shutil.copyfileobj(fi, fo)
        files.append(g)
    shutil.rmtree(tmp, ignore_errors=True)
    return Reads(acc, files, "UNKNOWN", paired, None, "sra-tools")


def find_local(acc: str, reads_dir: Path) -> Optional[Reads]:
    for ext in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        r1, r2, one = (reads_dir / f"{acc}_1{ext}", reads_dir / f"{acc}_2{ext}", reads_dir / f"{acc}{ext}")
        if r1.exists() and r2.exists():
            return Reads(acc, [r1, r2], "UNKNOWN", True, None, "local")
        if one.exists():
            return Reads(acc, [one], "UNKNOWN", False, None, "local")
    return None


def get_reads(acc: str, dest: Path, max_reads: Optional[int], reads_dir: Optional[Path] = None) -> Reads:
    dest.mkdir(parents=True, exist_ok=True)
    if reads_dir:
        local = find_local(acc, Path(reads_dir))
        if local:
            return local
    try:
        return fetch_ena(acc, dest, max_reads)
    except Exception as exc:
        log.warning("%s: ENA indisponível (%s); tentando sra-tools", acc, exc)
        return fetch_sratools(acc, dest, max_reads)
