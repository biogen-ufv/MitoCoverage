"""Find, download and index the species' nuclear genome (NCBI Datasets) so NUMTs can be located by BLAST.

Everything here is best effort: no assembly for the species, a genome that is too large, a network or
BLAST failure -> `NuclearGenome.db` is None with a reason, and the analysis goes on without BLAST."""
from __future__ import annotations

import fcntl
import gzip
import json
import logging
import os
import re
import shutil
import subprocess
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

log = logging.getLogger("mitocoverage")
API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxid}/dataset_report?page_size=1000"
FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all/{db}/{a}/{b}/{c}/{acc}_{name}/{acc}_{name}_genomic.fna.gz"
LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
_lock = threading.Lock()          # one genome is downloaded/indexed at a time; samples of a species share it


@dataclass
class NuclearGenome:
    db: Optional[Path] = None     # BLAST database prefix; None = not available
    accession: str = ""
    reason: str = ""              # why there is no database (or a short note)


def _get_json(url: str, tries: int = 4):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "mitocoverage"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {}
            err = exc
        except Exception as exc:  # noqa: BLE001
            err = exc
        time.sleep(2 * (i + 1))
    raise RuntimeError(f"NCBI Datasets query failed: {err}")


def choose_assembly(reports: list, max_bytes: int, cached: frozenset = frozenset()) -> Optional[dict]:
    """Best assembly: one already in the cache (a genome NumtTrace or an earlier run downloaded: any
    current assembly of the species serves the NUMT BLAST), then reference/representative, then assembly
    level, then contiguity (N50)."""
    good = []
    for r in reports:
        info, st = r.get("assembly_info", {}), r.get("assembly_stats", {})
        if info.get("assembly_status", "current") != "current":
            continue
        if int(st.get("total_sequence_length", 0) or 0) > max_bytes or not st.get("total_sequence_length"):
            continue
        if "atypical" in json.dumps(info.get("atypical", {})).lower() and info.get("atypical", {}).get("is_atypical"):
            continue
        cat = info.get("refseq_category", "")
        good.append(((0 if r["accession"] in cached else 1,
                      0 if cat == "reference genome" else 1 if cat == "representative genome" else 2,
                      0 if r["accession"].startswith("GCF_") else 1,
                      LEVEL_RANK.get(info.get("assembly_level", ""), 4),
                      -int(st.get("contig_n50", 0) or 0)), r))
    return min(good, key=lambda x: x[0])[1] if good else None


def find_assembly(taxon: str, max_gb: float, cache: Optional[Path] = None) -> Optional[dict]:
    data = _get_json(API.format(taxid=urllib.parse.quote(str(taxon), safe="")))
    cached = frozenset(f.name[:-len(".fna.gz")] for f in cache.glob("GC[AF]_*.fna.gz")) if cache and cache.is_dir() \
        else frozenset()
    return choose_assembly(data.get("reports", []), int(max_gb * 1e9), cached)


def ftp_url(report: dict) -> str:
    acc = report["accession"]
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", report["assembly_info"]["assembly_name"])
    m = re.match(r"(GC[AF])_(\d{3})(\d{3})(\d{3})", acc)
    return FTP.format(db=m.group(1), a=m.group(2), b=m.group(3), c=m.group(4), acc=acc, name=name)


def _download(url: str, dest: Path, tries: int = 30) -> None:
    """Resumable HTTPS download (Range); gives up after `tries` consecutive failures."""
    fails = 0
    while True:
        have = dest.stat().st_size if dest.exists() else 0
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-", "User-Agent": "mitocoverage"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                total = have + int(r.headers.get("Content-Length", 0)) if r.status == 206 else int(r.headers.get("Content-Length", 0))
                if r.status == 200 and have:
                    have = 0
                with open(dest, "ab" if r.status == 206 else "wb") as fh:
                    while True:
                        chunk = r.read(1 << 20)
                        if not chunk:
                            break
                        fh.write(chunk)
                        fails = 0
            if total and dest.stat().st_size >= total:
                return
        except urllib.error.HTTPError as exc:
            if exc.code == 416:           # already complete
                return
            fails += 1
        except Exception:  # noqa: BLE001
            fails += 1
        if fails >= tries:
            raise RuntimeError(f"download of {url} failed")
        time.sleep(min(5 * (fails + 1), 60))


def _is_mito_header(h: str) -> bool:
    return bool(re.search(r"mitochondri|\bmtDNA\b|\bchrM[T]?\b", h, re.I))


def build_db(url: str, cache: Path, prefix: str) -> Path:
    """The genome FASTA <prefix>.fna.gz (downloaded unless already in the cache: NumtTrace keeps its genomes
    under the same name, so one folder serves both tools), without mitochondrial records, as a BLAST database.
    The .fna.gz is kept for the other tool; the download holds NumtTrace's lock (<prefix>.fna.gz.lock)."""
    cache.mkdir(parents=True, exist_ok=True)
    gz = cache / f"{prefix}.fna.gz"
    fa = cache / f"{prefix}.nuclear.fna"
    try:
        with open(str(gz) + ".lock", "w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not gz.exists():
                part = cache / f"{prefix}.fna.gz.part"
                _download(url, part)
                os.replace(part, gz)
        return _build_db(cache, prefix, gz, fa)
    except BaseException:        # no half-built files (a database that is not there is simply skipped later)
        fa.unlink(missing_ok=True)
        (cache / f"{prefix}.fna.gz.part").unlink(missing_ok=True)
        for f in cache.glob(f"{prefix}.n*"):
            if not f.name.endswith(".fna.gz"):
                f.unlink(missing_ok=True)
        raise


def _build_db(cache: Path, prefix: str, gz: Path, fa: Path) -> Path:
    kept = 0
    with gzip.open(gz, "rt") as src, open(fa, "w") as dst:
        keep = True
        for line in src:
            if line[0] == ">":
                keep = not _is_mito_header(line)
                kept += keep
            if keep:
                dst.write(line)
    if not kept:
        raise RuntimeError("no nuclear sequences in the assembly")
    db = cache / prefix
    p = subprocess.run(["makeblastdb", "-in", str(fa), "-dbtype", "nucl", "-out", str(db), "-parse_seqids"],
                       capture_output=True, text=True)
    if p.returncode:        # headers that -parse_seqids cannot handle
        p = subprocess.run(["makeblastdb", "-in", str(fa), "-dbtype", "nucl", "-out", str(db)], capture_output=True, text=True)
        if p.returncode:
            raise RuntimeError(f"makeblastdb failed: {p.stderr[-200:]}")
    fa.unlink(missing_ok=True)
    return db


def get_nuclear_genome(taxon: Optional[str], cache: Path, max_gb: float = 6.0) -> NuclearGenome:
    """The BLAST database of the species' nuclear genome, or NuclearGenome(db=None, reason=...)."""
    if not taxon:
        return NuclearGenome(reason="no species for the library")
    if not shutil.which("makeblastdb") or not shutil.which("blastn"):
        return NuclearGenome(reason="BLAST+ not installed")
    try:
        with _lock:
            rep = find_assembly(taxon, max_gb, cache)
            if rep is None:
                return NuclearGenome(reason=f"no nuclear genome assembly (<= {max_gb:g} GB) for '{taxon}'")
            acc = rep["accession"]
            db = cache / acc
            if (db.parent / f"{acc}.ok").exists():
                return NuclearGenome(db, acc)
            log.info("nuclear genome for %s: %s (%s, %.2f Gb); downloading and indexing", taxon, acc,
                     rep["assembly_info"].get("assembly_level", "?"), int(rep["assembly_stats"]["total_sequence_length"]) / 1e9)
            build_db(ftp_url(rep), cache, acc)
            (cache / f"{acc}.ok").write_text(rep["assembly_info"]["assembly_name"] + "\n")
            return NuclearGenome(db, acc)
    except Exception as exc:  # noqa: BLE001
        return NuclearGenome(reason=f"nuclear genome unavailable ({exc})")
