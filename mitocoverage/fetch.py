"""Obtenção das reads: pasta local -> ENA (streaming parcial) -> sra-tools."""
from __future__ import annotations

import gzip
import logging
import shutil
import subprocess
import threading
import time
import urllib.parse
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

log = logging.getLogger("mitocoverage")
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
RETRIES = 3
MIN_RATE = 50 * 1024          # bytes/s abaixo disto por 30 s: derruba a conexão e retoma com Range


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
    total_spots: Optional[int] = None     # reads da biblioteca inteira (ENA), se conhecido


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


_CONN = threading.BoundedSemaphore(4)       # no máx. 4 conexões simultâneas ao ENA, qualquer que seja o paralelismo


def _ranged_download(url: str, dest: Path, nbytes: int, tries: int = 10) -> None:
    """Baixa os primeiros `nbytes` bytes de `url` em `dest`, retomando com Range depois de qualquer queda.
    Um .gz truncado ainda decodifica até onde chegou, então o prefixo basta para pegar as N primeiras reads."""
    attempt = 0
    while True:
        pos = dest.stat().st_size if dest.exists() else 0
        if pos >= nbytes:
            return
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "mitocoverage", "Range": f"bytes={pos}-{nbytes - 1}"})
            with _CONN, urllib.request.urlopen(req, timeout=30) as r:
                if pos and r.status != 206:           # servidor ignorou o Range: recomeça do zero
                    pos = 0
                mark, mark_pos = time.monotonic(), pos
                with open(dest, "ab" if pos else "wb") as out:
                    while pos < nbytes:
                        chunk = r.read(1 << 16)
                        if not chunk:
                            break
                        out.write(chunk)
                        pos += len(chunk)
                        now = time.monotonic()
                        if now - mark >= 30:           # vigia: o ENA às vezes "goteja" bytes sem nunca cair
                            if (pos - mark_pos) / (now - mark) < MIN_RATE:
                                raise OSError(f"download lento demais ({(pos - mark_pos) / (now - mark) / 1024:.0f} KB/s)")
                            mark, mark_pos = now, pos
            if pos >= nbytes or (dest.stat().st_size and r.headers.get("Content-Range", "").endswith("/" + str(pos))):
                return
            raise OSError("conexão encerrada antes do fim do trecho")
        except Exception:
            attempt += 1
            if attempt > tries:
                raise
            time.sleep(min(90, 5 * 2 ** attempt))     # recusas do ENA duram minutos: recuo exponencial até 90 s     # ENA recusa conexões quando é muito exigido: espera e retoma


def _records(path: Path):
    """Registros FASTQ completos de um .gz possivelmente truncado (para no último registro íntegro)."""
    with open(path, "rb") as raw, gzip.GzipFile(fileobj=raw) as gz:
        try:
            while True:
                rec = [gz.readline() for _ in range(4)]
                if not rec[3].endswith(b"\n"):
                    return
                yield rec
        except (EOFError, OSError, zlib.error):
            return


def _write_reads(srcs: List[Path], outs: List[Path], max_reads: Optional[int]) -> int:
    """Copia as primeiras `max_reads` reads; com pares, só pares completos (mesmo número nos dois arquivos)."""
    n = 0
    fhs = [gzip.open(o, "wb", compresslevel=1) for o in outs]
    try:
        for recs in zip(*[_records(sp) for sp in srcs]):
            for fh, rec in zip(fhs, recs):
                fh.writelines(rec)
            n += 1
            if max_reads and n >= max_reads:
                break
    finally:
        for fh in fhs:
            fh.close()
    return n


def fetch_ena(acc: str, dest: Path, max_reads: Optional[int]) -> Reads:
    meta = ena_metadata(acc)
    urls = [u for u in meta.get("fastq_ftp", "").split(";") if u]
    sizes = [int(x) for x in meta.get("fastq_bytes", "").split(";") if x.isdigit()]
    if not urls:
        raise FetchError(f"{acc}: sem FASTQ no ENA")
    if len(sizes) != len(urls):
        sizes = [0] * len(urls)
    platform = normalize_platform(meta.get("instrument_platform", ""), meta.get("instrument_model", ""))
    pairs = sorted((u, z) for u, z in zip(urls, sizes) if u.endswith(("_1.fastq.gz", "_2.fastq.gz")))
    if len(pairs) == 2:
        chosen, is_paired = pairs, True
    else:
        chosen = [(u, z) for u, z in zip(urls, sizes) if not u.endswith("_2.fastq.gz")][:1] or [(urls[0], sizes[0])]
        is_paired = False
    total_reads = int(meta["read_count"]) if meta.get("read_count", "").isdigit() else 0
    parts = [dest / f"{acc}_{i}.part.gz" for i in range(1, len(chosen) + 1)]
    files = [dest / f"{acc}_{i}.fastq.gz" for i in range(1, len(chosen) + 1)]

    def target(size: int, grow: float) -> int:
        """Bytes do .gz que cobrem `max_reads` reads (com folga); o arquivo todo se não houver limite."""
        if not max_reads:
            return size or (1 << 40)
        if not size:
            return int(max_reads * 120 * grow)
        frac = min(1.0, max_reads / total_reads) if total_reads else 1.0
        return min(size, int(size * frac * 1.15 * grow) + (1 << 20))

    n = 0
    for grow in (1.0, 1.6, 2.6, 4.0):
        log.info("%s: baixando %d arquivo(s) do ENA (%s)", acc, len(chosen),
                 f"primeiras {max_reads} reads" if max_reads else "completo")
        try:
            with ThreadPoolExecutor(len(chosen)) as ex:
                list(ex.map(lambda t: _ranged_download(("https://" + t[0][0]), t[1], target(t[0][1], grow)),
                            list(zip(chosen, parts))))
        except Exception as exc:
            raise FetchError(f"{acc}: falha no ENA: {exc}") from exc
        n = _write_reads(parts, files, max_reads)
        done_all = all(not z or p.stat().st_size >= z for (_, z), p in zip(chosen, parts))
        if not max_reads or n >= max_reads or done_all:
            break
    for p in parts:
        p.unlink(missing_ok=True)
    if n == 0:
        raise FetchError(f"{acc}: nenhuma read legível vinda do ENA")
    return Reads(acc, files, platform, is_paired, n, "ENA", total_reads or None)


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
