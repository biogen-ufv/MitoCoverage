"""Read mapping onto the mitogenome (circular reference handled by duplicating the start)."""
from __future__ import annotations

import gzip
import logging
import shutil
import subprocess
from pathlib import Path
from typing import List, Tuple

log = logging.getLogger("mitocoverage")
LONG_MEAN = 600


class MapError(RuntimeError):
    pass


def sniff_reads(path: Path, n: int = 2000) -> Tuple[float, int]:
    """(mean, max) length of the first reads: decides short vs. long when the platform is unknown."""
    op = gzip.open if str(path).endswith(".gz") else open
    lens = []
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                lens.append(len(line.strip()))
                if len(lens) >= n:
                    break
    return (sum(lens) / len(lens), max(lens)) if lens else (0.0, 0)


def read_class(platform: str, files: List[Path]) -> str:
    """'short' | 'hifi' | 'ont'."""
    if platform == "ILLUMINA":
        return "short"
    if platform == "PACBIO":
        return "hifi"
    if platform == "ONT":
        return "ont"
    mean, _ = sniff_reads(files[0])
    return "short" if mean < LONG_MEAN else "ont"


def pad_length(L: int, rclass: str, max_read: int) -> int:
    return min(L, max(1000, int(max_read * 1.1))) if rclass != "short" else min(L, 2000)


def write_padded_ref(seq: str, name: str, pad: int, path: Path) -> int:
    ext = seq + seq[:pad]
    with open(path, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(ext), 80):
            fh.write(ext[i:i + 80] + "\n")
    return len(ext)


def _need(tool: str):
    if not shutil.which(tool):
        raise MapError(f"'{tool}' not found in PATH")


def map_reads(ref: Path, files: List[Path], rclass: str, out_bam: Path, threads: int = 4) -> str:
    """Map, filter (drop unmapped/secondary) and sort. Returns the name of the aligner used."""
    _need("samtools")
    if shutil.which("minimap2"):
        preset = {"short": "sr", "hifi": "map-hifi", "ont": "map-ont"}[rclass]
        cmd = ["minimap2", "-ax", preset, "--secondary=no", "-t", str(threads), "-Y", str(ref)] + [str(f) for f in files]
        aligner = f"minimap2 -x {preset}"
    elif rclass == "short" and shutil.which("bwa"):
        idx = subprocess.run(["bwa", "index", str(ref)], capture_output=True, text=True)
        if idx.returncode:
            raise MapError(f"bwa index failed: {idx.stderr[-200:]}")
        cmd = ["bwa", "mem", "-t", str(threads), "-Y", str(ref)] + [str(f) for f in files]
        aligner = "bwa mem"
    else:
        raise MapError("minimap2 not found (required for long reads)")
    log.info("mapping with %s", aligner)
    p1 = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    p2 = subprocess.Popen(["samtools", "view", "-u", "-F", "0x904", "-"], stdin=p1.stdout, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE)
    p1.stdout.close()
    p3 = subprocess.run(["samtools", "sort", "-@", str(max(1, threads // 2)), "-o", str(out_bam), "-"],
                        stdin=p2.stdout, capture_output=True)
    p2.stdout.close()
    err1 = p1.stderr.read().decode()[-300:]
    p1.wait(); p2.wait()
    if p1.returncode or p2.returncode or p3.returncode:
        raise MapError(f"mapping failed: {err1} {p3.stderr.decode()[-200:]}")
    subprocess.run(["samtools", "index", str(out_bam)], check=True)
    return aligner


def _read_key(name: str) -> str:
    """A read's name as aligners write it: first word, without a trailing /1 or /2."""
    n = name.split()[0]
    return n[:-2] if n.endswith(("/1", "/2")) else n


def write_mapped_reads(bam: Path, files: List[Path], prefix: Path) -> List[Path]:
    """FASTQ of the reads that aligned to the mitogenome, both mates of a pair when either aligned
    (a NUMT read pair often has one mate in the mtDNA and one in the nuclear flank): <prefix>_1/_2.fastq.gz
    for pairs, <prefix>.fastq.gz otherwise. They are mtDNA and NUMT reads together, for numttrace parse."""
    import pysam
    with pysam.AlignmentFile(str(bam), "rb") as b:
        names = {_read_key(r.query_name) for r in b.fetch(until_eof=True) if not r.is_unmapped}
    outs = [Path(f"{prefix}_{i}.fastq.gz") for i in (1, 2)] if len(files) == 2 else [Path(f"{prefix}.fastq.gz")]
    for src, dst in zip(files, outs):
        opener = gzip.open if str(src).endswith(".gz") else open
        with opener(src, "rt") as fi, gzip.open(dst, "wt", compresslevel=4) as fo:
            while True:
                rec = [fi.readline() for _ in range(4)]
                if not rec[0]:
                    break
                if _read_key(rec[0][1:]) in names:
                    fo.write("".join(rec))
    log.info("%d mapped reads (or pairs) written to %s", len(names), outs[0].parent)
    return outs
