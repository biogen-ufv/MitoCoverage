"""Reading the multi-FASTA and the sheet (CSV/TSV/XLSX), and matching species -> genome -> SRA."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

SRA_RE = re.compile(r"^[SED]R[RXSP]\d{5,}$", re.I)
# header hints (English and Portuguese, since the sheets come from both)
SPECIES_HINTS = ("species", "especie", "espécie", "taxon", "organism", "organismo", "nome", "name", "sample", "amostra", "id")
SRA_HINTS = ("sra", "run", "srr", "acc", "biblioteca", "library", "reads")


class InputError(ValueError):
    pass


@dataclass
class Genome:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0]


@dataclass
class Job:
    species: str
    sra: str
    genome: Genome
    label: str = ""          # identifier safe for file names
    notes: List[str] = field(default_factory=list)


def read_fasta(path) -> List[Genome]:
    genomes: List[Genome] = []
    header, chunks = None, []
    with open(path, "rt", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    genomes.append(Genome(header, "".join(chunks).upper().replace("U", "T")))
                header, chunks = line[1:].strip(), []
            elif header is not None:
                chunks.append(line)
    if header is not None:
        genomes.append(Genome(header, "".join(chunks).upper().replace("U", "T")))
    genomes = [g for g in genomes if g.seq]
    if not genomes:
        raise InputError("the multi-FASTA contains no sequence")
    return genomes


def read_table(path) -> List[List[str]]:
    p = Path(path)
    raw = p.read_bytes()
    if raw[:4] == b"PK\x03\x04":                       # xlsx (zip); Galaxy stores datasets as .dat, so the content decides
        import io
        import openpyxl
        wb = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
        ws = wb.worksheets[0]
        rows = [["" if c is None else str(c).strip() for c in r] for r in ws.iter_rows(values_only=True)]
    elif raw[:4] == b"\xd0\xcf\x11\xe0":
        raise InputError("old Excel .xls sheets are not supported: save as .xlsx or CSV")
    else:
        if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
            text = raw.decode("utf-16", errors="replace")
        else:
            text = raw.decode("utf-8-sig", errors="replace")
        text = text.replace("\x00", "")
        lines = text.splitlines()
        head = lines[0] if lines else ""
        delim = max("\t,;", key=lambda d: (head.count(d), d == "\t"))   # most frequent delimiter in the header line
        rows = [[c.strip() for c in r] for r in csv.reader(lines, delimiter=delim)]
    rows = [r for r in rows if any(r)]
    if not rows:
        raise InputError("the sheet is empty")
    return rows


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def _pick_columns(rows: List[List[str]]) -> Tuple[int, int, bool]:
    """Return (species column, SRA column, has_header)."""
    ncol = max(len(r) for r in rows)
    first = rows[0]
    has_header = not any(SRA_RE.match(c.strip()) for c in first)
    body = rows[1:] if has_header else rows
    sra_col = None
    for j in range(ncol):                       # 1st: column whose values look like accessions
        vals = [r[j] for r in body if j < len(r) and r[j]]
        if vals and sum(bool(SRA_RE.match(v.split(";")[0].split(",")[0].strip())) for v in vals) >= 0.6 * len(vals):
            sra_col = j
            break
    if sra_col is None and has_header:           # 2nd: by header name
        for j, h in enumerate(first):
            if any(k in _norm(h) for k in SRA_HINTS):
                sra_col = j
                break
    if sra_col is None:
        raise InputError("could not find the column with SRA accessions (SRR/ERR/DRR...) in the sheet")
    sp_col = None
    if has_header:
        for j, h in enumerate(first):
            if j != sra_col and any(k in _norm(h) for k in SPECIES_HINTS):
                sp_col = j
                break
    if sp_col is None:
        sp_col = next(j for j in range(ncol) if j != sra_col) if ncol > 1 else None
    if sp_col is None:
        raise InputError("the sheet needs two columns: species and SRA")
    return sp_col, sra_col, has_header


def read_pairs(path, warnings: Optional[List[str]] = None) -> List[Tuple[str, str]]:
    """(species, SRA) pairs. Rows with an invalid accession are skipped and recorded in `warnings` (if given)."""
    rows = read_table(path)
    sp, sr, has_header = _pick_columns(rows)
    pairs = []
    for r in rows[1:] if has_header else rows:
        if max(sp, sr) >= len(r) or not r[sp]:
            continue
        for acc in re.split(r"[;,\s|]+", r[sr]):
            acc = acc.strip().upper()
            if not acc:
                continue
            if not SRA_RE.match(acc):
                if warnings is None:
                    raise InputError(f"invalid SRA accession for '{r[sp]}': '{acc}'")
                warnings.append(f"'{r[sp]}': invalid SRA accession '{acc}' - skipped")
                continue
            pairs.append((r[sp], acc))
    if not pairs and warnings is None:
        raise InputError("no valid row (species + SRA) in the sheet")
    return pairs


def match_genome(species: str, genomes: List[Genome]) -> Optional[Genome]:
    """Match the sheet name to a FASTA header (species, accession or exact id)."""
    s = _norm(species)
    toks = set(s.split())
    best, best_score = None, 0.0
    for g in genomes:
        h = _norm(g.header)
        if s == h or s == _norm(g.name):
            return g
        score = 0.0
        if s and (f" {s} " in f" {h} "):
            score = 2.0 + len(s) / (len(h) + 1)
        elif toks and toks <= set(h.split()):
            score = 1.0 + len(toks) / (len(h.split()) + 1)
        if score > best_score:
            best, best_score = g, score
    return best


def _base_key(text: str) -> str:
    """Name without replicate suffixes: SRA accessions and lone letters (Genus_species_B_SRR123 -> genus species)."""
    toks = [t for t in _norm(text).split() if not SRA_RE.match(t) and len(t) > 1]
    return " ".join(toks)


def match_genome_loose(species: str, genomes: List[Genome]) -> Tuple[Optional[Genome], str]:
    """Plan B when the exact name does not match: compare the base name. Only valid if exactly ONE genome has that
    base name (otherwise it is ambiguous and the row is skipped, with a warning)."""
    key = _base_key(species)
    if not key or len(key.split()) < 2:
        return None, ""
    hits = [g for g in genomes if _base_key(g.header) == key or _base_key(g.name) == key]
    if len(hits) == 1:
        return hits[0], "matched by base name (replicate/accession suffix ignored)"
    return None, f"{len(hits)} genomes with the base name '{key}'" if hits else ""


def safe_label(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_") or "sample"


def build_jobs(fasta, table) -> Tuple[List[Job], List[str]]:
    genomes = read_fasta(fasta)
    jobs, warnings, used = [], [], set()
    pairs = read_pairs(table, warnings)
    for species, sra in pairs:
        g = match_genome(species, genomes)
        note = ""
        if g is None:
            g, note = match_genome_loose(species, genomes)
            if g is None:
                why = f" (ambiguous: {note})" if note else ""
                warnings.append(f"'{species}' ({sra}): no genome in the multi-FASTA matches this name{why} - skipped")
                continue
            warnings.append(f"'{species}' ({sra}): {note} → genoma '{g.name}'")
        label = safe_label(f"{species}_{sra}")
        if label in used:
            continue
        used.add(label)
        jobs.append(Job(species, sra, g, label, [note] if note else []))
    matched = {id(j.genome) for j in jobs}
    for g in genomes:
        if id(g) not in matched:
            warnings.append(f"genome '{g.name}' of the multi-FASTA has no matching row in the sheet")
    if not jobs:
        warnings.append("no species in the sheet matched the multi-FASTA: nothing to analyse")
    return jobs, warnings


_NOISE = {"sp", "spp", "cf", "aff", "nr", "gen", "nov", "var", "subsp", "ssp", "unclassified", "uncultured"}


def _binomial(text: str):
    toks = [t for t in re.findall(r"[a-z]+", text.lower()) if t not in _NOISE]
    return (toks[0], toks[1]) if len(toks) >= 2 else ((toks[0], "") if toks else ("", ""))


def species_check(lib_name: Optional[str], species: str, header: str) -> Tuple[str, str]:
    """Compare the species registered for the library (SRA) with the sheet's and the FASTA header's.
    Returns (status, note): OK | SAME_GENUS | MISMATCH | NO_INFO. Only annotates; never drops the sample."""
    if not lib_name:
        return "NO_INFO", "library species unavailable from SRA/ENA"
    lg, ls = _binomial(lib_name)
    ref = {_binomial(species), _binomial(header)}
    h = f" {_norm(header)} "
    if (lg, ls) in ref or (ls and f" {lg} {ls} " in h):
        return "OK", f"library: {lib_name}"
    if lg and (lg in {g for g, _ in ref} or f" {lg} " in h):
        return "SAME_GENUS", f"library registered as '{lib_name}', sheet/FASTA: '{species}'"
    return "MISMATCH", f"library registered as '{lib_name}', sheet/FASTA: '{species}'"
