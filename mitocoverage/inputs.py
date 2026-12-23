"""Leitura do multifasta e da planilha (CSV/TSV/XLSX) e pareamento espécie -> genoma -> SRA."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

SRA_RE = re.compile(r"^[SED]R[RXSP]\d{5,}$", re.I)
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
    label: str = ""          # identificador seguro para nomes de arquivo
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
        raise InputError("o multifasta não contém nenhuma sequência")
    return genomes


def read_table(path) -> List[List[str]]:
    p = Path(path)
    raw = p.read_bytes()
    if raw[:4] == b"PK\x03\x04":                       # xlsx (zip); o Galaxy guarda como .dat, então vale o conteúdo
        import io
        import openpyxl
        wb = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
        ws = wb.worksheets[0]
        rows = [["" if c is None else str(c).strip() for c in r] for r in ws.iter_rows(values_only=True)]
    elif raw[:4] == b"\xd0\xcf\x11\xe0":
        raise InputError("planilha .xls (Excel antigo) não suportada: salve como .xlsx ou CSV")
    else:
        if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
            text = raw.decode("utf-16", errors="replace")
        else:
            text = raw.decode("utf-8-sig", errors="replace")
        text = text.replace("\x00", "")
        lines = text.splitlines()
        head = lines[0] if lines else ""
        delim = max("\t,;", key=lambda d: (head.count(d), d == "\t"))   # delimitador mais frequente no cabeçalho
        rows = [[c.strip() for c in r] for r in csv.reader(lines, delimiter=delim)]
    rows = [r for r in rows if any(r)]
    if not rows:
        raise InputError("a planilha está vazia")
    return rows


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def _pick_columns(rows: List[List[str]]) -> Tuple[int, int, bool]:
    """Devolve (coluna da espécie, coluna do SRA, tem_cabeçalho)."""
    ncol = max(len(r) for r in rows)
    first = rows[0]
    has_header = not any(SRA_RE.match(c.strip()) for c in first)
    body = rows[1:] if has_header else rows
    sra_col = None
    for j in range(ncol):                       # 1º: coluna cujos valores parecem acessões
        vals = [r[j] for r in body if j < len(r) and r[j]]
        if vals and sum(bool(SRA_RE.match(v.split(";")[0].split(",")[0].strip())) for v in vals) >= 0.6 * len(vals):
            sra_col = j
            break
    if sra_col is None and has_header:           # 2º: pelo nome do cabeçalho
        for j, h in enumerate(first):
            if any(k in _norm(h) for k in SRA_HINTS):
                sra_col = j
                break
    if sra_col is None:
        raise InputError("não encontrei a coluna com os acessos SRA (SRR/ERR/DRR…) na planilha")
    sp_col = None
    if has_header:
        for j, h in enumerate(first):
            if j != sra_col and any(k in _norm(h) for k in SPECIES_HINTS):
                sp_col = j
                break
    if sp_col is None:
        sp_col = next(j for j in range(ncol) if j != sra_col) if ncol > 1 else None
    if sp_col is None:
        raise InputError("a planilha precisa de duas colunas: espécie e SRA")
    return sp_col, sra_col, has_header


def read_pairs(path, warnings: Optional[List[str]] = None) -> List[Tuple[str, str]]:
    """Pares (espécie, SRA). Linhas com acesso inválido são ignoradas e registradas em `warnings` (se dado)."""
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
                    raise InputError(f"acesso SRA inválido para '{r[sp]}': '{acc}'")
                warnings.append(f"'{r[sp]}': acesso SRA inválido '{acc}' — ignorado")
                continue
            pairs.append((r[sp], acc))
    if not pairs and warnings is None:
        raise InputError("nenhuma linha válida (espécie + SRA) na planilha")
    return pairs


def match_genome(species: str, genomes: List[Genome]) -> Optional[Genome]:
    """Casa o nome da planilha com o cabeçalho do FASTA (espécie, acessão ou id exato)."""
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
    """Nome sem sufixos de réplica: acessos SRA e letras soltas (Genus_species_B_SRR123 -> genus species)."""
    toks = [t for t in _norm(text).split() if not SRA_RE.match(t) and len(t) > 1]
    return " ".join(toks)


def match_genome_loose(species: str, genomes: List[Genome]) -> Tuple[Optional[Genome], str]:
    """Plano B quando o nome exato não casa: compara o nome-base. Só vale se exatamente UM genoma tem esse
    nome-base (senão é ambíguo e a linha é ignorada, com aviso)."""
    key = _base_key(species)
    if not key or len(key.split()) < 2:
        return None, ""
    hits = [g for g in genomes if _base_key(g.header) == key or _base_key(g.name) == key]
    if len(hits) == 1:
        return hits[0], "casado pelo nome-base (sufixo de réplica/acesso ignorado)"
    return None, f"{len(hits)} genomas com o nome-base '{key}'" if hits else ""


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
                why = f" (ambíguo: {note})" if note else ""
                warnings.append(f"'{species}' ({sra}): nenhum genoma do multifasta casa com este nome{why} — ignorado")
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
            warnings.append(f"genoma '{g.name}' do multifasta não tem linha correspondente na planilha")
    if not jobs:
        warnings.append("nenhuma espécie da planilha casou com o multifasta: nada a analisar")
    return jobs, warnings


_NOISE = {"sp", "spp", "cf", "aff", "nr", "gen", "nov", "var", "subsp", "ssp", "unclassified", "uncultured"}


def _binomial(text: str):
    toks = [t for t in re.findall(r"[a-z]+", text.lower()) if t not in _NOISE]
    return (toks[0], toks[1]) if len(toks) >= 2 else ((toks[0], "") if toks else ("", ""))


def species_check(lib_name: Optional[str], species: str, header: str) -> Tuple[str, str]:
    """Compara a espécie registrada na biblioteca (SRA) com a da planilha e a do cabeçalho do FASTA.
    Devolve (status, nota): OK | MESMO_GENERO | DIVERGENTE | SEM_INFO. Só anota; nunca descarta a amostra."""
    if not lib_name:
        return "SEM_INFO", "espécie da biblioteca indisponível no SRA/ENA"
    lg, ls = _binomial(lib_name)
    ref = {_binomial(species), _binomial(header)}
    h = f" {_norm(header)} "
    if (lg, ls) in ref or (ls and f" {lg} {ls} " in h):
        return "OK", f"biblioteca: {lib_name}"
    if lg and (lg in {g for g, _ in ref} or f" {lg} " in h):
        return "MESMO_GENERO", f"biblioteca registrada como '{lib_name}', planilha/FASTA: '{species}'"
    return "DIVERGENTE", f"biblioteca registrada como '{lib_name}', planilha/FASTA: '{species}'"
