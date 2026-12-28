"""Coverage, heteroplasmy and NUMTs from a BAM mapped to a circular (duplicated) reference."""
from __future__ import annotations

import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
import pysam
from scipy import stats

BASES = "ACGT"
PROFILES = {   # parameters per read class
    "short": dict(err=0.004, min_depth=100, min_maf=0.02, min_alt=5, qual=20, div_thr=0.04, clip=20, span=140, win=200),
    "hifi": dict(err=0.003, min_depth=30, min_maf=0.05, min_alt=5, qual=20, div_thr=0.05, clip=100, span=3000, win=500),
    "ont": dict(err=0.04, min_depth=50, min_maf=0.15, min_alt=10, qual=7, div_thr=0.15, clip=200, span=3000, win=500),
}


SPIKE_FOLD = 20            # a region with depth > SPIKE_FOLD x median is a "depth spike"
MIXTURE_MIN_SITES = 8      # >= this many sites at 10-50% minor-allele frequency: possible mixture/contamination
MIXTURE_MAF = (0.10, 0.50)
ADAPTERS = {               # known library adapters (a genome should never contain them)
    "Illumina TruSeq": "AGATCGGAAGAGC", "Nextera": "CTGTCTCTTATACACATCT",
    "Illumina small RNA": "TGGAATTCTCGGGTGCCAAGG", "BGI/MGI": "AAGTCGGAGGCCAAGCGGTC",
}


@dataclass
class Result:
    summary: dict = field(default_factory=dict)
    depth: np.ndarray = None
    sites: pd.DataFrame = None        # candidate heteroplasmy sites + class
    windows: pd.DataFrame = None      # coverage + divergence per window
    numt: pd.DataFrame = None         # NUMT-suspect regions (read evidence)
    breakpoints: pd.DataFrame = None
    blast: Optional[pd.DataFrame] = None
    gaps: pd.DataFrame = None
    spikes: pd.DataFrame = None       # regions with depth >> median (repeats, adapters, contamination)
    haplotypes: list = field(default_factory=list)   # the two sequences of each linked block, from the reads


def fold(a: np.ndarray, L: int) -> np.ndarray:
    out = np.zeros(L, dtype=a.dtype)
    for s in range(0, len(a), L):
        chunk = a[s:s + L]
        out[:len(chunk)] += chunk
    return out


def allele_counts(bam: pysam.AlignmentFile, ref: str, L: int, qual: int) -> np.ndarray:
    """(2 strands, 4 bases, L) with positions of the duplicated copy folded back onto the circular genome."""
    res = np.zeros((2, 4, L), dtype=np.int64)
    for s, cb in enumerate((lambda r: not r.is_reverse, lambda r: r.is_reverse)):
        cov = bam.count_coverage(ref, quality_threshold=qual, read_callback=lambda r, cb=cb: (
            not (r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate) and cb(r)))
        for b in range(4):
            res[s, b] = fold(np.asarray(cov[b], dtype=np.int64), L)
    return res


def _runs(mask: np.ndarray, min_len: int = 1):
    """Contiguous [start, end) intervals where mask is true."""
    if not mask.any():
        return []
    d = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    ini, fim = np.where(d == 1)[0], np.where(d == -1)[0]
    return [(int(a), int(b)) for a, b in zip(ini, fim) if b - a >= min_len]


def _revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def depth_spikes(depth: np.ndarray, seq: str) -> pd.DataFrame:
    """Regions whose depth exceeds SPIKE_FOLD x the median. Typical causes: an adapter that ended up inside the
    assembly (adapter-dimer reads pile onto it), a high-copy repeat or a contaminant. Known adapters are named."""
    cols = ["start", "end", "length", "max_depth", "fold_over_median", "adapter"]
    med = float(np.median(depth))
    if med <= 0:
        return pd.DataFrame(columns=cols)
    runs = _runs(depth > SPIKE_FOLD * med, 1)
    merged: list = []
    for a, b in runs:                         # join runs separated by <= 10 bp
        if merged and a - merged[-1][1] <= 10:
            merged[-1][1] = b
        else:
            merged.append([a, b])
    rows = []
    for a, b in merged:
        ctx = seq[max(0, a - 20):b + 20].upper()
        names = [n for n, ad in ADAPTERS.items() if ad in ctx or _revcomp(ad) in ctx]
        mx = int(depth[a:b].max())
        rows.append((a + 1, b, b - a, mx, round(mx / med, 1), "+".join(names)))
    return pd.DataFrame(rows, columns=cols)


def coverage_stats(depth: np.ndarray) -> dict:
    mean = float(depth.mean())
    med = float(np.median(depth))
    return {
        "length": int(len(depth)), "mean_depth": round(mean, 2), "median_depth": med,
        "sd_depth": round(float(depth.std()), 2), "min_depth": int(depth.min()), "max_depth": int(depth.max()),
        "cv": round(float(depth.std() / mean), 3) if mean else None,
        "pct_ge1": round(100 * float((depth >= 1).mean()), 2),
        "pct_ge10": round(100 * float((depth >= 10).mean()), 2),
        "pct_ge30": round(100 * float((depth >= 30).mean()), 2),
        "pct_ge100": round(100 * float((depth >= 100).mean()), 2),
        "uniformity_0.2x": round(100 * float((depth >= 0.2 * med).mean()), 2) if med else 0.0,
    }


def read_pass(bam: pysam.AlignmentFile, ref: str, L: int, pad: int, clip_min: int) -> pd.DataFrame:
    """One row per alignment: folded position, divergence (NM/aligned length), clipping, edges."""
    rows = []
    ext = L + pad
    for r in bam.fetch(ref):
        if r.is_unmapped or r.is_secondary:
            continue
        try:
            nm = r.get_tag("NM")
        except KeyError:
            nm = 0
        alen = r.reference_end - r.reference_start
        cig = r.cigartuples or []
        lc = cig[0][1] if cig and cig[0][0] in (4, 5) else 0
        rc = cig[-1][1] if cig and cig[-1][0] in (4, 5) else 0
        rows.append((r.reference_start, r.reference_end, nm, alen, lc, rc, r.mapping_quality, r.is_reverse))
    df = pd.DataFrame(rows, columns=["start", "end", "nm", "alen", "lclip", "rclip", "mapq", "rev"])
    if df.empty:
        return df
    df["div"] = df.nm / df.alen.clip(lower=1)
    df["spans_junction"] = (df.start < L) & (df.end > L)
    df["mid"] = ((df.start + df.end) // 2) % L
    # clipping at the end of the duplicated reference is an artifact, not biological evidence
    df.loc[df.start <= 1, "lclip"] = 0
    df.loc[df.end >= ext - 1, "rclip"] = 0
    df["lclip"] = df.lclip.where(df.lclip >= clip_min, 0)
    df["rclip"] = df.rclip.where(df.rclip >= clip_min, 0)
    return df


def window_table(depth: np.ndarray, reads: pd.DataFrame, win: int, div_thr: float) -> pd.DataFrame:
    L = len(depth)
    step = win // 2
    out = []
    for s in range(0, max(1, L - win + step), step):
        e = min(L, s + win)
        d = depth[s:e]
        if reads.empty:
            n = nd = 0
        else:
            m = reads[(reads.mid >= s) & (reads.mid < e)]
            n, nd = len(m), int((m["div"] >= div_thr).sum())
        out.append((s + 1, e, round(float(d.mean()), 2), n, nd, round(nd / n, 4) if n else 0.0))
        if e == L:
            break
    return pd.DataFrame(out, columns=["start", "end", "mean_depth", "n_reads", "n_divergent", "frac_divergent"])


def numt_regions(win: pd.DataFrame, min_frac=0.05, min_n=5) -> pd.DataFrame:
    mask = ((win.frac_divergent >= min_frac) & (win.n_divergent >= min_n)).to_numpy()
    rows = []
    for a, b in _runs(mask):
        w = win.iloc[a:b]
        rows.append((int(w.start.iloc[0]), int(w.end.iloc[-1]), int(w.n_divergent.sum()),
                     round(float(w.frac_divergent.max()), 3), "divergent_reads"))
    return pd.DataFrame(rows, columns=["start", "end", "n_divergent_reads", "max_frac_divergent", "evidence"])


def clip_breakpoints(reads: pd.DataFrame, depth: np.ndarray, L: int, min_reads=5, min_frac=0.02) -> pd.DataFrame:
    rows = []
    if reads.empty:
        return pd.DataFrame(columns=["pos", "side", "n_clipped", "depth", "frac"])
    for side, col, pos in (("left", "lclip", reads.start % L), ("right", "rclip", (reads.end - 1) % L)):
        sel = reads[col] > 0
        for p, n in pos[sel].value_counts().items():
            d = int(depth[p])
            if n >= min_reads and n >= min_frac * max(d, 1):
                rows.append((int(p) + 1, side, int(n), d, round(n / max(d, 1), 3)))
    return pd.DataFrame(rows, columns=["pos", "side", "n_clipped", "depth", "frac"]).sort_values("pos").reset_index(drop=True)


def call_sites(counts: np.ndarray, ref_seq: str, prm: dict, homopolymer: int = 6) -> pd.DataFrame:
    """Polymorphic sites (minor allele): binomial test against the sequencing error rate + strand bias."""
    tot = counts.sum(0)                      # (4, L)
    depth = tot.sum(0)
    order = np.argsort(-tot, axis=0, kind="stable")
    maj, mnr = order[0], order[1]
    cols = np.arange(tot.shape[1])
    n_maj, n_mnr = tot[maj, cols], tot[mnr, cols]
    maf = np.divide(n_mnr, depth, out=np.zeros(len(depth)), where=depth > 0)
    cand = (depth >= prm["min_depth"]) & (maf >= prm["min_maf"]) & (n_mnr >= prm["min_alt"])
    idx = np.where(cand)[0]
    rows = []
    for i in idx:
        k, n = int(n_mnr[i]), int(depth[i])
        p = float(stats.binom.sf(k - 1, n, prm["err"]))
        fm, rm = int(counts[0, maj[i], i]), int(counts[1, maj[i], i])
        fa, ra = int(counts[0, mnr[i], i]), int(counts[1, mnr[i], i])
        sb = float(stats.fisher_exact([[fm, rm], [fa, ra]])[1])
        lo, hi = max(0, i - homopolymer + 1), min(len(ref_seq), i + homopolymer)
        hp = any(len(set(ref_seq[a:a + homopolymer])) == 1 for a in range(lo, max(lo, hi - homopolymer + 1) + 1)
                 if a + homopolymer <= len(ref_seq))
        rows.append((i + 1, ref_seq[i], BASES[maj[i]], BASES[mnr[i]], n, int(n_maj[i]), k, round(k / n, 4),
                     fa, ra, p, sb, hp))
    df = pd.DataFrame(rows, columns=["pos", "ref_assembly", "major", "minor", "depth", "n_major", "n_minor", "maf",
                                     "minor_fwd", "minor_rev", "p_binom", "p_strand", "homopolymer"])
    if df.empty:
        return df
    # Benjamini-Hochberg
    o = np.argsort(df.p_binom.to_numpy())
    q = np.empty(len(df))
    ranked = df.p_binom.to_numpy()[o] * len(df) / (np.arange(len(df)) + 1)
    q[o] = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1)
    df["q_binom"] = q
    df["consensus_mismatch"] = df.ref_assembly != df.major
    flags = []
    for r in df.itertuples():
        f = []
        if r.q_binom > 0.01:
            f.append("not_significant")
        if r.minor_fwd == 0 or r.minor_rev == 0 or r.p_strand < 1e-3:
            f.append("strand_bias")
        if r.homopolymer:
            f.append("homopolymer")
        flags.append(",".join(f))
    df["filters"] = flags
    return df


def linkage_blocks(bam, ref: str, sites: pd.DataFrame, L: int, pad: int, span: int, max_sites=1500) -> Dict[int, int]:
    """Group minor-allele sites whose alternative alleles co-occur on the same reads (paralogous haplotype)."""
    pos = sorted(sites.pos.tolist())[:max_sites]
    if len(pos) < 2:
        return {}
    info = sites.set_index("pos")
    parent = {p: p for p in pos}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    # proximity chains (gaps <= span)
    chains, cur = [], [pos[0]]
    for p in pos[1:]:
        if p - cur[-1] <= span:
            cur.append(p)
        else:
            chains.append(cur)
            cur = [p]
    chains.append(cur)
    for ch in chains:
        if len(ch) < 2:
            continue
        a, b = ch[0] - 1, ch[-1]
        want = {p - 1: (info.at[p, "major"], info.at[p, "minor"]) for p in ch}
        reads_alleles = []
        for off in (0, L):
            if off and b > pad:
                continue
            for r in bam.fetch(ref, a + off, b + off):
                if r.is_unmapped or r.is_secondary:
                    continue
                call = {}
                seq = r.query_sequence
                for qi, rp in r.get_aligned_pairs(matches_only=True):
                    p0 = rp % L
                    if p0 in want and 0 <= qi < len(seq):
                        mj, mn = want[p0]
                        base = seq[qi]
                        call[p0 + 1] = 1 if base == mn else (0 if base == mj else None)
                if len(call) >= 2:
                    reads_alleles.append(call)
        # pairs: P(alt_j | alt_i) and P(alt_i | alt_j) both >= 0.8, with >= 5 alt reads each
        for i, pi in enumerate(ch):
            for pj in ch[i + 1:]:
                ai = sum(1 for c in reads_alleles if c.get(pi) == 1 and pj in c and c[pj] is not None)
                aj = sum(1 for c in reads_alleles if c.get(pj) == 1 and pi in c and c[pi] is not None)
                both = sum(1 for c in reads_alleles if c.get(pi) == 1 and c.get(pj) == 1)
                if ai >= 5 and aj >= 5 and both / ai >= 0.8 and both / aj >= 0.8:
                    parent[find(pi)] = find(pj)
    groups: Dict[int, List[int]] = {}
    for p in pos:
        groups.setdefault(find(p), []).append(p)
    return {p: len(g) for g in groups.values() for p in g} | {"_groups": [sorted(g) for g in groups.values() if len(g) >= 2]}


def classify(sites: pd.DataFrame, block_sizes: dict, numt_min_block=3, numt_max_maf=0.2) -> pd.DataFrame:
    if sites.empty:
        sites["class"] = []
        sites["block_size"] = []
        return sites
    sites = sites.copy()
    sites["block_size"] = [block_sizes.get(p, 1) for p in sites.pos]
    cls = []
    for r in sites.itertuples():
        if "not_significant" in r.filters or "strand_bias" in r.filters:
            cls.append("ARTIFACT")
        elif r.block_size >= numt_min_block and r.maf <= numt_max_maf:
            cls.append("NUMT_SUSPECT")
        elif r.block_size >= numt_min_block:
            cls.append("LINKED_HAPLOTYPE")      # >=3 linked alleles at high frequency: abundant paralog or a real haplotype
        elif "homopolymer" in r.filters:
            cls.append("ARTIFACT")
        else:
            cls.append("HETEROPLASMY")
    sites["class"] = cls
    # Many sites at 10-50% frequency are not heteroplasmy: they are the second haplotype of a mixed
    # sample (two individuals, contamination, index hopping). NUMTs (low frequency) are left alone.
    lo, hi = MIXTURE_MAF
    cand = sites["class"].isin(["HETEROPLASMY", "LINKED_HAPLOTYPE"]) & sites.maf.between(lo, hi)
    if cand.sum() >= MIXTURE_MIN_SITES:
        sites.loc[cand, "class"] = "POSSIBLE_MIXTURE"
    return sites


def _is_blast_db(p: Path) -> bool:
    return any(Path(str(p) + ext).exists() for ext in (".nsq", ".00.nsq", ".ndb"))


def blast_numts(mito_fa: Path, nuclear: Path, min_len=100, min_id=80.0, threads: int = 1) -> pd.DataFrame:
    """BLAST of the mitogenome against a nuclear genome (a FASTA, or a BLAST database prefix)."""
    cols = "qstart qend sstart send length pident evalue bitscore sseqid slen"
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "b.tsv"
        target = ["-db", str(nuclear), "-num_threads", str(threads), "-max_target_seqs", "2000"] if _is_blast_db(nuclear) \
            else ["-subject", str(nuclear)]
        cmd = ["blastn", "-query", str(mito_fa), *target, "-evalue", "1e-10",
               "-outfmt", f"6 {cols}", "-out", str(out), "-dust", "no"]
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode:
            raise RuntimeError(f"blastn failed: {p.stderr[-200:]}")
        df = pd.read_csv(out, sep="\t", names=cols.split()) if out.stat().st_size else pd.DataFrame(columns=cols.split())
    df = df[(df.length >= min_len) & (df.pident >= min_id)]
    df = df.rename(columns={"sseqid": "nuclear_contig", "qstart": "mito_start", "qend": "mito_end"})
    # the organelle left in the assembly (a short scaffold, mostly mitogenome: e.g. a mitogenome dimer from a
    # long-read assembly) is not a NUMT
    L = sum(len(line.strip()) for line in open(mito_fa) if not line.startswith(">"))
    organelle = organelle_contigs(df, L)
    df = df[~df.nuclear_contig.isin(organelle)]
    df.attrs["organelle_contigs"] = sorted(organelle)
    return df.sort_values("mito_start").reset_index(drop=True)


def organelle_contigs(df: pd.DataFrame, L: int) -> set:
    """Contigs shorter than 4 mitogenomes whose hits cover >= 70% of their length."""
    out = set()
    for c, g in df.groupby("nuclear_contig"):
        slen = int(g.slen.iloc[0])
        iv = sorted((min(a, b), max(a, b)) for a, b in zip(g.sstart, g.send))
        cov, end = 0, 0
        for a, b in iv:
            if b > end:
                cov += b - max(a - 1, end)
                end = b
        if slen <= 4 * L and cov >= 0.7 * slen:
            out.add(c)
    return out


def call_numt_haplotypes(haps, nuclear: Optional[Path], organelle=(), threads: int = 1):
    """For each block, which of its two haplotypes is the NUMT. Per haplotype: its best nuclear identity
    (over >= 50% of it, organelle contigs left out) and its identity to the mitochondrion (the organelle contigs
    of the assembly, else the mitogenome analysed). The NUMT is closer to the nucleus than to the mitochondrion
    by >= 0.5 points (and >= 95% to the nucleus) while the other haplotype is not: a recent NUMT identical to
    the mtDNA over the block is in the nucleus too, so nuclear identity alone cannot tell them apart. Without
    a nuclear genome, or when both or neither qualify, the call is 'undetermined'. Adds 'nuclear_identity',
    'mito_identity' and 'call'."""
    for h in haps:
        for x in (h["minor"], h["major"]):
            if x:
                x["nuclear_identity"], x["mito_identity"], x["call"] = None, x.get("identity_to_assembly"), "undetermined"
    if not nuclear or not haps:
        return haps
    with tempfile.TemporaryDirectory() as td:
        q = Path(td) / "h.fa"
        with open(q, "w") as fh:
            for i, h in enumerate(haps):
                for side in ("minor", "major"):
                    if h[side] and h[side]["seq"].count("N") < len(h[side]["seq"]):
                        fh.write(f">{i}_{side}\n{h[side]['seq']}\n")
        out = Path(td) / "b.tsv"
        target = ["-db", str(nuclear), "-num_threads", str(threads), "-max_target_seqs", "500"] if _is_blast_db(nuclear) \
            else ["-subject", str(nuclear)]
        p = subprocess.run(["blastn", "-query", str(q), *target, "-evalue", "1e-20", "-dust", "no",
                            "-outfmt", "6 qseqid sseqid pident length qlen", "-out", str(out)],
                           capture_output=True, text=True)
        if p.returncode:
            raise RuntimeError(f"blastn failed: {p.stderr[-200:]}")
        nuc, org = {}, {}
        for line in open(out):
            qid, sid, pid, ln, ql = line.rstrip("\n").split("\t")
            if int(ln) < 0.5 * int(ql):
                continue
            d = org if sid in organelle else nuc
            d[qid] = max(d.get(qid, 0.0), float(pid))
    for i, h in enumerate(haps):
        ok = {}
        for side in ("minor", "major"):
            x = h[side]
            if not x:
                continue
            x["nuclear_identity"] = nuc.get(f"{i}_{side}")
            if f"{i}_{side}" in org:
                x["mito_identity"] = org[f"{i}_{side}"]
            n, m = x["nuclear_identity"], x["mito_identity"]
            ok[side] = n is not None and n >= 95 and (m is None or n >= m + 0.5)
        if sum(ok.values()) == 1:
            for side in ok:
                h[side]["call"] = "NUMT" if ok[side] else "mtDNA"
    return haps


MISMATCH_MIN_DEPTH = 10      # reads at a position where their majority base is not the assembly's
MISMATCH_MIN_FRAC = 0.7


def add_consensus_mismatches(sites: pd.DataFrame, counts: np.ndarray, ref_seq: str) -> pd.DataFrame:
    """Positions where most reads carry another base than the assembly but no minor allele was called
    (so they are not in `sites`): class CONSENSUS_MISMATCH. The assembly took a base the library does
    not support, e.g. a NUMT's base (numttrace screen --mitocoverage-sites checks its NUMT positions here)."""
    tot = counts.sum(0)
    depth = tot.sum(0)
    maj = tot.argmax(0)
    n_maj = tot[maj, np.arange(tot.shape[1])]
    ref = np.array([BASES.find(c) for c in ref_seq.upper()])
    hit = (depth >= MISMATCH_MIN_DEPTH) & (ref >= 0) & (maj != ref) & (n_maj >= MISMATCH_MIN_FRAC * np.maximum(depth, 1))
    have = set(sites.pos) if not sites.empty else set()
    rows = [dict(pos=i + 1, ref_assembly=ref_seq[i], major=BASES[maj[i]], minor="", depth=int(depth[i]),
                 n_major=int(n_maj[i]), n_minor=int(depth[i] - n_maj[i]), maf=round(1 - n_maj[i] / depth[i], 4),
                 consensus_mismatch=True, filters="", **{"class": "CONSENSUS_MISMATCH"})
            for i in np.where(hit)[0] if i + 1 not in have]
    if not rows:
        return sites
    return pd.concat([sites, pd.DataFrame(rows)], ignore_index=True).sort_values("pos").reset_index(drop=True)


HAP_MIN_READS = 5        # reads carrying the block's minor alleles needed to write its sequence
HAP_MIN_SHARE = 0.6      # a read is of the NUMT when >= 60% of the block sites it covers carry the minor allele
HAP_CONSENSUS = 0.6      # consensus base: >= 60% of those reads, else N
HAP_MIN_DEPTH = 3


def numt_haplotypes(bam, ref: str, seq: str, groups, sites: pd.DataFrame, L: int, pad: int):
    """The two sequences behind each linked block, from the reads: the reads that carry the block's minor
    alleles (>= 2, and >= HAP_MIN_SHARE of the block sites they cover) and those that carry its major alleles
    each give a consensus over the block's span; positions with too few reads, or no clear base, are N.
    Substitutions only (indels left out). Which one is the NUMT is decided by call_numt_haplotypes: in a
    library where NUMT reads outnumber the mtDNA ones, the minor allele is the mtDNA's."""
    info = sites.set_index("pos")
    out = []
    for g in groups:
        a, b = g[0], g[-1]
        want = {p - 1: (info.at[p, "major"], info.at[p, "minor"]) for p in g if p in info.index}
        counts = {"minor": np.zeros((b - a + 1, 4), dtype=np.int32), "major": np.zeros((b - a + 1, 4), dtype=np.int32)}
        n_reads = {"minor": 0, "major": 0}
        for off in (0, L):
            if off and b > pad:
                continue
            for r in bam.fetch(ref, a - 1 + off, b + off):
                if r.is_unmapped or r.is_secondary or r.is_supplementary:
                    continue
                q = r.query_sequence
                if not q:
                    continue
                pairs = [(qi, rp % L) for qi, rp in r.get_aligned_pairs(matches_only=True) if 0 <= qi < len(q)]
                minor = major = 0
                for qi, p0 in pairs:
                    if p0 in want:
                        mj, mn = want[p0]
                        minor += q[qi] == mn
                        major += q[qi] == mj
                if minor >= 2 and minor >= HAP_MIN_SHARE * (minor + major):
                    side = "minor"
                elif major >= 2 and major >= HAP_MIN_SHARE * (minor + major):
                    side = "major"
                else:
                    continue
                n_reads[side] += 1
                c = counts[side]
                for qi, p0 in pairs:
                    k = p0 - (a - 1)
                    if 0 <= k < len(c):
                        bi = "ACGT".find(q[qi])
                        if bi >= 0:
                            c[k, bi] += 1
        hap = {"start": a, "end": b, "block_sites": len(g)}
        for side in ("minor", "major"):
            c = counts[side]
            if n_reads[side] < HAP_MIN_READS:
                hap[side] = None
                continue
            tot, best = c.sum(1), c.argmax(1)
            cons = "".join("ACGT"[best[i]] if tot[i] >= HAP_MIN_DEPTH and c[i, best[i]] >= HAP_CONSENSUS * tot[i]
                           else "N" for i in range(len(c)))
            diff = sum(1 for i, x in enumerate(cons) if x != "N" and x != seq[a - 1 + i].upper())
            called = sum(1 for x in cons if x != "N")
            hap[side] = {"seq": cons, "reads": n_reads[side], "differences": diff, "called_bp": called,
                         "identity_to_assembly": round(100 * (1 - diff / called), 2) if called else None}
        if hap["minor"] or hap["major"]:
            out.append(hap)
    return out


def analyze(bam_path: Path, ref_name: str, seq: str, pad: int, rclass: str, nuclear_blast: Optional[pd.DataFrame] = None,
            overrides: Optional[dict] = None) -> Result:
    prm = dict(PROFILES[rclass])
    prm.update({k: v for k, v in (overrides or {}).items() if v is not None})
    L = len(seq)
    res = Result()
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        counts = allele_counts(bam, ref_name, L, prm["qual"])
        depth = counts.sum((0, 1))
        reads = read_pass(bam, ref_name, L, pad, prm["clip"])
        sites = call_sites(counts, seq, prm)
        keep = sites[~sites["filters"].str.contains("not_significant|strand_bias")] if not sites.empty else sites
        blocks = linkage_blocks(bam, ref_name, keep, L, pad, prm["span"]) if not keep.empty else {}
        groups = blocks.pop("_groups", []) if blocks else []
        haps = numt_haplotypes(bam, ref_name, seq, [g for g in groups if len(g) >= 3], keep, L, pad) if groups else []
    res.depth = depth
    res.sites = add_consensus_mismatches(classify(sites, blocks), counts, seq)
    res.windows = window_table(depth, reads, prm["win"], prm["div_thr"])
    res.numt = numt_regions(res.windows)
    res.breakpoints = clip_breakpoints(reads, depth, L)
    res.blast = nuclear_blast
    res.spikes = depth_spikes(depth, seq)
    res.gaps = pd.DataFrame([(a + 1, b, b - a) for a, b in _runs(depth < max(1, prm["min_depth"] // 10), 20)],
                            columns=["start", "end", "length"])
    cs = coverage_stats(depth)
    n_reads = len(reads)
    junction = int(reads.spans_junction.sum()) if n_reads else 0
    counts_cls = res.sites["class"].value_counts().to_dict() if not res.sites.empty else {}
    mixture = set(res.sites.loc[res.sites["class"] == "POSSIBLE_MIXTURE", "pos"]) if not res.sites.empty else set()
    # every linked block, mixture-like ones too: when the NUMT reads outnumber the mtDNA ones its sites look like
    # a mixture; the nuclear genome tells a NUMT from a second mtDNA (call_numt_haplotypes)
    res.haplotypes = haps
    if len(res.spikes):
        idx = np.concatenate([np.arange(a - 1, b) for a, b in zip(res.spikes.start, res.spikes.end)])
        mean_no_spike = round(float(np.delete(depth, idx).mean()), 2)
    else:
        mean_no_spike = None
    cs.update({
        "profile": rclass, "n_alignments": n_reads, "junction_reads": junction,
        "circular_support": junction >= 3,
        "n_gaps": len(res.gaps), "gap_bp": int(res.gaps.length.sum()) if len(res.gaps) else 0,
        "n_heteroplasmy": int(counts_cls.get("HETEROPLASMY", 0)),
        "n_numt_sites": int(counts_cls.get("NUMT_SUSPECT", 0)),
        "n_linked_haplotype": int(counts_cls.get("LINKED_HAPLOTYPE", 0)),
        "n_artifact_sites": int(counts_cls.get("ARTIFACT", 0)),
        "n_unsupported_bases": int(counts_cls.get("CONSENSUS_MISMATCH", 0)),
        "n_possible_mixture": int(counts_cls.get("POSSIBLE_MIXTURE", 0)),
        "mixture_maf_median": (round(float(res.sites.loc[res.sites["class"] == "POSSIBLE_MIXTURE", "maf"].median()), 3)
                               if counts_cls.get("POSSIBLE_MIXTURE") else None),
        "n_spikes": len(res.spikes), "spike_bp": int(res.spikes.length.sum()) if len(res.spikes) else 0,
        "spike_max_fold": float(res.spikes.fold_over_median.max()) if len(res.spikes) else 0.0,
        "spike_adapter": "+".join(sorted({a for x in res.spikes.adapter for a in x.split("+") if a})) if len(res.spikes) else "",
        "mean_depth_no_spike": mean_no_spike,
        "n_numt_regions_reads": len(res.numt), "n_breakpoints": len(res.breakpoints),
        "n_numt_blast": 0 if nuclear_blast is None else len(nuclear_blast),
        "n_consensus_mismatch": int(((res.sites.consensus_mismatch) & (res.sites["class"] != "ARTIFACT")).sum()) if not res.sites.empty else 0,
        "numt_blocks": ";".join(f"{g[0]}-{g[-1]}" for g in groups if len(g) >= 3 and not mixture.issuperset(g)),
        "median_divergence": round(float(reads["div"].median()), 5) if n_reads else None,
    })
    cs["status"], cs["status_reason"] = grade(cs)
    res.summary = cs
    return res


def grade(s: dict):
    """(status, reasons): FAIL = insufficient coverage; WARNING = some weak point; OK = none."""
    fail, warn = [], []
    md = s.get("mean_depth_no_spike") or s["mean_depth"]          # a spike must not hide low real coverage
    if md < 10:
        fail.append(f"mean depth {md:.1f}x (<10x)")
    if s["pct_ge10"] < 90:
        fail.append(f"only {s['pct_ge10']:.1f}% of the genome at >=10x (<90%)")
    if md < 30 and not fail:
        warn.append(f"mean depth {md:.1f}x (<30x)")
    if s["pct_ge10"] < 99 and not fail:
        warn.append(f"{s['pct_ge10']:.1f}% of the genome at >=10x (<99%)")
    if s["n_gaps"]:
        warn.append(f"{s['n_gaps']} low-coverage gap(s) of >=20 bp ({s['gap_bp']} bp)")
    if s["n_spikes"]:
        ad = f" matching {s['spike_adapter']} adapter" if s["spike_adapter"] else ""
        warn.append(f"depth spike: {s['spike_bp']} bp at up to {s['spike_max_fold']:.0f}x the median{ad}; "
                    f"the mean depth ({s['mean_depth']:.0f}x) is inflated (median {s['median_depth']:.0f}x)")
    if s["n_possible_mixture"]:
        warn.append(f"possible mixture/contamination: {s['n_possible_mixture']} sites at 10-50% minor-allele "
                    f"frequency (median {100 * s['mixture_maf_median']:.0f}%)")
    if not s["circular_support"]:
        warn.append("no reads spanning the circular junction")
    if s["n_consensus_mismatch"] > 5:
        warn.append(f"{s['n_consensus_mismatch']} sites where the reads disagree with the genome")
    status = "FAIL" if fail else ("WARNING" if warn else "OK")
    return status, "; ".join(fail + warn)
