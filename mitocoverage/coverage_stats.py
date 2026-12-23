"""Estatística completa de cobertura por mitogenoma (cópia independente da do MitoZilla).

Módulo independente (só biblioteca padrão; não importa `coverage.py`). Entrada: a profundidade por base de
cada mitogenoma (lista de inteiros) e, opcionalmente, a sequência (para a correlação GC x profundidade).

Métricas (uma linha por mitogenoma em `coverage_stats.tsv`):
  mean/median/sd/cv/min/max/p5/p95   distribuição da profundidade;
  pct_ge{1,5,10,20,30,50,100}x       amplitude (% das bases com pelo menos X leituras);
  fold80                             média / percentil 20 (1 = cobertura perfeitamente uniforme);
  uniformity_pct                     % das bases entre 0,5x e 2x da mediana;
  n_gaps, gap_bp, longest_gap_bp     trechos com profundidade 0;
  n_low_regions, low_region_bp       trechos com profundidade < 10% da mediana (inclui as lacunas);
  min_window_mean (+ posição)        pior janela de 100 pb;
  gc_depth_r                         correlação de Pearson entre GC e profundidade em janelas de 100 pb.
"""

from __future__ import annotations

import math
import statistics
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

THRESHOLDS = (1, 5, 10, 20, 30, 50, 100)
WINDOW = 100
LOW_FRACTION = 0.1

COLUMNS = (["sample", "contig", "length_bp", "mean_depth", "median_depth", "sd_depth", "cv", "min_depth",
            "max_depth", "p5_depth", "p95_depth"]
           + [f"pct_ge{t}x" for t in THRESHOLDS]
           + ["fold80", "uniformity_pct", "n_gaps", "gap_bp", "longest_gap_bp", "n_low_regions", "low_region_bp",
              "min_window_mean", "min_window_start", "gc_depth_r"])


def _pct(sorted_vals: Sequence[int], q: float) -> float:
    """Percentil por interpolação linear (q em 0-100) sobre valores já ordenados."""
    if not sorted_vals:
        return 0.0
    k = (len(sorted_vals) - 1) * q / 100
    lo, hi = math.floor(k), math.ceil(k)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (k - lo)


def _runs(mask: Sequence[bool]) -> List[Tuple[int, int]]:
    """Intervalos [início, fim) (base 0) em que `mask` é verdadeiro."""
    out, start = [], None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        elif not v and start is not None:
            out.append((start, i))
            start = None
    if start is not None:
        out.append((start, len(mask)))
    return out


def _pearson(x: Sequence[float], y: Sequence[float]) -> Optional[float]:
    if len(x) < 3:
        return None
    mx, my = sum(x) / len(x), sum(y) / len(y)
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    if sxx == 0 or syy == 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / math.sqrt(sxx * syy)


def compute(depths: Sequence[int], seq: Optional[str] = None) -> Dict[str, object]:
    n = len(depths)
    s = sorted(depths)
    mean = sum(depths) / n
    med = statistics.median(depths)
    sd = statistics.pstdev(depths) if n > 1 else 0.0
    st: Dict[str, object] = {
        "length_bp": n, "mean_depth": mean, "median_depth": med, "sd_depth": sd,
        "cv": (sd / mean) if mean else None, "min_depth": s[0], "max_depth": s[-1],
        "p5_depth": _pct(s, 5), "p95_depth": _pct(s, 95),
    }
    for t in THRESHOLDS:
        st[f"pct_ge{t}x"] = 100 * sum(1 for d in depths if d >= t) / n
    p20 = _pct(s, 20)
    st["fold80"] = (mean / p20) if p20 > 0 else None
    st["uniformity_pct"] = (100 * sum(1 for d in depths if 0.5 * med <= d <= 2 * med) / n) if med else 0.0
    gaps = _runs([d == 0 for d in depths])
    st["n_gaps"] = len(gaps)
    st["gap_bp"] = sum(b - a for a, b in gaps)
    st["longest_gap_bp"] = max((b - a for a, b in gaps), default=0)
    low = _runs([d < LOW_FRACTION * med for d in depths]) if med else []
    st["n_low_regions"] = len(low)
    st["low_region_bp"] = sum(b - a for a, b in low)
    wins = [(i, depths[i:i + WINDOW]) for i in range(0, n, WINDOW)]
    wm = [(sum(w) / len(w), i) for i, w in wins if len(w) >= WINDOW // 2]
    best = min(wm) if wm else (mean, 0)
    st["min_window_mean"], st["min_window_start"] = best[0], best[1] + 1
    r = None
    if seq and len(seq) == n:
        up = seq.upper()
        gx, dy = [], []
        for i, w in wins:
            chunk = up[i:i + WINDOW]
            acgt = sum(1 for c in chunk if c in "ACGT")
            if len(w) >= WINDOW // 2 and acgt:
                gx.append(100 * sum(1 for c in chunk if c in "GC") / acgt)
                dy.append(sum(w) / len(w))
        r = _pearson(gx, dy)
    st["gc_depth_r"] = r
    return st


def _fmt(v: object) -> str:
    if v is None:
        return "NA"
    if isinstance(v, float):
        return f"{v:.3f}" if abs(v) < 10 else f"{v:.1f}"
    return str(v)


def write_tsv(path: Path, rows: Sequence[Dict[str, object]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r.get(c)) for c in COLUMNS) + "\n")

