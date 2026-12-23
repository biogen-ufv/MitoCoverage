"""Relatório HTML autocontido (imagens em base64)."""
from __future__ import annotations

import base64
import html
from pathlib import Path

CSS = """body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;color:#222}
h1{font-size:1.5em}h2{border-bottom:2px solid #ddd;padding-bottom:.2em;margin-top:2em}
table{border-collapse:collapse;font-size:.85em;margin:.6em 0}td,th{border:1px solid #ddd;padding:3px 8px;text-align:right}
th{background:#f4f4f4}td:first-child,th:first-child{text-align:left}
.OK{background:#d9f0e1}.ATENCAO{background:#fcefc7}.FALHA{background:#f6d0cc}
img{max-width:100%}.note{color:#555;font-size:.85em}.warn{color:#9a3412}"""

EXPLAIN = """<p class="note"><b>Como ler.</b> Cobertura: contagem de bases por posição após mapear as reads da biblioteca
no mitogenoma circular (referência duplicada e dobrada, de modo que reads sobre a junção início/fim contam).
<b>Heteroplasmia</b>: sítios com alelo menor significativamente acima do erro de sequenciamento (teste binomial, FDR 1%),
nas duas fitas e fora de homopolímeros. <b>NUMT suspeito</b>: sítios de baixa frequência cujos alelos alternativos aparecem
<i>nas mesmas reads</i> (≥3 sítios ligados), assinatura de uma cópia nuclear divergente que também mapeia no mitogenoma;
janelas com excesso de reads divergentes, pontos de clipagem recorrentes e (se fornecido o genoma nuclear) hits de BLAST
reforçam a evidência. Sem o genoma nuclear, NUMTs muito recentes (&lt;2% de divergência) não são distinguíveis de heteroplasmia.</p>"""


def img(path: Path) -> str:
    b = base64.b64encode(Path(path).read_bytes()).decode()
    return f'<img src="data:image/png;base64,{b}">'


def table(df, max_rows=60) -> str:
    if df is None or len(df) == 0:
        return '<p class="note">nenhum registro.</p>'
    d = df.head(max_rows)
    head = "".join(f"<th>{html.escape(str(c))}</th>" for c in d.columns)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(str(v))}</td>" for v in r) + "</tr>" for r in d.itertuples(index=False))
    more = f'<p class="note">… mostrando {max_rows} de {len(df)} (tabela completa nos arquivos .tsv)</p>' if len(df) > max_rows else ""
    return f"<table><tr>{head}</tr>{body}</table>{more}"


def build(out: Path, summary_df, samples, overview_png, warnings, errors, version):
    parts = [f"<!doctype html><html><head><meta charset='utf-8'><title>MitoCoverage</title><style>{CSS}</style></head><body>",
             f"<h1>MitoCoverage — cobertura, NUMTs e heteroplasmia de mitogenomas <small>v{version}</small></h1>", EXPLAIN]
    for w in warnings:
        parts.append(f'<p class="warn">⚠ {html.escape(w)}</p>')
    for e in errors:
        parts.append(f'<p class="warn">✖ {html.escape(e)}</p>')
    if len(summary_df):
        cols = ["label", "status", "species_check", "library_species", "platform", "length", "mean_depth", "median_depth", "pct_ge10", "pct_ge100", "cv",
                "junction_reads", "n_gaps", "n_heteroplasmy", "n_numt_sites", "n_numt_blast", "n_consensus_mismatch"]
        rows = "".join(
            "<tr>" + "".join(
                f'<td class="{r["status"]}">{html.escape(str(r[c]))}</td>' if c == "status" else f"<td>{html.escape(str(r[c]))}</td>"
                for c in cols) + "</tr>" for _, r in summary_df.iterrows())
        parts.append("<h2>Resumo</h2><table><tr>" + "".join(f"<th>{c}</th>" for c in cols) + f"</tr>{rows}</table>")
        if overview_png:
            parts.append(img(overview_png))
    for s in samples:
        sm = s["summary"]
        parts.append(f"<h2>{html.escape(s['species'])} <small>({s['sra']}) — <span class='{sm['status']}'>&nbsp;{sm['status']}&nbsp;</span></small></h2>")
        parts.append(f"<p class='note'>{html.escape(s['genome'])} · {sm['length']} pb · reads {s['platform']} "
                     f"({s['n_reads']} lidas) · alinhador: {html.escape(s['aligner'])} · perfil: {sm['profile']} · "
                     f"reads sobre a junção circular: {sm['junction_reads']}</p>")
        if sm.get("status_reason"):
            parts.append(f"<p class='note'><b>Motivo do status {sm['status']}:</b> {html.escape(str(sm['status_reason']))}</p>")
        if sm["species_check"] in ("DIVERGENTE", "MESMO_GENERO"):
            parts.append(f"<p class='warn'>⚠ espécie {sm['species_check']}: {html.escape(sm['species_note'])}. "
                         "Verifique se o SRA é o da montagem (sinonímia taxonômica também gera divergência).</p>")
        elif sm["species_check"] == "SEM_INFO":
            parts.append(f"<p class='note'>espécie da biblioteca: {html.escape(sm['species_note'])}</p>")
        parts.append(img(s["cov_png"]))
        c = s["cst"]
        parts.append("<h3>Estatística de cobertura</h3>" + img(s["cst_png"]))
        parts.append(table(__import__("pandas").DataFrame([{
            "DP": round(c["sd_depth"], 1), "p5": c["p5_depth"], "p95": c["p95_depth"], "≥5x %": round(c["pct_ge5x"], 2),
            "≥20x %": round(c["pct_ge20x"], 2), "≥50x %": round(c["pct_ge50x"], 2),
            "fold-80": "NA" if c["fold80"] is None else round(c["fold80"], 2), "uniformidade %": round(c["uniformity_pct"], 1),
            "regiões baixas": c["n_low_regions"], "pb baixas": c["low_region_bp"], "maior lacuna (pb)": c["longest_gap_bp"],
            "pior janela 100pb": f"{c['min_window_mean']:.1f}x @ {c['min_window_start']}",
            "r GC×prof.": "NA" if c["gc_depth_r"] is None else round(c["gc_depth_r"], 2)}])))
        parts.append("<h3>Heteroplasmia e divergência das reads</h3>" + img(s["het_png"]))
        res = s["res"]
        if not res.sites.empty:
            show = res.sites[res.sites["class"] != "ARTEFATO"][["pos", "major", "minor", "depth", "n_minor", "maf", "q_binom", "block_size", "class", "consensus_mismatch"]]
            parts.append("<h3>Sítios</h3>" + table(show))
        parts.append("<h3>Evidências de NUMT</h3>")
        if sm["numt_blocks"]:
            parts.append(f"<p>Blocos de variantes ligadas (pb): <b>{html.escape(sm['numt_blocks'])}</b></p>")
        parts.append(table(res.numt))
        if len(res.breakpoints):
            parts.append("<p class='note'>Pontos de clipagem recorrentes (possíveis bordas de NUMT, deleções ou erros de montagem):</p>" + table(res.breakpoints, 20))
        if res.blast is not None:
            parts.append("<p class='note'>BLAST contra o genoma nuclear:</p>" + table(res.blast, 20))
        if len(res.gaps):
            parts.append("<p class='note'>Lacunas de cobertura:</p>" + table(res.gaps, 20))
    (out / "report.html").write_text("".join(parts) + "</body></html>")
