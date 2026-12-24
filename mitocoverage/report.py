"""Self-contained HTML report (images embedded as base64)."""
from __future__ import annotations

import base64
import html
from pathlib import Path

import pandas as pd

CSS = """body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;color:#222}
h1{font-size:1.5em}h2{border-bottom:2px solid #ddd;padding-bottom:.2em;margin-top:2em}
table{border-collapse:collapse;font-size:.85em;margin:.6em 0}td,th{border:1px solid #ddd;padding:3px 8px;text-align:right}
th{background:#f4f4f4}td:first-child,th:first-child{text-align:left}
.OK{background:#d9f0e1}.WARNING{background:#fcefc7}.FAIL{background:#f6d0cc}
img{max-width:100%}.note{color:#555;font-size:.85em}.warn{color:#9a3412}"""

EXPLAIN = """<p class="note"><b>How to read this.</b> Coverage: base counts per position after mapping the library reads
onto the circular mitogenome (duplicated reference, folded back, so reads across the start/end junction count).
<b>Heteroplasmy</b>: sites whose minor allele is significantly above the sequencing error (binomial test, 1% FDR),
on both strands and outside homopolymers. <b>Possible mixture</b>: 8 or more sites at 10-50% minor-allele frequency are not heteroplasmy but the second haplotype of a mixed sample (two individuals, contamination, index hopping). <b>NUMT suspect</b>: low-frequency sites whose alternative alleles appear
<i>on the same reads</i> (&ge;3 linked sites), the signature of a divergent nuclear copy that also maps to the mitogenome;
windows with an excess of divergent reads, recurrent clipping points and (if a nuclear genome is given) BLAST hits
strengthen the evidence. Without the nuclear genome, very recent NUMTs (&lt;2% divergence) cannot be told apart from heteroplasmy.</p>"""


def img(path: Path) -> str:
    b = base64.b64encode(Path(path).read_bytes()).decode()
    return f'<img src="data:image/png;base64,{b}">'


def table(df, max_rows=60) -> str:
    if df is None or len(df) == 0:
        return '<p class="note">no records.</p>'
    d = df.head(max_rows)
    head = "".join(f"<th>{html.escape(str(c))}</th>" for c in d.columns)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(str(v))}</td>" for v in r) + "</tr>" for r in d.itertuples(index=False))
    more = f'<p class="note">... showing {max_rows} of {len(df)} (full table in the .tsv files)</p>' if len(df) > max_rows else ""
    return f"<table><tr>{head}</tr>{body}</table>{more}"


def res_spikes(s):
    return s["res"].spikes


def build(out: Path, summary_df, samples, overview_png, warnings, errors, version):
    parts = [f"<!doctype html><html><head><meta charset='utf-8'><title>MitoCoverage</title><style>{CSS}</style></head><body>",
             f"<h1>MitoCoverage - coverage, NUMTs and heteroplasmy of mitogenomes <small>v{version}</small></h1>", EXPLAIN]
    for w in warnings:
        parts.append(f'<p class="warn">⚠ {html.escape(w)}</p>')
    for e in errors:
        parts.append(f'<p class="warn">✖ {html.escape(e)}</p>')
    if len(summary_df):
        cols = ["label", "status", "species_check", "library_species", "platform", "length", "mean_depth", "median_depth", "pct_ge10", "pct_ge100", "cv",
                "junction_reads", "n_gaps", "n_spikes", "n_heteroplasmy", "n_possible_mixture", "n_numt_sites", "n_numt_blast", "n_consensus_mismatch"]
        rows = "".join(
            "<tr>" + "".join(
                f'<td class="{r["status"]}">{html.escape(str(r[c]))}</td>' if c == "status" else f"<td>{html.escape(str(r[c]))}</td>"
                for c in cols) + "</tr>" for _, r in summary_df.iterrows())
        parts.append("<h2>Summary</h2><table><tr>" + "".join(f"<th>{c}</th>" for c in cols) + f"</tr>{rows}</table>")
        if overview_png:
            parts.append(img(overview_png))
    for s in samples:
        sm = s["summary"]
        parts.append(f"<h2>{html.escape(s['species'])} <small>({s['sra']}) — <span class='{sm['status']}'>&nbsp;{sm['status']}&nbsp;</span></small></h2>")
        parts.append(f"<p class='note'>{html.escape(s['genome'])} · {sm['length']} bp · {s['platform']} reads "
                     f"({s['n_reads']} reads used) · aligner: {html.escape(s['aligner'])} · profile: {sm['profile']} · "
                     f"reads across the circular junction: {sm['junction_reads']}</p>")
        if sm.get("status_reason"):
            parts.append(f"<p class='note'><b>Reason for status {sm['status']}:</b> {html.escape(str(sm['status_reason']))}</p>")
        if sm.get("nuclear_genome"):
            parts.append(f"<p class='note'>NUMT BLAST against the nuclear genome {html.escape(str(sm['nuclear_genome']))}: {sm['n_numt_blast']} hits.</p>")
        elif sm.get("nuclear_note"):
            parts.append(f"<p class='note'>NUMT BLAST skipped: {html.escape(str(sm['nuclear_note']))}.</p>")
        if sm["n_spikes"]:
            parts.append(f"<p class='warn'>⚠ Depth spike: {sm['spike_bp']} bp at up to {sm['spike_max_fold']:.0f}x the median depth"
                         + (f" matching the <b>{html.escape(sm['spike_adapter'])}</b> adapter (an adapter inside the assembly: trim it)"
                            if sm["spike_adapter"] else " (high-copy repeat, contaminant or assembly artifact)")
                         + f". Mean depth {sm['mean_depth']:.0f}x is inflated; median {sm['median_depth']:.0f}x, "
                           f"mean without the spike {sm['mean_depth_no_spike']:.1f}x.</p>"
                         + table(res_spikes(s), 10))
        if sm["n_possible_mixture"]:
            parts.append(f"<p class='warn'>⚠ Possible mixture or contamination: {sm['n_possible_mixture']} sites at 10-50% minor-allele "
                         f"frequency (median {100 * sm['mixture_maf_median']:.0f}%), spread over the genome. The assembly is the major "
                         "haplotype; these sites are not reported as heteroplasmy.</p>")
        if sm["species_check"] in ("MISMATCH", "SAME_GENUS"):
            parts.append(f"<p class='warn'>⚠ species {sm['species_check']}: {html.escape(sm['species_note'])}. "
                         "Check that the SRA run is the one the genome was assembled from (taxonomic synonymy also causes mismatches).</p>")
        elif sm["species_check"] == "NO_INFO":
            parts.append(f"<p class='note'>library species: {html.escape(sm['species_note'])}</p>")
        parts.append(img(s["cov_png"]))
        c = s["cst"]
        parts.append("<h3>Coverage statistics</h3>" + img(s["cst_png"]))
        parts.append(table(pd.DataFrame([{
            "SD": round(c["sd_depth"], 1), "p5": c["p5_depth"], "p95": c["p95_depth"], "≥5x %": round(c["pct_ge5x"], 2),
            "≥20x %": round(c["pct_ge20x"], 2), "≥50x %": round(c["pct_ge50x"], 2),
            "fold-80": "NA" if c["fold80"] is None else round(c["fold80"], 2), "uniformity %": round(c["uniformity_pct"], 1),
            "low regions": c["n_low_regions"], "low bp": c["low_region_bp"], "longest gap (bp)": c["longest_gap_bp"],
            "worst 100 bp window": f"{c['min_window_mean']:.1f}x @ {c['min_window_start']}",
            "GC x depth r": "NA" if c["gc_depth_r"] is None else round(c["gc_depth_r"], 2)}])))
        parts.append("<h3>Heteroplasmy and read divergence</h3>" + img(s["het_png"]))
        res = s["res"]
        if not res.sites.empty:
            show = res.sites[res.sites["class"] != "ARTIFACT"][["pos", "major", "minor", "depth", "n_minor", "maf", "q_binom", "block_size", "class", "consensus_mismatch"]]
            parts.append("<h3>Sites</h3>" + table(show))
        parts.append("<h3>NUMT evidence</h3>")
        if sm["numt_blocks"]:
            parts.append(f"<p>Blocks of linked variants (bp): <b>{html.escape(sm['numt_blocks'])}</b></p>")
        parts.append(table(res.numt))
        if len(res.breakpoints):
            parts.append("<p class='note'>Recurrent clipping points (possible NUMT borders, deletions or assembly errors):</p>" + table(res.breakpoints, 20))
        if res.blast is not None:
            parts.append("<p class='note'>BLAST against the nuclear genome:</p>" + table(res.blast, 20))
        if len(res.gaps):
            parts.append("<p class='note'>Coverage gaps:</p>" + table(res.gaps, 20))
    (out / "report.html").write_text("".join(parts) + "</body></html>")
