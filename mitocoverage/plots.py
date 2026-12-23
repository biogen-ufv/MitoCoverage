"""Figuras (matplotlib, backend Agg)."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

C = {"cov": "#2f6f9f", "het": "#d1495b", "numt": "#edae49", "art": "#9aa0a6", "ok": "#3a8f5c", "low": "#c44536"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 110})


def coverage_fig(res, title, path):
    d = res.depth
    L = len(d)
    x = np.arange(1, L + 1)
    fig, ax = plt.subplots(2, 1, figsize=(10, 5.2), gridspec_kw={"height_ratios": [3, 1]}, sharex=True)
    wide = d.max() > 30 * max(np.median(d), 1)          # grande amplitude: escala log; senão linear
    if wide:
        ax[0].fill_between(x, d + 1, 1, color=C["cov"], lw=0, alpha=.85)
        ax[0].set_yscale("log")
    else:
        ax[0].fill_between(x, d, 0, color=C["cov"], lw=0, alpha=.85)
        ax[0].set_ylim(0, d.max() * 1.1)
    ax[0].axhline(max(res.summary["mean_depth"], 1), color="k", ls="--", lw=.8)
    ax[0].text(L * 0.995, max(res.summary["mean_depth"], 1) * 1.15, f"média {res.summary['mean_depth']:.0f}x",
               ha="right", fontsize=8)
    for _, r in res.gaps.iterrows():
        ax[0].axvspan(r.start, r.end, color=C["low"], alpha=.35, lw=0)
    ax[0].set_ylabel("profundidade (log)" if wide else "profundidade")
    ax[0].set_title(title, loc="left", fontweight="bold")
    # trilha de eventos
    a = ax[1]
    a.set_ylim(0, 3); a.set_yticks([0.5, 1.5, 2.5]); a.set_yticklabels(["quebras", "NUMT", "heteropl."])
    if not res.sites.empty:
        for cls, y, col in (("HETEROPLASMIA", 2.5, C["het"]), ("NUMT_SUSPEITO", 1.5, C["numt"])):
            s = res.sites[res.sites["class"] == cls]
            a.vlines(s.pos, y - .4, y + .4, color=col, lw=1.2)
    for _, r in res.numt.iterrows():
        a.add_patch(plt.Rectangle((r.start, 1.1), r.end - r.start, .8, color=C["numt"], alpha=.5, lw=0))
    if res.blast is not None and len(res.blast):
        for _, r in res.blast.iterrows():
            a.add_patch(plt.Rectangle((min(r.mito_start, r.mito_end), 1.1), abs(r.mito_end - r.mito_start), .8,
                                      color="#8a5a00", alpha=.5, lw=0))
    if len(res.breakpoints):
        a.vlines(res.breakpoints.pos, .1, .9, color="#6d597a", lw=1.2)
    a.set_xlabel("posição no mitogenoma (pb)")
    a.set_xlim(1, L)
    fig.tight_layout()
    fig.savefig(path); plt.close(fig)


def hetero_fig(res, title, path):
    s = res.sites
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4), gridspec_kw={"width_ratios": [3, 1.3]})
    L = len(res.depth)
    for cls, col, lab in (("HETEROPLASMIA", C["het"], "heteroplasmia"), ("NUMT_SUSPEITO", C["numt"], "NUMT suspeito"),
                          ("HAPLOTIPO_LIGADO", "#6d597a", "haplótipo ligado"),
                          ("ARTEFATO", C["art"], "artefato/ruído")):
        t = s[s["class"] == cls] if not s.empty else s
        if len(t):
            ax[0].scatter(t.pos, t.maf * 100, s=14 + 3 * np.log10(t.depth + 1), c=col, label=f"{lab} ({len(t)})",
                          alpha=.85, edgecolors="none")
    ax[0].set_xlim(1, L); ax[0].set_xlabel("posição (pb)"); ax[0].set_ylabel("frequência do alelo menor (%)")
    ax[0].set_ylim(0, max(10, 1.15 * 100 * (s.maf.max() if not s.empty else 0)))
    ax[0].set_title(title, loc="left", fontweight="bold")
    if not s.empty:
        ax[0].legend(frameon=False, fontsize=8)
    else:
        ax[0].text(.5, .5, "nenhum sítio polimórfico acima dos limiares", ha="center", transform=ax[0].transAxes)
    w = res.windows
    ax[1].plot(w.frac_divergent * 100, (w.start + w.end) / 2, color=C["numt"])
    ax[1].invert_yaxis(); ax[1].set_xlabel("% reads divergentes"); ax[1].set_ylabel("posição (pb)")
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def overview_fig(summaries, path):
    names = [s["label"] for s in summaries]
    n = len(names)
    fig, ax = plt.subplots(1, 3, figsize=(11, max(2.6, .38 * n + 1.2)), sharey=True)
    y = np.arange(n)
    cols = [{"OK": C["ok"], "ATENCAO": C["numt"], "FALHA": C["low"]}[s["status"]] for s in summaries]
    ax[0].barh(y, [s["mean_depth"] for s in summaries], color=cols); ax[0].set_xscale("symlog")
    ax[0].set_title("profundidade média (x)", loc="left")
    ax[1].barh(y, [s["pct_ge10"] for s in summaries], color=C["cov"]); ax[1].set_xlim(0, 100)
    ax[1].set_title("% do genoma ≥10x", loc="left")
    ax[2].barh(y - .18, [s["n_heteroplasmy"] for s in summaries], .36, color=C["het"], label="heteroplasmia")
    ax[2].barh(y + .18, [s["n_numt_sites"] for s in summaries], .36, color=C["numt"], label="NUMT suspeito")
    ax[2].legend(frameon=False, fontsize=8); ax[2].set_title("sítios", loc="left")
    ax[0].set_yticks(y); ax[0].set_yticklabels(names); ax[0].invert_yaxis()
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def coverage_stats_fig(depth, st, title, path):
    """Histograma da profundidade e curva de amplitude (% do genoma com profundidade >= X)."""
    d = np.asarray(depth)
    xmax = max(10.0, float(np.percentile(d, 99.5)) * 1.05)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
    ax[0].hist(np.clip(d, 0, xmax), bins=40, range=(0, xmax), weights=np.full(len(d), 100 / len(d)), color=C["cov"], alpha=.85)
    ax[0].axvline(st["mean_depth"], color="k", ls="--", lw=.8)
    ax[0].text(st["mean_depth"], ax[0].get_ylim()[1] * .95, f" média {st['mean_depth']:.0f}x", fontsize=8, va="top")
    ax[0].set_xlabel("profundidade (x)"); ax[0].set_ylabel("% das bases")
    ax[0].set_title(title, loc="left", fontweight="bold")
    xs = np.linspace(0, xmax, 200)
    ds = np.sort(d)
    ax[1].plot(xs, 100 * (len(d) - np.searchsorted(ds, xs, side="left")) / len(d), color=C["cov"], lw=2)
    for i, t in enumerate((10, 30, 100)):
        if t <= xmax:
            v = st[f"pct_ge{t}x"]
            ax[1].plot([t], [v], "o", color=C["low"], ms=5)
            ax[1].annotate(f"{t}x: {v:.1f}%", (t, v), textcoords="offset points", xytext=(6, 6 if i % 2 == 0 else -14), fontsize=8)
    ax[1].set_ylim(0, 115); ax[1].set_yticks([0, 25, 50, 75, 100]); ax[0].set_xlim(0, xmax); ax[1].set_xlim(0, xmax); ax[1].set_xlabel("profundidade mínima X (x)"); ax[1].set_ylabel("% do genoma com ≥ X")
    f80 = "NA" if st["fold80"] is None else f"{st['fold80']:.2f}"
    ax[1].set_title(f"CV {st['cv']:.2f} · fold-80 {f80} · uniformidade {st['uniformity_pct']:.1f}%", loc="left", fontsize=9)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)
