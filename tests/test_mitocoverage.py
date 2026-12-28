import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import simulate  # noqa: E402
from mitocoverage import cli, inputs  # noqa: E402


def test_table_detection_and_matching(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">NC_1.1 Homo sapiens mitochondrion\nACGT\n>MK22 Danio_rerio\nACGT\n>XX Outra especie\nAC\n")
    t = tmp_path / "t.tsv"
    t.write_text("Nome\tRun\nHomo sapiens\tSRR000001\nDanio rerio\tSRR000002;SRR000003\nFalta aqui\tSRR000004\n")
    jobs, warns = inputs.build_jobs(fa, t)
    assert [(j.species, j.sra, j.genome.name) for j in jobs] == [
        ("Homo sapiens", "SRR000001", "NC_1.1"), ("Danio rerio", "SRR000002", "MK22"), ("Danio rerio", "SRR000003", "MK22")]
    assert any("Falta aqui" in w for w in warns) and any("XX" in w for w in warns)


def test_xlsx(tmp_path):
    import openpyxl
    wb = openpyxl.Workbook(); ws = wb.active
    ws.append(["species", "sra"]); ws.append(["Foo bar", "ERR123456"])
    wb.save(tmp_path / "t.xlsx")
    (tmp_path / "dataset_1.dat").write_bytes((tmp_path / "t.xlsx").read_bytes())   # no extension, as in Galaxy
    assert inputs.read_pairs(tmp_path / "dataset_1.dat") == [("Foo bar", "ERR123456")]
    assert inputs.read_pairs(tmp_path / "t.xlsx") == [("Foo bar", "ERR123456")]


def test_bad_accession(tmp_path):
    t = tmp_path / "t.csv"; t.write_text("sp,sra\nA b,SRR1\nC d,SRR123456\n")
    with pytest.raises(inputs.InputError):
        inputs.read_pairs(t)
    w = []
    assert inputs.read_pairs(t, w) == [("C d", "SRR123456")] and "SRR1" in w[0]


def test_nothing_matches_gives_empty_report(tmp_path):
    (tmp_path / "g.fa").write_text(">NC_1 Foo bar\nACGT\n")
    (tmp_path / "t.csv").write_text("sp,sra\nOutra especie,SRR123456\n")
    out = tmp_path / "out"
    assert cli.main(["--fasta", str(tmp_path / "g.fa"), "--table", str(tmp_path / "t.csv"), "-o", str(out), "--no-nuclear-search"]) == 0
    assert "nothing to analyse" in (out / "report.html").read_text()


def test_end_to_end(tmp_path):
    shutil_ok = __import__("shutil").which("bwa") or __import__("shutil").which("minimap2")
    if not shutil_ok:
        pytest.skip("no aligner")
    truth = simulate.simulate(tmp_path / "sim", depth=200)
    out = tmp_path / "out"
    rc = cli.main(["--fasta", str(tmp_path / "sim/genomes.fasta"), "--table", str(tmp_path / "sim/species.csv"),
                   "--reads-dir", str(tmp_path / "sim"), "-o", str(out), "--zip", "--no-nuclear-search"])
    assert rc == 0 and (out / "report.html").exists() and (out / "details.zip").exists()
    s = pd.read_csv(out / "summary.tsv", sep="\t").iloc[0]
    assert 150 < s.mean_depth < 260 and s.circular_support and s.pct_ge10 == 100
    cst = pd.read_csv(out / "coverage_stats.tsv", sep="\t").iloc[0]
    assert cst.pct_ge100x == 100 and 0 < cst.fold80 < 1.5 and cst.n_gaps == 0 and cst.p5_depth < cst.p95_depth
    assert (out / "per_sample/Foo_bar_SRR9000001/coverage_stats.png").exists()
    sites = pd.read_csv(out / "heteroplasmy_sites.tsv", sep="\t")
    het = sites[sites["class"] == "HETEROPLASMY"]
    assert list(het.pos) == [truth["het_pos"]]
    numt = sites[sites["class"] == "NUMT_SUSPECT"]
    assert len(numt) >= 10 and numt.pos.between(truth["numt"][0], truth["numt"][1]).all()


def test_species_check():
    h = "NC_1.1 Danio rerio mitochondrion, complete genome"
    assert inputs.species_check("Danio rerio", "Danio rerio", h)[0] == "OK"
    assert inputs.species_check("Danio rerio", "zebrafish", h)[0] == "OK"          # matches the header
    assert inputs.species_check("Danio albolineatus", "Danio rerio", h)[0] == "SAME_GENUS"
    assert inputs.species_check("Homo sapiens", "Danio rerio", h)[0] == "MISMATCH"
    assert inputs.species_check("human gut metagenome", "Danio rerio", h)[0] == "MISMATCH"
    assert inputs.species_check(None, "Danio rerio", h)[0] == "NO_INFO"


def test_loose_matching_only_when_unambiguous(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">Entelurus_aequoreus\nACGT\n>Syngnathus_floridae_B\nACGT\n>Syngnathus_floridae_C\nACGT\n"
                  ">Corythoichthys_intestinalis\nACGT\n")
    t = tmp_path / "t.tsv"
    t.write_text("sp\tsra\nEntelurus_aequoreus_A\tSRR100001\nCorythoichthys_intestinalis_SRR34960512\tSRR34960512\n"
                 "Syngnathus_floridae_D\tSRR100002\nSyngnathus_floridae_B\tSRR100003\nNada_aqui\tSRR100004\n")
    jobs, warns = inputs.build_jobs(fa, t)
    got = {j.sra: j.genome.name for j in jobs}
    assert got == {"SRR100001": "Entelurus_aequoreus", "SRR34960512": "Corythoichthys_intestinalis",
                   "SRR100003": "Syngnathus_floridae_B"}                        # D is ambiguous (B and C): skipped
    assert any("Syngnathus_floridae_D" in w and "ambiguous" in w for w in warns)
    assert any("base name" in w and "Entelurus_aequoreus_A" in w for w in warns)


def test_download_resumes_and_survives_truncation(tmp_path, monkeypatch):
    import gzip
    import threading
    from http.server import BaseHTTPRequestHandler, HTTPServer
    from mitocoverage import fetch

    fq = "".join(f"@r{i}\nACGTACGTAC\n+\nIIIIIIIIII\n" for i in range(5000)).encode()
    gz = gzip.compress(fq)
    state = {"first": True, "ranges": []}

    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_GET(self):
            lo, _, hi = self.headers["Range"].split("=")[1].partition("-")
            lo, hi = int(lo), min(int(hi), len(gz) - 1)
            state["ranges"].append(lo)
            body = gz[lo:hi + 1]
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {lo}-{hi}/{len(gz)}")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            if state["first"]:                       # first connection drops in the middle of the range
                state["first"] = False
                self.wfile.write(body[: len(body) // 3])
                self.wfile.flush()
                self.connection.close()
                return
            self.wfile.write(body)

    srv = HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        part = tmp_path / "a.part.gz"
        monkeypatch.setattr(fetch.time, "sleep", lambda s: None)      # do not wait for the retry back-off
        fetch._ranged_download(f"http://127.0.0.1:{srv.server_port}/x.gz", part, len(gz))
        assert part.read_bytes() == gz and len(state["ranges"]) >= 2 and state["ranges"][1] > 0   # resumed from the point of the drop
        # truncated .gz prefix: only intact records, honouring the requested limit
        cut = tmp_path / "cut.gz"
        cut.write_bytes(gz[: len(gz) // 2])
        out = tmp_path / "o.fastq.gz"
        n = fetch._write_reads([cut], [out], 100000)
        assert 0 < n < 5000
        assert gzip.open(out, "rt").read().count("\n") == 4 * n
        n2 = fetch._write_reads([cut], [tmp_path / "p.fastq.gz"], 100)
        assert n2 == 100
    finally:
        srv.shutdown()


def test_depth_spike_detects_adapter_and_inflated_mean():
    import numpy as np
    from mitocoverage import analysis
    rng = np.random.default_rng(0)
    seq = "".join(rng.choice(list("ACGT"), 3000))
    seq = seq[:1000] + "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC" + seq[1034:]
    depth = np.full(3000, 30)
    depth[1000:1034] = 100000
    sp = analysis.depth_spikes(depth, seq)
    assert len(sp) == 1 and sp.adapter[0] == "Illumina TruSeq" and sp.start[0] == 1001 and sp.length[0] == 34
    assert len(analysis.depth_spikes(np.full(3000, 30), seq)) == 0


def test_mixture_not_called_heteroplasmy():
    import pandas as pd
    from mitocoverage import analysis
    def sites(mafs):
        return pd.DataFrame({"pos": range(100, 100 + 50 * len(mafs), 50), "maf": mafs, "filters": [""] * len(mafs)})
    mixed = analysis.classify(sites([0.3] * 10), {})
    assert set(mixed["class"]) == {"POSSIBLE_MIXTURE"}
    few = analysis.classify(sites([0.3] * 3), {})
    assert set(few["class"]) == {"HETEROPLASMY"}
    low = analysis.classify(sites([0.03] * 10), {})
    assert set(low["class"]) == {"HETEROPLASMY"}


def test_grade_uses_depth_without_spike():
    from mitocoverage import analysis
    base = dict(mean_depth=7000, median_depth=8, mean_depth_no_spike=8.0, pct_ge10=95, n_gaps=0, gap_bp=0, n_spikes=1,
                spike_bp=60, spike_max_fold=900, spike_adapter="Illumina TruSeq", n_possible_mixture=0, mixture_maf_median=None,
                circular_support=True, n_consensus_mismatch=0)
    st, why = analysis.grade(base)
    assert st == "FAIL" and "depth spike" in why and "TruSeq" in why


def test_choose_assembly_prefers_reference_and_skips_big_or_missing():
    from mitocoverage import nuclear
    def rep(acc, cat, level, size, n50, status="current"):
        return {"accession": acc, "assembly_info": {"refseq_category": cat, "assembly_level": level, "assembly_status": status,
                                                    "assembly_name": "x"}, "assembly_stats": {"total_sequence_length": str(int(size)), "contig_n50": int(n50)}}
    reps = [rep("GCA_1.1", "na", "Chromosome", 1e9, 5e7), rep("GCF_2.1", "reference genome", "Scaffold", 1e9, 1e6),
            rep("GCA_3.1", "na", "Complete Genome", 9e9, 1e8), rep("GCA_4.1", "na", "Chromosome", 1e9, 1e7, status="suppressed")]
    assert nuclear.choose_assembly(reps, int(6e9))["accession"] == "GCF_2.1"
    # a genome already in the (shared) cache wins, unless it is no longer current
    assert nuclear.choose_assembly(reps, int(6e9), frozenset({"GCA_1.1"}))["accession"] == "GCA_1.1"
    assert nuclear.choose_assembly(reps, int(6e9), frozenset({"GCA_4.1"}))["accession"] == "GCF_2.1"
    assert nuclear.choose_assembly([reps[2]], int(6e9)) is None
    assert nuclear.choose_assembly([], int(6e9)) is None
    assert nuclear.ftp_url(reps[1] | {"accession": "GCF_024217435.2", "assembly_info": {"assembly_name": "RoL Ssco 1.2"}}).endswith(
        "GCF/024/217/435/GCF_024217435.2_RoL_Ssco_1.2/GCF_024217435.2_RoL_Ssco_1.2_genomic.fna.gz")


def test_species_without_assembly_is_skipped(tmp_path, monkeypatch):
    from mitocoverage import nuclear
    monkeypatch.setattr(nuclear, "find_assembly", lambda taxon, max_gb, cache=None: None)
    ng = nuclear.get_nuclear_genome("12345", tmp_path)
    assert ng.db is None and "no nuclear genome" in ng.reason
    monkeypatch.setattr(nuclear, "find_assembly", lambda taxon, max_gb, cache=None: (_ for _ in ()).throw(RuntimeError("offline")))
    assert nuclear.get_nuclear_genome("12345", tmp_path).db is None


def test_cached_genome_is_used_and_kept(tmp_path, monkeypatch):
    """A <accession>.fna.gz already in the cache (as NumtTrace keeps it) is indexed without a download and kept."""
    import gzip
    import shutil as sh
    from mitocoverage import nuclear
    if not sh.which("makeblastdb"):
        pytest.skip("no BLAST+")
    with gzip.open(tmp_path / "GCA_9.1.fna.gz", "wt") as fh:
        fh.write(">chr1\n" + "ACGTTGCAAC" * 50 + "\n>chrM mitochondrion\n" + "TTTT" * 50 + "\n")
    monkeypatch.setattr(nuclear, "_download", lambda url, dest, tries=30: (_ for _ in ()).throw(AssertionError("downloaded")))
    db = nuclear.build_db("https://example.invalid/x.fna.gz", tmp_path, "GCA_9.1")
    from mitocoverage.analysis import _is_blast_db
    assert (tmp_path / "GCA_9.1.fna.gz").exists() and _is_blast_db(db)


def test_unsupported_base_and_mito_reads(tmp_path):
    """An assembly base no read carries is a CONSENSUS_MISMATCH site (with its genome); --mito-reads writes the
    mapped reads, both mates."""
    import shutil as sh
    if not (sh.which("minimap2") or sh.which("bwa")):
        pytest.skip("no aligner")
    simulate.simulate(tmp_path / "sim", depth=200)
    fa = tmp_path / "sim/genomes.fasta"
    lines = fa.read_text().splitlines()
    seq = list("".join(lines[1:]))
    pos = 5000
    seq[pos - 1] = {"A": "C", "C": "G", "G": "T", "T": "A"}[seq[pos - 1]]
    fa.write_text(lines[0] + "\n" + "".join(seq) + "\n")
    out = tmp_path / "out"
    rc = cli.main(["--fasta", str(fa), "--table", str(tmp_path / "sim/species.csv"), "--reads-dir", str(tmp_path / "sim"),
                   "-o", str(out), "--no-nuclear-search", "--mito-reads"])
    assert rc == 0
    sites = pd.read_csv(out / "heteroplasmy_sites.tsv", sep="\t")
    hit = sites[sites.pos == pos]
    assert len(hit) == 1 and hit["class"].iloc[0] == "CONSENSUS_MISMATCH" and hit.genome.iloc[0] == lines[0][1:].split()[0]
    fq = sorted((out / "mito_reads").iterdir())
    assert [f.name.rsplit("_", 1)[1] for f in fq] == ["1.fastq.gz", "2.fastq.gz"]
    import gzip
    n1, n2 = (sum(1 for _ in gzip.open(f, "rt")) // 4 for f in fq)
    assert n1 == n2 > 1000


def test_shared_library_downloaded_once(tmp_path, monkeypatch):
    """Several genomes from one SRA run (one mitogenome assembled several ways): one download, used by all."""
    from mitocoverage import fetch
    (tmp_path / "g.fa").write_text(">A1 Panthera onca\n" + "ACGT" * 50 + "\n>A2 Panthera onca\n" + "ACGT" * 50 + "\n"
                                   ">B1 Panthera leo\n" + "ACGT" * 50 + "\n")
    (tmp_path / "t.tsv").write_text("id\tsra\nA1\tSRR0000001\nA2\tSRR0000001\nB1\tSRR0000002\n")
    calls, used = [], []
    monkeypatch.setattr(fetch, "get_reads", lambda acc, dest, *a, **k: calls.append(acc) or (acc, dest))
    monkeypatch.setattr(cli, "run_job", lambda job, a, work, out, nuc, fut: used.append(fut.result()) or 1 / 0)
    cli.main(["--fasta", str(tmp_path / "g.fa"), "--table", str(tmp_path / "t.tsv"), "-o", str(tmp_path / "out"),
              "--no-nuclear-search", "--prefetch", "3"])
    assert sorted(calls) == ["SRR0000001", "SRR0000002"]
    assert [u[0] for u in used] == ["SRR0000001", "SRR0000001", "SRR0000002"] and used[0] == used[1]


def test_numt_haplotype_from_reads_called_by_the_nuclear_genome(tmp_path):
    """Each linked block gives two sequences from the reads; the nuclear genome tells which is the NUMT, whether
    the NUMT reads are the minority (5% of the local coverage) or the majority (3x the mtDNA), and a contig that
    is the mitogenome itself (organelle left in the assembly) is not taken for a NUMT."""
    import shutil as sh
    if not (sh.which("minimap2") or sh.which("bwa")) or not sh.which("blastn"):
        pytest.skip("no aligner or blast")
    for share, numt_side in ((0.05, "minor"), (3.0, "major")):
        d = tmp_path / f"s{share}"
        truth = simulate.simulate(d / "sim", depth=150, numt_share=share)
        mito = "".join((d / "sim/genomes.fasta").read_text().split("\n")[1:2])
        rng = __import__("random").Random(5)
        rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
        (d / "nuclear.fa").write_text(f">chr1\n{rnd(20000)}{truth['numt_seq']}{rnd(20000)}\n>scaffold_mt\n{mito}{mito[:3000]}\n")
        out = d / "out"
        rc = cli.main(["--fasta", str(d / "sim/genomes.fasta"), "--table", str(d / "sim/species.csv"),
                       "--reads-dir", str(d / "sim"), "-o", str(out), "--nuclear", str(d / "nuclear.fa")])
        assert rc == 0
        heads = [l for l in (out / "numt_haplotypes.fasta").read_text().splitlines() if l.startswith(">")]
        assert heads and all(f"[allele={numt_side}]" in h and "[call=NUMT]" in h for h in heads), heads
        both = (out / "block_haplotypes.fasta").read_text()
        assert "[call=mtDNA]" in both
        hits = pd.read_csv(out / "numt_candidates.tsv", sep="\t")
        assert not hits.detail.str.contains("scaffold_mt").any()
