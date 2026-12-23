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
    (tmp_path / "dataset_1.dat").write_bytes((tmp_path / "t.xlsx").read_bytes())   # sem extensão, como no Galaxy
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
    assert cli.main(["--fasta", str(tmp_path / "g.fa"), "--table", str(tmp_path / "t.csv"), "-o", str(out)]) == 0
    assert "nada a analisar" in (out / "report.html").read_text()


def test_end_to_end(tmp_path):
    shutil_ok = __import__("shutil").which("bwa") or __import__("shutil").which("minimap2")
    if not shutil_ok:
        pytest.skip("sem alinhador")
    truth = simulate.simulate(tmp_path / "sim", depth=200)
    out = tmp_path / "out"
    rc = cli.main(["--fasta", str(tmp_path / "sim/genomes.fasta"), "--table", str(tmp_path / "sim/species.csv"),
                   "--reads-dir", str(tmp_path / "sim"), "-o", str(out), "--zip"])
    assert rc == 0 and (out / "report.html").exists() and (out / "details.zip").exists()
    s = pd.read_csv(out / "summary.tsv", sep="\t").iloc[0]
    assert 150 < s.mean_depth < 260 and s.circular_support and s.pct_ge10 == 100
    cst = pd.read_csv(out / "coverage_stats.tsv", sep="\t").iloc[0]
    assert cst.pct_ge100x == 100 and 0 < cst.fold80 < 1.5 and cst.n_gaps == 0 and cst.p5_depth < cst.p95_depth
    assert (out / "per_sample/Foo_bar_SRR9000001/coverage_stats.png").exists()
    sites = pd.read_csv(out / "heteroplasmy_sites.tsv", sep="\t")
    het = sites[sites["class"] == "HETEROPLASMIA"]
    assert list(het.pos) == [truth["het_pos"]]
    numt = sites[sites["class"] == "NUMT_SUSPEITO"]
    assert len(numt) >= 10 and numt.pos.between(truth["numt"][0], truth["numt"][1]).all()


def test_species_check():
    h = "NC_1.1 Danio rerio mitochondrion, complete genome"
    assert inputs.species_check("Danio rerio", "Danio rerio", h)[0] == "OK"
    assert inputs.species_check("Danio rerio", "zebrafish", h)[0] == "OK"          # bate com o cabeçalho
    assert inputs.species_check("Danio albolineatus", "Danio rerio", h)[0] == "MESMO_GENERO"
    assert inputs.species_check("Homo sapiens", "Danio rerio", h)[0] == "DIVERGENTE"
    assert inputs.species_check("human gut metagenome", "Danio rerio", h)[0] == "DIVERGENTE"
    assert inputs.species_check(None, "Danio rerio", h)[0] == "SEM_INFO"
