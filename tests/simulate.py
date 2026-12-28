"""Simulate a mitogenome, paired reads, one heteroplasmy (12%) and one NUMT (600 bp, ~5% divergent, ~5% of local coverage)."""
import gzip
import sys
from pathlib import Path

import numpy as np

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def mutate(seq, rate, rng):
    s = list(seq)
    for i in np.where(rng.random(len(s)) < rate)[0]:
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def simulate(out: Path, L=16500, depth=300, rl=150, seed=1, numt_share=0.05):
    rng = np.random.default_rng(seed)
    genome = "".join(rng.choice(list("ACGT"), L))
    het_pos = 8000
    alt = rng.choice([b for b in "ACGT" if b != genome[het_pos]])
    numt_a, numt_b = 3000, 3600
    numt = mutate(genome[numt_a:numt_b], 0.05, rng)
    truth = {"het_pos": het_pos + 1, "numt": (numt_a + 1, numt_b)}
    n_pairs = int(L * depth / (2 * rl))
    flank = lambda n: "".join(rng.choice(list("ACGT"), n))   # nuclear flanks (do not map)
    numt = flank(300) + numt + flank(300)
    truth["numt_seq"] = numt
    nm = int(n_pairs * len(numt) / L * numt_share)          # ~5% of local coverage by default
    out.mkdir(parents=True, exist_ok=True)
    f1, f2 = (gzip.open(out / f"SRR9000001_{i}.fastq.gz", "wt") for i in (1, 2))
    circ = genome + genome[:1000]
    for k in range(n_pairs + nm):
        if k < n_pairs:
            ins = int(rng.normal(400, 40))
            st = int(rng.integers(0, L))
            frag = circ[st:st + ins]
            # reads over the heteroplasmic site: 12% carry the alternative allele
            if st <= het_pos < st + len(frag) and rng.random() < 0.12:
                i = het_pos - st
                frag = frag[:i] + alt + frag[i + 1:]
            if st < 1000 and st + ins > L:       # nothing: circ already covers the junction
                pass
        else:
            ins = int(rng.normal(400, 40))
            st = int(rng.integers(0, len(numt) - 200))
            frag = numt[st:st + ins]
        if len(frag) < rl + 20:
            continue
        r1, r2 = frag[:rl], revcomp(frag)[:rl]
        if rng.random() < 0.5:
            r1, r2 = r2, r1
        for fh, r in ((f1, r1), (f2, r2)):
            r = mutate(r, 0.002, rng)
            fh.write(f"@r{k}\n{r}\n+\n{'I' * len(r)}\n")
    f1.close(); f2.close()
    # a second fake genome without reads, only to test the matching
    other = "".join(rng.choice(list("ACGT"), 3000))
    (out / "genomes.fasta").write_text(f">NC_000001.1 Foo bar mitochondrion, complete genome\n{genome}\n>NC_000002.1 Baz qux mitochondrion\n{other}\n")
    (out / "species.csv").write_text("Species,SRA\nFoo bar,SRR9000001\n")
    return truth


if __name__ == "__main__":
    print(simulate(Path(sys.argv[1])))
