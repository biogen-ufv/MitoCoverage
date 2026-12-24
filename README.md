# MitoCoverage

Coverage of assembled mitogenomes measured with the reads of the SRA library they came from, with detection of **NUMTs**
and **heteroplasmy**. Python + pysam/minimap2/samtools; packaged as a Galaxy tool (`galaxy/mitocoverage.xml`).

## Authors

Rubens Pasa, Fabiano Menegidio, Caroline Garcia and Karine Frehner Kavalco (affiliations and ORCIDs in `CITATION.cff`).

## Installation (standalone, without Galaxy)

External tools (on `PATH`): `minimap2`, `samtools`, `blast` (`blastn`, `makeblastdb`; for the NUMT BLAST) and `sra-tools`
(`fastq-dump`; downloads from NCBI SRA, ENA is the fallback). `bwa` is an optional fallback aligner for short reads.
With Conda:

    conda create -n mitocoverage -c conda-forge -c bioconda python=3.10 minimap2 samtools blast sra-tools pysam
    conda activate mitocoverage
    git clone https://github.com/biogen-ufv/MitoCoverage && cd MitoCoverage
    pip install .            # pandas, numpy, scipy, matplotlib, openpyxl, pysam are installed as Python dependencies

Check it works (the tests simulate a genome, reads, a heteroplasmy and a NUMT; no network needed):

    pip install pytest && pytest tests

## Usage

Minimal run (the table has the species name and the SRA run of each mitogenome in the multi-FASTA):

    mitocoverage --fasta mitogenomes.fasta --table species.csv -o out/ --threads 8
    # then open out/report.html

`species.csv` example:

    species,sra
    Syngnathus_scovelli,SRR1234567
    Danio_rerio,SRR7654321;SRR7654322

The first run also downloads the nuclear genome of each species from NCBI into `~/.cache/mitocoverage/genomes`
(`--genome-cache` or `MITOCOVERAGE_GENOME_CACHE` change it); use `--no-nuclear-search` to skip it.

Full form:


    mitocoverage --fasta mitogenomes.fasta --table species.xlsx -o out/ [--nuclear nuclear_genome.fa | --no-nuclear-search]

- `--table`: CSV/TSV/XLSX with *species* and *SRA* (columns are detected from content/header; several runs per row are
  separated by `;`). The format is detected from the file content, so Galaxy `.dat` datasets work.
- Rows that match no genome, ambiguous names, invalid accessions and genomes without a row are **skipped with a warning**
  (shown in the report), never fatal. A name that does not match exactly is matched by its *base name* (replicate letters
  such as `_A` and accessions ignored) only when exactly one genome has that base name.
- `--reads-dir`: use local `<SRA>_1.fastq.gz`/`_2.fastq.gz`/`<SRA>.fastq.gz` instead of downloading.
- `--max-reads` (default 5 million spots), `--platform auto|short|hifi|ont`.
- `--source auto|ncbi|ena`: auto tries NCBI SRA (`sra-tools`) and falls back to ENA (resumable Range download that drops
  trickling connections). This is the same order as MitoZilla, because ENA often refuses connections and cuts transfers.
  The species and platform come from NCBI RunInfo (ENA as fallback).
- `--prefetch N` (default 3): libraries downloaded in parallel, ahead of the analysis.
- `--escalate-below X`: if mean depth falls below X and the library has more reads, download 4x more (up to
  `--escalate-max`) and redo that sample only.
- Species check: the name registered in the SRA is compared with the sheet and the FASTA header (`OK`, `SAME_GENUS`,
  `MISMATCH`, `NO_INFO`); annotation only, nothing is dropped (`--no-species-check` turns it off).

Outputs: `report.html`, `summary.tsv`, `coverage_stats.tsv`, `heteroplasmy_sites.tsv`, `numt_candidates.tsv`,
`coverage_windows.tsv`, `per_sample/<sample>/{coverage.png,coverage_stats.png,heteroplasmy.png,depth.tsv}`
(`details.zip` with `--zip`).

## Method

1. Match species -> genome (name, accession or id) -> SRA; get the reads.
2. Map with minimap2 (`sr`/`map-hifi`/`map-ont`; bwa mem as a fallback for short reads) onto a reference with the start
   duplicated at the end; per-position counts are folded back, so the circular junction is covered.
3. Coverage: mean/median/SD/CV, % at >=1/5/10/20/30/50/100x, fold-80, uniformity, gaps (>=20 bp), low-coverage regions,
   worst 100 bp window, GC x depth correlation, reads across the junction. Status OK / WARNING / FAIL with the reason
   (`status_reason`): FAIL = mean depth <10x or <90% of the genome at >=10x.
4. Heteroplasmy: minor allele vs. sequencing error (binomial + FDR), strand bias, homopolymers.
5. NUMTs: (i) blocks of >=3 linked low-frequency variants on the same reads, (ii) windows with an excess of divergent reads
   (NM/aligned length), (iii) recurrent clipping, (iv) BLAST against the species' nuclear genome. Unless `--nuclear` gives a FASTA or `--no-nuclear-search` is set, the
   assembly of the library's species is looked up at NCBI Datasets (reference/representative first, then the best
   assembly level and N50, up to `--nuclear-max-gb`, default 6), downloaded once into `--genome-cache`
   (`MITOCOVERAGE_GENOME_CACHE`, default `~/.cache/mitocoverage/genomes`), mitochondrial records are removed and a BLAST
   database is built. Species without an assembly (or any failure) are skipped with a note (`nuclear_note` in the report).

Depth spikes (regions >20x the median depth: an adapter inside the assembly, high-copy repeats) are listed in
`depth_spikes.tsv`, flagged in the status, and the mean depth is also reported without them (`mean_depth_no_spike`).
Eight or more sites at 10-50% minor-allele frequency are classed `POSSIBLE_MIXTURE` (second haplotype of a mixed sample
or contamination) instead of heteroplasmy.

Site classes: `HETEROPLASMY`, `POSSIBLE_MIXTURE`, `NUMT_SUSPECT` (linked block, minor-allele frequency <= 20%), `LINKED_HAPLOTYPE` (linked
block at higher frequency), `ARTIFACT` (not significant, strand bias, homopolymer).

## Limitations

Without a nuclear genome, recent NUMTs (<2% divergence) cannot be told apart from heteroplasmy. Indels are not part of the
heteroplasmy calls. With ONT only high frequencies are reliable. A library with few reads, or one not sequenced for the
mitogenome (e.g. targeted capture), has low coverage whatever the download limit.

## Tests and Galaxy installation

    .venv/bin/python -m pytest tests          # simulates a genome, a heteroplasmy (12%) and a NUMT (5% divergent)
    galaxy/deploy.sh                          # copies to galaxy_storage/local_tools/mitocoverage

Then add `<tool file="/export/local_tools/mitocoverage/mitocoverage.xml" />` to the *Mitochondria* section of
`~/galaxy/local_tools/local_tool_conf.xml`. Dependencies live in the conda environment `__mitocoverage_deps@1.0`.
