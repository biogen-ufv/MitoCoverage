# MitoCoverage

Cobertura de mitogenomas montados usando as reads da biblioteca SRA de origem, com detecção de **NUMTs** e **heteroplasmia**.
Python + pysam/minimap2/samtools; empacotado como ferramenta Galaxy (`galaxy/mitocoverage.xml`).

## Uso

    mitocoverage --fasta mitogenomas.fasta --table especies.xlsx -o saida/ [--nuclear genoma_nuclear.fa]

- `--table`: CSV/TSV/XLSX com *espécie* e *SRA* (colunas detectadas pelo conteúdo/cabeçalho; vários SRAs por linha separados por `;`).
- `--reads-dir`: usa `<SRA>_1.fastq.gz`/`_2.fastq.gz`/`<SRA>.fastq.gz` locais em vez de baixar.
- `--max-reads` (padrão 5 milhões de spots), `--platform auto|short|hifi|ont`.
- `--source auto|ncbi|ena`: auto tenta o NCBI SRA (`sra-tools`) e cai para o ENA (retomável, md5 não conferido); é a mesma ordem do MitoZilla, pois o ENA recusa conexões e corta transferências com frequência. A espécie e a plataforma vêm do NCBI RunInfo (ENA como reserva).
- `--prefetch N` (padrão 3): bibliotecas baixadas em paralelo, à frente da análise. Os downloads do ENA são retomáveis (Range) e abandonam conexões lentas.
- `--escalate-below X`: se a profundidade média ficar abaixo de X× e a biblioteca tiver mais reads, baixa 4× mais (até `--escalate-max`) e refaz só essa amostra.

Conferência de espécie: o nome registrado no SRA (ENA) é comparado com a planilha e o cabeçalho do FASTA (`OK`, `MESMO_GENERO`, `DIVERGENTE`, `SEM_INFO`); só anota, não descarta (`--no-species-check` desliga).

Saídas: `report.html`, `summary.tsv`, `heteroplasmy_sites.tsv`, `numt_candidates.tsv`, `coverage_windows.tsv`,
`per_sample/<amostra>/{coverage.png,heteroplasmy.png,depth.tsv}` (`details.zip` com `--zip`).

## Método

1. Pareia espécie → genoma (nome, acessão ou id) → SRA. Reads vêm do ENA (streaming parcial) ou sra-tools.
2. Mapeamento com minimap2 (`sr`/`map-hifi`/`map-ont`; bwa mem como alternativa para reads curtas) numa referência com o
   início duplicado ao fim; contagens por posição são dobradas, então a junção circular fica coberta.
3. Cobertura: média/mediana/CV, % ≥1/10/30/100x, lacunas, reads sobre a junção.
4. Heteroplasmia: alelo menor vs. erro de sequenciamento (binomial + FDR), viés de fita, homopolímeros.
5. NUMTs: (i) blocos de ≥3 variantes de baixa frequência ligadas nas mesmas reads, (ii) janelas com excesso de reads
   divergentes (NM/aln), (iii) clipagens recorrentes, (iv) BLAST contra o genoma nuclear, se fornecido.

Classes dos sítios: `HETEROPLASMIA`, `NUMT_SUSPEITO` (bloco ligado, MAF ≤ 20%), `HAPLOTIPO_LIGADO` (bloco ligado, MAF alta),
`ARTEFATO` (não significativo, viés de fita, homopolímero).

## Limitações

Sem genoma nuclear, NUMTs recentes (<2% de divergência) não se distinguem de heteroplasmia. Indels não entram na
chamada de heteroplasmia. Com ONT, só frequências altas são confiáveis.

## Testes e instalação no Galaxy

    .venv/bin/python -m pytest tests          # simula genoma, heteroplasmia (12%) e NUMT (5% div.)
    galaxy/deploy.sh                          # copia para galaxy_storage/local_tools/mitocoverage

Depois adicione `<tool file="/export/local_tools/mitocoverage/mitocoverage.xml" />` à seção *Mitochondria* de
`~/galaxy/local_tools/local_tool_conf.xml`.
