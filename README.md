# Awesome Genômica Fúngica

> Lista curada, em português, de ferramentas, bancos de dados e leituras para genômica de fungos patogênicos, com foco em *Candida auris* (*Candidozyma auris*), e de recursos vizinhos que costumam ser necessários: expressão gênica, genômica de consumo, estrutura de proteínas e reprodutibilidade.

Cada ferramenta traz a **última versão estável** (tag do GitHub ou pacote do Bioconda/PyPI) e o **artigo para citar**, com DOI conferido no Crossref. Dados verificados em **2026-12-23**; versões mudam, então confira sempre a página do projeto antes de fixar uma em um método. Ferramentas sem versão ou artigo listados são sites, bancos de dados ou projetos sem artigo revisado por pares.

Esta lista nasceu de uma triagem da *Awesome Bioinformatics* (domínio público), mas é organizada por **fluxo de trabalho**, não por tipo de arquivo, e é gerada a partir de um arquivo de dados ([`data/ferramentas.yml`](data/ferramentas.yml)). Para contribuir, veja o [guia](CONTRIBUTING.md).

## Sumário

- [Fluxo de referência](#fluxo-de-referência-genoma-de-um-patógeno-fúngico-haploide)
- [Qualidade de reads e perfil de k-mers](#qualidade-de-reads-e-perfil-de-k-mers)
- [Montagem, polimento e scaffolding](#montagem-polimento-e-scaffolding)
- [Qualidade, completude e contaminação de montagens](#qualidade-completude-e-contaminação-de-montagens)
- [Anotação estrutural e funcional (eucariotos)](#anotação-estrutural-e-funcional-eucariotos)
- [Predição de propriedades de proteínas (secretoma, adesinas, transportadores)](#predição-de-propriedades-de-proteínas-secretoma-adesinas-transportadores)
- [Genômica comparativa, sintenia e pangenoma](#genômica-comparativa-sintenia-e-pangenoma)
- [Variantes, SNPs e variação estrutural](#variantes-snps-e-variação-estrutural)
- [Alinhamento múltiplo e filogenia](#alinhamento-múltiplo-e-filogenia)
- [Resistência antifúngica e vigilância de fungos](#resistência-antifúngica-e-vigilância-de-fungos)
- [Expressão gênica: RNA-seq e RT-qPCR](#expressão-gênica-rna-seq-e-rt-qpcr)
- [Estrutura de proteínas, transportadores e docking](#estrutura-de-proteínas-transportadores-e-docking)
- [Workflows, ambientes e reprodutibilidade](#workflows-ambientes-e-reprodutibilidade)
- [Genômica de consumo (Raw Data), ancestralidade e farmacogenética](#genômica-de-consumo-raw-data-ancestralidade-e-farmacogenética)
- [Outras áreas úteis: metagenômica, bactérias e célula única](#outras-áreas-úteis-metagenômica-bactérias-e-célula-única)
- [Bancos de dados e recursos fúngicos](#bancos-de-dados-e-recursos-fúngicos)
- [Escrita científica, revisão de literatura e referências](#escrita-científica-revisão-de-literatura-e-referências)
- [Brasil: dados, regulação e comunidade](#brasil-dados-regulação-e-comunidade)
- [Leituras-chave sobre *C. auris* e genômica fúngica](#leituras-chave-sobre-c-auris-e-genômica-fúngica)
- [Contribuindo e licença](#contribuindo-e-licença)

---

## Fluxo de referência: genoma de um patógeno fúngico haploide

Um roteiro em oito etapas, montado só com ferramentas desta lista. É um ponto de partida: valide cada escolha com os seus dados.

| Etapa | Ferramentas | Onde na lista |
|---|---|---|
| 1. Qualidade de reads e k-mers | fastp, Kraken 2, Bracken, Jellyfish, GenomeScope 2.0, MultiQC | [Qualidade de reads e perfil de k-mers](#qualidade-de-reads-e-perfil-de-k-mers) |
| 2. Montagem e controle de qualidade | SPAdes, Flye, Polypolish, FCS (FCS-GX), QUAST, BUSCO, Merqury, pyani-plus | [Montagem, polimento e scaffolding](#montagem-polimento-e-scaffolding); [Qualidade, completude e contaminação de montagens](#qualidade-completude-e-contaminação-de-montagens) |
| 3. Anotação | Funannotate, Liftoff, eggNOG-mapper, InterProScan | [Anotação estrutural e funcional](#anotação-estrutural-e-funcional-eucariotos) |
| 4. Genômica comparativa e pangenoma | OrthoFinder, GENESPACE, CAFE 5, ntSynt | [Genômica comparativa, sintenia e pangenoma](#genômica-comparativa-sintenia-e-pangenoma) |
| 5. SNPs, clados e filogenia | MycoSNP, snp-dists, IQ-TREE 2, iTOL | [Variantes, SNPs e variação estrutural](#variantes-snps-e-variação-estrutural); [Alinhamento múltiplo e filogenia](#alinhamento-múltiplo-e-filogenia) |
| 6. Resistência antifúngica | ChroQueTas, FungAMR, SnpEff, mosdepth | [Resistência antifúngica e vigilância de fungos](#resistência-antifúngica-e-vigilância-de-fungos); [Variantes, SNPs e variação estrutural](#variantes-snps-e-variação-estrutural) |
| 7. Virulência e proteínas de superfície | PHI-base, SignalP 6.0, DeepTMHMM, NetGPI | [Bancos de dados e recursos fúngicos](#bancos-de-dados-e-recursos-fúngicos); [Predição de propriedades de proteínas](#predição-de-propriedades-de-proteínas-secretoma-adesinas-transportadores) |
| 8. Integração e associação | ComplexHeatmap, Scoary2, pyseer, treeWAS | [Alinhamento múltiplo e filogenia](#alinhamento-múltiplo-e-filogenia); [Genômica comparativa, sintenia e pangenoma](#genômica-comparativa-sintenia-e-pangenoma) |

Dica para fungos haploides: confira a ploidia nos parâmetros de qualquer chamador de variantes e use o *lineage* fúngico nas avaliações de completude.

## Qualidade de reads e perfil de k-mers

Primeira etapa de qualquer projeto de sequenciamento: limpar, medir e conhecer o que chegou do sequenciador.

- **[fastp](https://github.com/OpenGene/fastp)** `v1.4.0` — Filtragem, trimagem de adaptadores e relatório HTML em uma só passada, para reads curtos. [artigo, 2018](https://doi.org/10.1093/bioinformatics/bty560)
- **[FastQC](https://github.com/s-andrews/FastQC)** `v0.13.0` — Relatório visual de qualidade por amostra; ponto de partida clássico.
- **[MultiQC](https://github.com/MultiQC/MultiQC)** `v1.35` — Agrega os relatórios de dezenas de ferramentas e amostras em uma página. [artigo, 2016](https://doi.org/10.1093/bioinformatics/btw354)
- **[SeqKit](https://github.com/shenwei356/seqkit)** `v2.14.0` — Canivete suíço para FASTA/FASTQ: estatísticas, filtros, amostragem e conversões. [artigo, 2016](https://doi.org/10.1371/journal.pone.0163962)
- **[NanoPlot / NanoPack](https://github.com/wdecoster/NanoPlot)** `v1.48.0` — Gráficos e estatísticas de qualidade e comprimento para reads Nanopore. [artigo, 2018](https://doi.org/10.1093/bioinformatics/bty149)
- **[Filtlong](https://github.com/rrwick/Filtlong)** `v0.3.1` — Filtra reads longos por qualidade e comprimento, podendo usar reads curtos como referência.
- **[Kraken 2](https://github.com/DerrickWood/kraken2)** `2.17.2` — Classificação taxonômica rápida de reads; útil para detectar contaminação antes da montagem. [artigo, 2019](https://doi.org/10.1186/s13059-019-1891-0)
- **[Bracken](https://github.com/jenniferlu717/Bracken)** `v3.1` — Reestima abundâncias de espécies a partir da saída do Kraken 2. [artigo, 2017](https://doi.org/10.7717/peerj-cs.104)
- **[Jellyfish](https://github.com/gmarcais/Jellyfish)** `v2.3.1` — Contagem rápida de k-mers, base para estimar tamanho de genoma e heterozigose. [artigo, 2011](https://doi.org/10.1093/bioinformatics/btr011)
- **[GenomeScope 2.0](https://github.com/tbenavi1/genomescope2.0)** `v2.1.0` — Estima tamanho, ploidia e heterozigose do genoma a partir do histograma de k-mers. [artigo, 2020](https://doi.org/10.1038/s41467-020-14998-3)

## Montagem, polimento e scaffolding

De reads a contigs. Para fungos haploides de ~12 Mb, como a *C. auris*, a combinação long reads + polimento com reads curtos costuma dar montagens quase completas.

- **[Dorado](https://github.com/nanoporetech/dorado)** `v2.2.0` — Basecaller oficial da Oxford Nanopore, com modelos de alta precisão.
- **[Flye](https://github.com/mikolmogorov/Flye)** `2.9.7` — Montador de long reads (Nanopore/PacBio) baseado em grafos de repetições. [artigo, 2019](https://doi.org/10.1038/s41587-019-0072-8)
- **[NextDenovo](https://github.com/Nextomics/NextDenovo)** `v2.5.2` — Correção de erros e montagem de long reads ruidosos. [artigo, 2024](https://doi.org/10.1186/s13059-024-03252-4)
- **[Canu](https://github.com/marbl/canu)** `v2.3` — Montador de long reads com correção adaptativa por k-mers. [artigo, 2017](https://doi.org/10.1101/gr.215087.116)
- **[hifiasm](https://github.com/chhylp123/hifiasm)** `0.25.0` — Montador de reads PacBio HiFi com resolução de haplótipos. [artigo, 2021](https://doi.org/10.1038/s41592-020-01056-5)
- **[SPAdes](https://github.com/ablab/spades)** `v4.3.0` — Montador de reads curtos; também faz montagem híbrida com long reads. [artigo, 2012](https://doi.org/10.1089/cmb.2012.0021)
- **[Medaka](https://github.com/nanoporetech/medaka)** `v2.3.0` — Polimento de montagens Nanopore e chamada de variantes com redes neurais.
- **[Racon](https://github.com/lbcb-sci/racon)** `1.5.0` — Consenso rápido para polir montagens de long reads. [artigo, 2017](https://doi.org/10.1101/gr.214270.116)
- **[Pilon](https://github.com/broadinstitute/pilon)** `v1.24` — Polimento de montagem com reads curtos e detecção de variantes. [artigo, 2014](https://doi.org/10.1371/journal.pone.0112963)
- **[Polypolish](https://github.com/rrwick/Polypolish)** `v0.7.1` — Polimento com reads curtos que considera alinhamentos múltiplos, reduzindo erros em repetições. [artigo, 2022](https://doi.org/10.1371/journal.pcbi.1009802)
- **[NextPolish](https://github.com/Nextomics/NextPolish)** `v1.4.1` — Polimento com reads curtos e/ou longos. [artigo, 2020](https://doi.org/10.1093/bioinformatics/btz891)
- **[RagTag](https://github.com/malonge/RagTag)** `v2.1.1` — Ordena, orienta e corrige contigs usando uma referência (scaffolding guiado por homologia). [artigo, 2022](https://doi.org/10.1186/s13059-022-02823-7)
- **[minimap2](https://github.com/lh3/minimap2)** `v2.31` — Alinhador versátil para reads longos, montagens e genomas inteiros. [artigo, 2018](https://doi.org/10.1093/bioinformatics/bty191)
- **[BWA-MEM2](https://github.com/bwa-mem2/bwa-mem2)** `v2.3` — Versão mais rápida do BWA-MEM para reads curtos.
- **[SAMtools](https://github.com/samtools/samtools)** `1.25` — Manipulação de SAM/BAM/CRAM: ordenar, indexar, filtrar, estatísticas. [artigo, 2021](https://doi.org/10.1093/gigascience/giab008)

## Qualidade, completude e contaminação de montagens

Uma montagem só vale o quanto você consegue demonstrar sobre ela.

- **[QUAST](https://github.com/ablab/quast)** `5.3.0` — Métricas de contiguidade (N50, nº de contigs) e comparação com referência. [artigo, 2013](https://doi.org/10.1093/bioinformatics/btt086)
- **[BUSCO](https://gitlab.com/ezlab/busco)** `6.1.0` (Bioconda) — Completude por genes ortólogos de cópia única (use o lineage fúngico adequado). [artigo, 2021](https://doi.org/10.1093/molbev/msab199)
- **[compleasm](https://github.com/huangnengCSU/compleasm)** `v0.2.10` — Reimplementação mais rápida da lógica do BUSCO. [artigo, 2023](https://doi.org/10.1093/bioinformatics/btad595)
- **[Merqury](https://github.com/marbl/merqury)** `v1.4.1` — Qualidade e completude sem referência, usando k-mers de reads. [artigo, 2020](https://doi.org/10.1186/s13059-020-02134-9)
- **[FCS (FCS-GX)](https://github.com/ncbi/fcs)** `v0.5.5` — Triagem de contaminação estrangeira exigida pelo NCBI antes do depósito de montagens. [artigo, 2024](https://doi.org/10.1186/s13059-024-03198-7)
- **[OMArk](https://github.com/DessimozLab/OMArk)** `v0.6.0` — Avalia a qualidade do proteoma anotado (completude, consistência taxonômica e contaminação). [artigo, 2025](https://doi.org/10.1038/s41587-024-02147-w)
- **[pyani-plus](https://github.com/pyani-plus/pyani-plus)** `v1.0.1` — Identidade nucleotídica média (ANI) entre genomas; sucessor do pyani.
- **[skani](https://github.com/bluenote-1577/skani)** `v0.4.0` — ANI aproximado muito rápido, mesmo com montagens incompletas. [artigo, 2023](https://doi.org/10.1038/s41592-023-02018-3)
- **[Mash](https://github.com/marbl/Mash)** `v2.3` — Distância genômica por MinHash, ótima para triagem e agrupamento inicial. [artigo, 2016](https://doi.org/10.1186/s13059-016-0997-x)

## Anotação estrutural e funcional (eucariotos)

Fungos exigem anotadores eucarióticos, com íntrons e modelos gênicos próprios. Prokka e Bakta são para procariotos.

- **[Funannotate](https://github.com/nextgenusfs/funannotate)** `v1.9.1` — Pipeline completo de anotação de genomas fúngicos (predição, evidências de RNA-seq, funcional). _Sem artigo revisado por pares específico; consulte a página do projeto para a forma de citação recomendada._
- **[BRAKER3](https://github.com/Gaius-Augustus/BRAKER)** `v3.06` — Predição gênica automática com evidência de RNA-seq e proteínas (GeneMark + AUGUSTUS). [artigo, 2024](https://doi.org/10.1101/gr.278090.123)
- **[AUGUSTUS](https://github.com/Gaius-Augustus/Augustus)** `v3.6.0` — Preditor de genes ab initio com modelos treináveis por espécie.
- **[Liftoff](https://github.com/agshumate/Liftoff)** `1.6.3` — Transfere anotação de uma referência para outra montagem da mesma espécie ou espécie próxima. [artigo, 2021](https://doi.org/10.1093/bioinformatics/btaa1016)
- **[AGAT](https://github.com/NBISweden/AGAT)** `v1.7.0` — Validação, correção e conversão de arquivos GFF/GTF. _Sem artigo revisado por pares específico; consulte a página do projeto para a forma de citação recomendada._
- **[eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper)** `v2.1.15` — Anotação funcional (COG, GO, KEGG, Pfam) por ortologia. [artigo, 2021](https://doi.org/10.1093/molbev/msab293)
- **[InterProScan](https://github.com/ebi-pf-team/interproscan)** `5.59_91.0` (Bioconda) — Domínios e famílias proteicas em vários bancos (Pfam, PANTHER etc.). [artigo, 2014](https://doi.org/10.1093/bioinformatics/btu031)
- **[DIAMOND](https://github.com/bbuchfink/diamond)** `v2.2.9` — Alinhador de proteínas tão sensível quanto o BLAST, muito mais rápido. [artigo, 2021](https://doi.org/10.1038/s41592-021-01101-x)
- **[HMMER](https://github.com/EddyRivasLab/hmmer)** `3.4` — Buscas por perfis HMM; base do Pfam e de dezenas de anotadores. [artigo, 2011](https://doi.org/10.1371/journal.pcbi.1002195)
- **[RepeatModeler2](https://github.com/Dfam-consortium/RepeatModeler)** `2.0.9` — Descoberta de novo de famílias de elementos transponíveis. [artigo, 2020](https://doi.org/10.1073/pnas.1921046117)
- **[RepeatMasker](https://github.com/Dfam-consortium/RepeatMasker)** `v4.2.6` — Mascaramento de repetições e TEs antes da predição gênica.
- **[EarlGrey](https://github.com/TobyBaril/EarlGrey)** `v7.5.0` — Pipeline automatizado de anotação de elementos transponíveis. [artigo, 2024](https://doi.org/10.1093/molbev/msae068)
- **[tRNAscan-SE](https://github.com/UCSC-LoweLab/tRNAscan-SE)** `v2.0.13` — Detecção e classificação de genes de tRNA. [artigo, 2021](https://doi.org/10.1093/nar/gkab688)
- **[Infernal](https://github.com/EddyRivasLab/infernal)** `1.1.5` — Busca de RNAs não codificantes por modelos de covariância (Rfam). [artigo, 2013](https://doi.org/10.1093/bioinformatics/btt509)
- **[antiSMASH](https://github.com/antismash/antismash)** `8-0-4` — Detecção de clusters de metabólitos secundários, inclusive em fungos. [artigo, 2025](https://doi.org/10.1093/nar/gkaf334)
- **[dbCAN3 (run_dbcan)](https://github.com/bcb-unl/run_dbcan)** `v5.2.9` — Anotação de enzimas ativas em carboidratos (CAZymes). [artigo, 2023](https://doi.org/10.1093/nar/gkad328)

## Predição de propriedades de proteínas (secretoma, adesinas, transportadores)

Ferramentas web ou de licença acadêmica; úteis para virulência e superfície celular. Verifique sempre os termos de uso.

- **[SignalP 6.0](https://services.healthtech.dtu.dk/services/SignalP-6.0/)** — Predição dos cinco tipos de peptídeo-sinal. [artigo, 2022](https://doi.org/10.1038/s41587-021-01156-3)
- **[DeepTMHMM](https://dtu.biolib.com/DeepTMHMM)** — Topologia de proteínas transmembrana (alfa-hélice e beta-barril). [preprint, 2022](https://doi.org/10.1101/2022.04.08.487609)
- **[NetGPI](https://services.healthtech.dtu.dk/services/NetGPI-1.1/)** — Predição de proteínas ancoradas por GPI, importantes em adesinas de parede celular. [artigo, 2021](https://doi.org/10.1016/j.crbiot.2021.01.001)

## Genômica comparativa, sintenia e pangenoma

Do genoma de referência ao pangenoma: ortologia, sintenia, variação estrutural e associação genótipo-fenótipo.

- **[OrthoFinder](https://github.com/davidemms/OrthoFinder)** `v3.0.1b1` — Inferência de ortogrupos e árvores de genes/espécies; base para matriz presença/ausência. [artigo, 2019](https://doi.org/10.1186/s13059-019-1832-y)
- **[GENESPACE](https://github.com/jtlovell/GENESPACE)** `v1.2.3` — Sintenia e riparian plots entre muitos genomas, integrado ao OrthoFinder. [artigo, 2022](https://doi.org/10.7554/elife.78526)
- **[CAFE 5](https://github.com/hahnlab/CAFE5)** `v5.1b` — Expansão e contração de famílias gênicas ao longo de uma filogenia. [artigo, 2021](https://doi.org/10.1093/bioinformatics/btaa1022)
- **[ntSynt](https://github.com/bcgsc/ntSynt)** `v1.0.9` — Blocos de sintenia entre vários genomas sem alinhamento, por grafo de minimizers. [artigo, 2025](https://doi.org/10.1186/s12915-025-02455-w)
- **[MCScanX](https://github.com/wyp1125/MCScanX)** `v1.0.0` — Detecção de colinearidade e sintenia gênica. [artigo, 2012](https://doi.org/10.1093/nar/gkr1293)
- **[SyRI](https://github.com/schneebergerlab/syri)** `v1.8.2` — Rearranjos e diferenças locais entre dois genomas completos. [artigo, 2019](https://doi.org/10.1186/s13059-019-1911-0)
- **[MUMmer4](https://github.com/mummer4/mummer)** `v4.0.1` — Alinhamento rápido de genomas inteiros e dot plots. [artigo, 2018](https://doi.org/10.1371/journal.pcbi.1005944)
- **[Minigraph-Cactus](https://github.com/ComparativeGenomicsToolkit/cactus)** `v4.0.0` — Constrói grafos de pangenoma a partir de montagens, com alinhamento genômico completo. [artigo, 2024](https://doi.org/10.1038/s41587-023-01793-w)
- **[PGGB](https://github.com/pangenome/pggb)** `v0.7.4` — Grafos de pangenoma sem referência a partir de montagens. [artigo, 2024](https://doi.org/10.1038/s41592-024-02430-3)
- **[minigraph](https://github.com/lh3/minigraph)** `v0.21` — Grafos de pangenoma centrados em variação estrutural. [artigo, 2020](https://doi.org/10.1186/s13059-020-02168-z)
- **[vg](https://github.com/vgteam/vg)** `v1.79.0` — Ferramentas para grafos de variação: mapeamento, genotipagem e chamada de variantes. [artigo, 2018](https://doi.org/10.1038/nbt.4227)
- **[nf-core/pangenome](https://github.com/nf-core/pangenome)** `1.1.3` — Workflow Nextflow para construção de grafos de pangenoma.
- **[Scoary2](https://github.com/MrTomRod/scoary-2)** `v0.0.17` — Associa traços (fenótipos ou outras ômicas) à presença/ausência de genes no pangenoma. [artigo, 2024](https://doi.org/10.1186/s13059-024-03233-7)
- **[pyseer](https://github.com/mgalardini/pyseer)** `1.4.2` — Estudos de associação no pangenoma (k-mers, genes, SNPs), com correção de estrutura populacional. [artigo, 2018](https://doi.org/10.1093/bioinformatics/bty539)
- **[treeWAS](https://github.com/caitiecollins/treeWAS)** `v1.1` — GWAS que usa a filogenia para controlar a estrutura clonal. [artigo, 2018](https://doi.org/10.1371/journal.pcbi.1005958)
- **[phytools](https://github.com/liamrevell/phytools)** — Métodos filogenéticos comparativos em R, incluindo o teste de Pagel de evolução correlacionada. [artigo, 2012](https://doi.org/10.1111/j.2041-210x.2011.00169.x)

## Variantes, SNPs e variação estrutural

Em fungos haploides, cuidado com a ploidia nos parâmetros dos chamadores. Compare pipelines antes de fixar um.

- **[MycoSNP](https://github.com/CDCgov/mycosnp-nf)** `v1.6.3` — Workflow Nextflow do CDC para SNPs em fungos (preparo da referência, QC, alinhamento, chamada e filtros), usado na vigilância de *C. auris*. [artigo, 2022](https://doi.org/10.1007/978-1-0716-2417-3_17)
- **[Snippy](https://github.com/tseemann/snippy)** `v4.6.0` — Chamada rápida de SNPs e indels em haploides. _Pensado para bactérias; em fungos haploides compare com o MycoSNP._
- **[snp-dists](https://github.com/tseemann/snp-dists)** `v1.2.0` — Matriz de distâncias de SNPs a partir de um alinhamento.
- **[SNP-sites](https://github.com/sanger-pathogens/snp-sites)** `v2.5.1` — Extrai sítios variáveis de alinhamentos multi-FASTA. [artigo, 2016](https://doi.org/10.1099/mgen.0.000056)
- **[GATK](https://github.com/broadinstitute/gatk)** `4.7.0.0` — Padrão da indústria para chamada de variantes; base de vários pipelines de fungos. [artigo, 2010](https://doi.org/10.1101/gr.107524.110)
- **[bcftools](https://github.com/samtools/bcftools)** `1.25` — Chamada, filtragem e manipulação de VCF/BCF. [artigo, 2021](https://doi.org/10.1093/gigascience/giab008)
- **[FreeBayes](https://github.com/freebayes/freebayes)** `v1.3.10` — Chamador bayesiano baseado em haplótipos.
- **[DeepVariant](https://github.com/google/deepvariant)** `v1.10.0` — Chamada de SNPs e indels por aprendizado profundo. [artigo, 2018](https://doi.org/10.1038/nbt.4235)
- **[Clair3](https://github.com/HKU-BAL/Clair3)** `v2.0.6` — Chamada de variantes em long reads (Nanopore/PacBio). [artigo, 2022](https://doi.org/10.1038/s43588-022-00387-x)
- **[Sniffles2](https://github.com/fritzsedlazeck/Sniffles)** `v2.8.1` — Variação estrutural a partir de long reads. [artigo, 2024](https://doi.org/10.1038/s41587-023-02024-y)
- **[cuteSV](https://github.com/tjiangHIT/cuteSV)** `v2.1.4` — Variação estrutural em long reads, com boa sensibilidade em baixa cobertura. [artigo, 2020](https://doi.org/10.1186/s13059-020-02107-y)
- **[Delly](https://github.com/dellytools/delly)** `v2.8.5` — Variação estrutural por pares de reads e reads divididos. [artigo, 2012](https://doi.org/10.1093/bioinformatics/bts378)
- **[SnpEff](https://github.com/pcingola/SnpEff)** `v5.4c` — Anota o efeito de variantes (missense, stop etc.); aceita bancos de genomas fúngicos próprios. [artigo, 2012](https://doi.org/10.4161/fly.19695)
- **[Ensembl VEP](https://github.com/Ensembl/ensembl-vep)** `116.3` (Bioconda) — Efeito de variantes em transcritos, proteínas e regiões regulatórias. [artigo, 2016](https://doi.org/10.1186/s13059-016-0974-4)
- **[mosdepth](https://github.com/brentp/mosdepth)** `v0.3.15` — Cobertura por posição, janela ou região, muito rápido. [artigo, 2018](https://doi.org/10.1093/bioinformatics/btx699)
- **[Control-FREEC](https://github.com/BoevaLab/FREEC)** `v11.6b` — Número de cópias e aneuploidias a partir de profundidade de leitura. [artigo, 2012](https://doi.org/10.1093/bioinformatics/btr670)
- **[CNVpytor](https://github.com/abyzovlab/CNVpytor)** `v1.3.2` — Variação de número de cópias por profundidade de leitura e desequilíbrio alélico. [artigo, 2021](https://doi.org/10.1093/gigascience/giab074)
- **[Karyon](https://github.com/Gabaldonlab/karyon)** `v1.2` — Diagnóstico de heterozigose, poliploidia e aneuploidia em montagens e reads. [artigo, 2022](https://doi.org/10.1093/gigascience/giac088)
- **[pixy](https://github.com/ksamuk/pixy)** `2.2.6` — Estimativas corretas de π e dxy considerando sítios invariantes. [artigo, 2021](https://doi.org/10.1111/1755-0998.13326)
- **[scikit-allel](https://github.com/cggh/scikit-allel)** `v1.3.13` — Genética de populações em Python: frequências, PCA, estatísticas de seleção.
- **[vcf2phylip](https://github.com/edgardomortiz/vcf2phylip)** `v2.8` — Converte VCF em alinhamentos PHYLIP/FASTA/NEXUS para filogenia.

## Alinhamento múltiplo e filogenia

- **[MAFFT](https://gitlab.com/sysimm/mafft)** `7.525` (Bioconda) — Alinhamento múltiplo rápido e preciso. [artigo, 2013](https://doi.org/10.1093/molbev/mst010)
- **[trimAl](https://github.com/inab/trimal)** `v1.5.1` — Remove regiões mal alinhadas antes da inferência filogenética. [artigo, 2009](https://doi.org/10.1093/bioinformatics/btp348)
- **[ClipKIT](https://github.com/JLSteenwyk/ClipKIT)** `v2.17.0` — Trimagem que preserva sítios parcimônia-informativos. [artigo, 2020](https://doi.org/10.1371/journal.pbio.3001007)
- **[IQ-TREE 2](https://github.com/iqtree/iqtree2)** `v2.4.0` — Máxima verossimilhança com seleção automática de modelo (ModelFinder) e suporte ultrarrápido. [artigo, 2020](https://doi.org/10.1093/molbev/msaa015)
- **[RAxML-NG](https://github.com/amkozlov/raxml-ng)** `2.0.4` — Máxima verossimilhança escalável. [artigo, 2019](https://doi.org/10.1093/bioinformatics/btz305)
- **[ASTRAL](https://github.com/smirarab/ASTRAL)** `v5.7.1` — Árvore de espécies a partir de árvores de genes (coalescente). [artigo, 2018](https://doi.org/10.1186/s12859-018-2129-y)
- **[TreeTime](https://github.com/neherlab/treetime)** `v0.12.1` — Datação e reconstrução de estados ancestrais por máxima verossimilhança. [artigo, 2018](https://doi.org/10.1093/ve/vex042)
- **[BEAST 2](https://github.com/CompEvol/beast2)** `v2.7.8` — Filodinâmica bayesiana e datação molecular. [artigo, 2019](https://doi.org/10.1371/journal.pcbi.1006650)
- **[Nextstrain Augur](https://github.com/nextstrain/augur)** `34.3.0` — Pipeline de filogenética aplicada à vigilância, com visualização no Auspice. [artigo, 2018](https://doi.org/10.1093/bioinformatics/bty407)
- **[ggtree](https://github.com/YuLab-SMU/ggtree)** `4.0.5` (Bioconda) — Visualização e anotação de árvores em R/ggplot2. [artigo, 2017](https://doi.org/10.1111/2041-210x.12628)
- **[iTOL](https://itol.embl.de/)** — Visualização interativa de árvores na web, com anotações em camadas. [artigo, 2024](https://doi.org/10.1093/nar/gkae268)
- **[ComplexHeatmap](https://github.com/jokergoo/ComplexHeatmap)** `2.26.1` (Bioconda) — Mapas de calor complexos em R, bom para matrizes de genes × isolados com árvore ao lado. [artigo, 2016](https://doi.org/10.1093/bioinformatics/btw313)

## Resistência antifúngica e vigilância de fungos

Ferramentas e bancos feitos especificamente para fungos patogênicos.

- **[ChroQueTas](https://github.com/nmquijada/ChroQueTas)** `v1.0.1` — Rastreia mutações de resistência antifúngica em genomas fúngicos usando o FungAMR. _Descrito no artigo do FungAMR._
- **[FungAMR](https://card.mcmaster.ca/fungamrhome)** `v1.0.0` — Banco curado de mutações de resistência antifúngica, com nível de evidência por mutação; também consultável no CARD. [código](https://github.com/Landrylab/FungAMR) · [artigo, 2025](https://doi.org/10.1038/s41564-025-02084-7)
- **[FUNGAR](https://github.com/resgen-br/fungar)** `v2.0.3` — Pipeline brasileiro que detecta substituições de resistência a partir de reads, usando DIAMOND e FungAMR. _Preprint (arXiv); confira se já foi publicado._
- **[TheiaEuk (Public Health Bioinformatics)](https://github.com/theiagen/public_health_bioinformatics)** `v5.0.0` — Workflows WDL para vigilância, incluindo o TheiaEuk, com tipagem de clado de *C. auris* e genes de resistência. [artigo, 2023](https://doi.org/10.3389/fpubh.2023.1198213)
- **[ClaID](https://doi.org/10.1128/spectrum.00634-22)** — Método de tipagem rápida de clado de *C. auris* por junções de DNA clado-específicas. [artigo, 2022](https://doi.org/10.1128/spectrum.00634-22)
- **[CDC FungiNet](https://www.cdc.gov/fungal/data-research/)** — Rede global de genômica de patógenos fúngicos para vigilância; reúne ferramentas e dados.

## Expressão gênica: RNA-seq e RT-qPCR

- **[nf-core/rnaseq](https://github.com/nf-core/rnaseq)** `3.28.0` — Workflow de RNA-seq padronizado, do FASTQ às contagens e ao relatório.
- **[STAR](https://github.com/alexdobin/STAR)** `2.7.11b` — Alinhador de RNA-seq com suporte a junções de splicing. [artigo, 2013](https://doi.org/10.1093/bioinformatics/bts635)
- **[HISAT2](https://github.com/DaehwanKimLab/hisat2)** `v2.2.3` — Alinhador de RNA-seq leve em memória. [artigo, 2019](https://doi.org/10.1038/s41587-019-0201-4)
- **[Salmon](https://github.com/COMBINE-lab/salmon)** `v2.14.0` — Quantificação rápida de transcritos por pseudoalinhamento. [artigo, 2017](https://doi.org/10.1038/nmeth.4197)
- **[kallisto](https://github.com/pachterlab/kallisto)** `v0.52.0` — Quantificação de transcritos por pseudoalinhamento. [artigo, 2016](https://doi.org/10.1038/nbt.3519)
- **[featureCounts (Subread)](https://github.com/ShiLab-Bioinformatics/subread)** `2.1.1` (Bioconda) — Contagem de reads por gene a partir de BAM. [artigo, 2014](https://doi.org/10.1093/bioinformatics/btt656)
- **[StringTie](https://github.com/gpertea/stringtie)** `v3.0.3` — Montagem e quantificação de transcritos. [artigo, 2015](https://doi.org/10.1038/nbt.3122)
- **[DESeq2](https://github.com/thelovelab/DESeq2)** `1.50.2` (Bioconda) — Expressão diferencial com modelo binomial negativo. [artigo, 2014](https://doi.org/10.1186/s13059-014-0550-8)
- **[edgeR](https://bioconductor.org/packages/edgeR/)** `4.10.7` (Bioconda) — Expressão diferencial; bom com poucas réplicas. [artigo, 2010](https://doi.org/10.1093/bioinformatics/btp616)
- **[limma](https://bioconductor.org/packages/limma/)** `3.68.5` (Bioconda) — Modelos lineares para expressão (microarray e RNA-seq com voom). [artigo, 2015](https://doi.org/10.1093/nar/gkv007)
- **[clusterProfiler](https://github.com/YuLab-SMU/clusterProfiler)** `4.18.4` (Bioconda) — Enriquecimento funcional (GO, KEGG) com suporte a organismos não modelo. [artigo, 2021](https://doi.org/10.1016/j.xinn.2021.100141)
- **[fgsea](https://github.com/ctlab/fgsea)** `1.36.2` (Bioconda) — GSEA rápido por pré-ranqueamento. [preprint, 2016](https://doi.org/10.1101/060012)
- **[Primer3](https://github.com/primer3-org/primer3)** `v2.6.1` — Desenho de primers e sondas para PCR/qPCR. [artigo, 2012](https://doi.org/10.1093/nar/gks596)
- **[Primer-BLAST](https://www.ncbi.nlm.nih.gov/tools/primer-blast/)** — Desenho de primers com checagem de especificidade contra bancos do NCBI. [artigo, 2012](https://doi.org/10.1186/1471-2105-13-134)
- **[pcr (pacote R)](https://github.com/MahShaaban/pcr)** `V1.2.1` — Análise de qPCR (ΔΔCt, curva-padrão) e testes estatísticos em R. [artigo, 2018](https://doi.org/10.7717/peerj.4473)
- **MIQE (diretriz)** — Informações mínimas para publicar experimentos de qPCR; checklist obrigatório de relatório. [artigo, 2009](https://doi.org/10.1373/clinchem.2008.112797)
- **Método 2^-ΔΔCt** — Referência clássica da quantificação relativa por qPCR. [artigo, 2001](https://doi.org/10.1006/meth.2001.1262)
- **geNorm** — Seleção de genes de referência por média geométrica. [artigo, 2002](https://doi.org/10.1186/gb-2002-3-7-research0034)
- **NormFinder** — Estabilidade de genes de referência por modelo de variância. [artigo, 2004](https://doi.org/10.1158/0008-5472.can-04-0496)

## Estrutura de proteínas, transportadores e docking

Para interpretar mutações e bombas de efluxo. Distinga sempre estrutura experimental, modelo predito, docking e ensaio funcional.

- **[AlphaFold 3](https://github.com/google-deepmind/alphafold3)** `v3.0.5` — Predição de estruturas e complexos (proteína, ligante, ácidos nucleicos). Pesos sob termos de uso restritos. [artigo, 2024](https://doi.org/10.1038/s41586-024-07487-w)
- **[ColabFold](https://github.com/sokrypton/ColabFold)** `v1.6.3` — AlphaFold2 acessível, com buscas MSA rápidas via MMseqs2. [artigo, 2022](https://doi.org/10.1038/s41592-022-01488-1)
- **[Boltz](https://github.com/jwohlwend/boltz)** `v2.2.1` — Modelos abertos de predição de estruturas e de afinidade de ligação.
- **[Foldseek](https://github.com/steineggerlab/foldseek)** `11-b853a93` — Busca de similaridade estrutural em escala de bancos inteiros. [artigo, 2024](https://doi.org/10.1038/s41587-023-01773-0)
- **[AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk/)** — Modelos pré-calculados do AlphaFold para milhões de proteínas, incluindo fungos. [artigo, 2024](https://doi.org/10.1093/nar/gkad1011)
- **[RCSB PDB](https://www.rcsb.org/)** — Estruturas experimentais (raios X, crio-EM, RMN).
- **[AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina)** `v1.2.7` — Docking molecular rápido. [artigo, 2021](https://doi.org/10.1021/acs.jcim.1c00203)
- **[GROMACS](https://github.com/gromacs/gromacs)** `v2026.4` — Dinâmica molecular de alto desempenho. [artigo, 2015](https://doi.org/10.1016/j.softx.2015.06.001)
- **[PyMOL (código aberto)](https://github.com/schrodinger/pymol-open-source)** `v3.1.0` — Visualização e figuras de estruturas.
- **[UCSF ChimeraX](https://www.cgl.ucsf.edu/chimerax/)** — Visualização e análise de estruturas e mapas de crio-EM. [artigo, 2021](https://doi.org/10.1002/pro.3943)
- **[TCDB](https://tcdb.org/)** — Classificação de transportadores (inclui famílias ABC e MFS ligadas ao efluxo de drogas). [artigo, 2021](https://doi.org/10.1093/nar/gkaa1004)

## Workflows, ambientes e reprodutibilidade

- **[Nextflow](https://github.com/nextflow-io/nextflow)** `v26.10.9` — Linguagem e motor de workflows portáteis e escaláveis. [artigo, 2017](https://doi.org/10.1038/nbt.3820)
- **[nf-core](https://github.com/nf-core/tools)** `4.2.2` — Comunidade e ferramentas de workflows Nextflow curados. [artigo, 2020](https://doi.org/10.1038/s41587-020-0439-x)
- **[Snakemake](https://github.com/snakemake/snakemake)** `v9.27.2` — Workflows em Python com regras e dependências por arquivo. [artigo, 2021](https://doi.org/10.12688/f1000research.29032.1)
- **[Bioconda](https://github.com/bioconda/bioconda-recipes)** — Canal do Conda com milhares de pacotes de bioinformática. [artigo, 2018](https://doi.org/10.1038/s41592-018-0046-7)
- **[Mamba](https://github.com/mamba-org/mamba)** `2.10.0` — Resolvedor de pacotes do Conda, muito mais rápido.
- **[Pixi](https://github.com/prefix-dev/pixi)** `v0.87.0` — Gerenciador de ambientes e pacotes com lockfile reprodutível.
- **[Apptainer](https://github.com/apptainer/apptainer)** `v1.6.1` — Contêineres para HPC e servidores compartilhados, sem privilégio de administrador.
- **[BioContainers](https://biocontainers.pro/)** — Contêineres prontos de ferramentas de bioinformática. [artigo, 2017](https://doi.org/10.1093/bioinformatics/btx192)
- **[Quarto](https://github.com/quarto-dev/quarto-cli)** `v1.12.4` — Relatórios, artigos e sites reprodutíveis com R, Python e Julia.
- **[WeasyPrint](https://github.com/Kozea/WeasyPrint)** `v70.0` — Converte HTML/CSS em PDF; útil para relatórios gerados por pipeline.
- **[DVC](https://github.com/iterative/dvc)** `3.67.1` — Versionamento de dados e experimentos junto ao Git.
- **[Galaxy](https://usegalaxy.org/)** — Plataforma web para análises sem linha de comando. [artigo, 2024](https://doi.org/10.1093/nar/gkae410)

## Genômica de consumo (Raw Data), ancestralidade e farmacogenética

Arrays de genotipagem (23andMe, AncestryDNA, MyHeritage e similares) geram arquivos com centenas de milhares de SNPs. Aqui as ferramentas para tratar esses dados, com atenção a LGPD e ao caráter informativo (não clínico) dos resultados.

- **[PLINK 2](https://github.com/chrchang/plink-ng)** `2.0.0b1.post4` (Bioconda) — Manipulação, controle de qualidade e análise de genótipos em larga escala. [artigo, 2015](https://doi.org/10.1186/s13742-015-0047-8)
- **[CrossMap](https://github.com/liguowang/CrossMap)** `v0.7.4` — Conversão de coordenadas entre versões do genoma (ex.: hg19 → hg38). [artigo, 2014](https://doi.org/10.1093/bioinformatics/btt730)
- **[Beagle](https://faculty.washington.edu/browning/beagle/beagle.html)** `5.5_27Feb25.75f` (Bioconda) — Faseamento e imputação de genótipos. [artigo, 2016](https://doi.org/10.1016/j.ajhg.2015.11.020)
- **[GLIMPSE](https://github.com/odelaneau/GLIMPSE)** `v2.1.0` — Imputação e faseamento, inclusive para dados de baixa cobertura. [artigo, 2023](https://doi.org/10.1038/s41588-023-01438-3)
- **[Minimac4](https://github.com/statgen/Minimac4)** `v4.1.7` — Imputação de genótipos, usada pelo Michigan Imputation Server.
- **[Michigan Imputation Server](https://imputationserver.sph.umich.edu/)** — Imputação gratuita na web contra painéis de referência (confira os termos para dados de terceiros). [artigo, 2016](https://doi.org/10.1038/ng.3656)
- **[ADMIXTURE](https://dalexander.github.io/admixture/)** `1.3.0` (Bioconda) — Estimativa de proporções de ancestralidade por máxima verossimilhança. [artigo, 2009](https://doi.org/10.1101/gr.094052.109)
- **[EIGENSOFT (smartpca)](https://github.com/DReichLab/EIG)** `v9.0.0` — PCA para estrutura populacional. [artigo, 2006](https://doi.org/10.1371/journal.pgen.0020190)
- **[RFMix](https://github.com/slowkoni/rfmix)** — Ancestralidade local ao longo do genoma. [artigo, 2013](https://doi.org/10.1016/j.ajhg.2013.06.020)
- **[Gnomix](https://github.com/AI-sandbox/gnomix)** — Inferência de ancestralidade local rápida e precisa, baseada em aprendizado de máquina.
- **[Yleaf](https://github.com/genid/Yleaf)** `v4.1.9` — Haplogrupo do cromossomo Y a partir de dados de sequenciamento. [artigo, 2018](https://doi.org/10.1093/molbev/msy080)
- **[HaploGrep 3](https://github.com/genepi/haplogrep3)** `v3.3.2` — Classificação de haplogrupos mitocondriais. [artigo, 2023](https://doi.org/10.1093/nar/gkad284)
- **[PharmCAT](https://github.com/PharmGKB/PharmCAT)** `v3.5.1` — Extrai genótipos farmacogenéticos de VCF e gera anotação de acordo com diretrizes (CPIC). [artigo, 2020](https://doi.org/10.1002/cpt.1568)
- **[CPIC](https://cpicpgx.org/)** — Diretrizes clínicas de implementação em farmacogenética.
- **[PharmGKB](https://www.pharmgkb.org/)** — Base de conhecimento de farmacogenômica.
- **[ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/)** — Relatos de significado clínico de variantes. Consulta informativa, não diagnóstica. [artigo, 2020](https://doi.org/10.1093/nar/gkz972)
- **[gnomAD](https://gnomad.broadinstitute.org/)** — Frequências alélicas em populações; lembre que a representação de latino-americanos é limitada. [artigo, 2020](https://doi.org/10.1038/s41586-020-2308-7)
- **[PGS Catalog / pgsc_calc](https://www.pgscatalog.org/)** `v2.3.0` — Catálogo de escores poligênicos e workflow para calculá-los. [código](https://github.com/PGScatalog/pgsc_calc) · [artigo, 2021](https://doi.org/10.1038/s41588-021-00783-5)

## Outras áreas úteis: metagenômica, bactérias e célula única

Fora do foco fúngico, mas frequentemente necessárias em um laboratório de genômica.

- **[nf-core/mag](https://github.com/nf-core/mag)** `5.5.0` — Montagem e binning de metagenomas.
- **[MEGAHIT](https://github.com/voutcn/megahit)** `v1.2.9` — Montador de metagenomas eficiente em memória. [artigo, 2015](https://doi.org/10.1093/bioinformatics/btv033)
- **[MetaPhlAn](https://github.com/biobakery/MetaPhlAn)** `4.3` — Perfil taxonômico de metagenomas por genes marcadores.
- **[Bakta](https://github.com/oschwengers/bakta)** `v1.12.2` — Anotação padronizada de genomas bacterianos. [artigo, 2021](https://doi.org/10.1099/mgen.0.000685) · _Somente procariotos; não use em fungos._
- **[AMRFinderPlus](https://github.com/ncbi/amr)** `v4.2.22` — Genes de resistência, estresse e virulência em bactérias. [artigo, 2021](https://doi.org/10.1038/s41598-021-91456-0)
- **[Bactopia](https://github.com/bactopia/bactopia)** `v4.1.0` — Pipeline Nextflow completo para genomas bacterianos.
- **[mlst](https://github.com/tseemann/mlst)** `v2.35.0` — Tipagem MLST a partir de montagens bacterianas.
- **[Scanpy](https://github.com/scverse/scanpy)** `1.13.1` — Análise de RNA-seq de célula única em Python. [artigo, 2018](https://doi.org/10.1186/s13059-017-1382-0)
- **[Seurat](https://github.com/satijalab/seurat)** `v6.0.1` — Análise e integração de célula única em R. [artigo, 2024](https://doi.org/10.1038/s41587-023-01767-y)
- **[scvi-tools](https://github.com/scverse/scvi-tools)** `1.5.3` — Modelos probabilísticos profundos para dados de célula única. [artigo, 2022](https://doi.org/10.1038/s41587-021-01206-w)

## Bancos de dados e recursos fúngicos

- **[FungiDB](https://fungidb.org/)** — Genomas, anotações e dados ômicos de fungos e oomicetos. [artigo, 2018](https://doi.org/10.3390/jof4010039)
- **[Candida Genome Database (CGD)](https://www.candidagenome.org/)** — Curadoria de genes e fenótipos de espécies de *Candida*. [artigo, 2017](https://doi.org/10.1093/nar/gkw924)
- **[JGI MycoCosm](https://mycocosm.jgi.doe.gov/)** — Portal de genômica fúngica do JGI, com milhares de genomas anotados. [artigo, 2014](https://doi.org/10.1093/nar/gkt1183)
- **[PHI-base](https://www.phi-base.org/)** — Genes de patógenos e fenótipos de virulência verificados experimentalmente. [artigo, 2022](https://doi.org/10.1093/nar/gkab1037)
- **[NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/)** — Download de genomas, anotações e metadados por táxon, com linha de comando. [artigo, 2024](https://doi.org/10.1038/s41597-024-03571-y)
- **[UNITE](https://unite.ut.ee/)** — Referência de regiões ITS para identificação molecular de fungos. [artigo, 2024](https://doi.org/10.1093/nar/gkad1039)
- **[MycoBank](https://www.mycobank.org/)** — Registro de nomes e nomenclatura de fungos.
- **[CARD](https://card.mcmaster.ca/)** — Banco de resistência antimicrobiana que hospeda o FungAMR.

## Escrita científica, revisão de literatura e referências

- **[Zotero](https://github.com/zotero/zotero)** `10.0.10` — Gerenciador de referências gratuito e de código aberto.
- **[Better BibTeX para Zotero](https://github.com/retorquere/zotero-better-bibtex)** `v9.0.81` — Chaves de citação estáveis e exportação BibTeX para fluxos com Quarto e LaTeX.
- **[Pandoc](https://github.com/jgm/pandoc)** `3.15` — Conversão entre Markdown, DOCX, PDF e LaTeX, com citeproc.
- **[Crossref REST API](https://api.crossref.org/)** — Conferir DOI, título, ano e periódico de uma referência antes de citá-la.
- **[Retraction Watch Database](https://retractiondatabase.org/)** — Verifica se um artigo foi retratado.
- **PRISMA 2020 (diretriz)** — Relato de revisões sistemáticas. [artigo, 2021](https://doi.org/10.1136/bmj.n71)
- **SANRA (escala)** — Escala de qualidade para revisões narrativas. [artigo, 2019](https://doi.org/10.1186/s41073-019-0064-8)

## Brasil: dados, regulação e comunidade

Informações regulatórias mudam; confirme sempre na fonte oficial antes de decidir qualquer coisa.

- **[SisGen](https://sisgen.gov.br/)** — Cadastro obrigatório de acesso a patrimônio genético brasileiro (inclui microrganismos de ocorrência nacional) para pesquisa e desenvolvimento tecnológico, conforme a Lei 13.123/2015.
- **[Lei 15.070/2024 (Lei dos Bioinsumos)](https://www.planalto.gov.br/ccivil_03/_ato2023-2026/2024/Lei/L15070.htm)** — Marco legal de produção, registro e comercialização de bioinsumos; a regulamentação infralegal está a cargo do MAPA.
- **[ABraOM](https://abraom.ib.usp.br/)** — Arquivo Brasileiro Online de Mutações: variantes de 1.171 idosos de São Paulo (WGS) e 609 (exoma). Referência essencial de frequências para populações miscigenadas brasileiras. [artigo, 2022](https://doi.org/10.1038/s41467-022-28648-3)
- **[Comunidad de Desarrolladores de Software en Bioinformática](https://comunidadbioinfo.github.io/)** — Comunidade latino-americana de bioinformática (espanhol).

## Leituras-chave sobre *C. auris* e genômica fúngica

Referências verificadas no Crossref. Esta não é uma revisão de literatura: é um ponto de partida.

- Lockhart et al. (2017). Simultaneous Emergence of Multidrug-Resistant Candida auris on 3 Continents Confirmed by Whole-Genome Sequencing and Epidemiological Analyses. *Clinical Infectious Diseases*. [doi:10.1093/cid/ciw691](https://doi.org/10.1093/cid/ciw691)
- Muñoz et al. (2018). Genomic insights into multidrug-resistance, mating and virulence in Candida auris and related emerging species. *Nature Communications*. [doi:10.1038/s41467-018-07779-6](https://doi.org/10.1038/s41467-018-07779-6)
- Chow et al. (2020). Tracing the Evolutionary History and Global Expansion of Candida auris Using Population Genomic Analyses. *mBio*. [doi:10.1128/mbio.03364-19](https://doi.org/10.1128/mbio.03364-19)
- Muñoz et al. (2021). Clade-specific chromosomal rearrangements and loss of subtelomeric adhesins in Candida auris. *Genetics*. [doi:10.1093/genetics/iyab029](https://doi.org/10.1093/genetics/iyab029)
- Li et al. (2023). Comparing genomic variant identification protocols for Candida auris. *Microbial Genomics*. [doi:10.1099/mgen.0.000979](https://doi.org/10.1099/mgen.0.000979)
- Liu et al. (2024). Phylogenomic analysis of the Candida auris- Candida haemuli clade and related taxa in the Metschnikowiaceae, and proposal of thirteen new genera, fifty-five new combinations and nine new species. *Persoonia - Molecular Phylogeny and Evolution of Fungi*. [doi:10.3767/persoonia.2024.52.02](https://doi.org/10.3767/persoonia.2024.52.02)
- Fisher et al. (2023). The WHO fungal priority pathogens list as a game-changer. *Nature Reviews Microbiology*. [doi:10.1038/s41579-023-00861-x](https://doi.org/10.1038/s41579-023-00861-x)
- Parnell et al. (2026). Updated Genomic Epidemiologic Description of Candida (Candidozyma) auris, United States. *Emerging Infectious Diseases*. [doi:10.3201/eid3205.250760](https://doi.org/10.3201/eid3205.250760)

## Contribuindo e licença

Sugestões são bem-vindas. Leia o [guia de contribuição](CONTRIBUTING.md): toda ferramenta nova precisa de repositório ou site verificável, e todo artigo citado precisa ter DOI conferido.

Dedicado ao domínio público sob [CC0 1.0](LICENSE).
