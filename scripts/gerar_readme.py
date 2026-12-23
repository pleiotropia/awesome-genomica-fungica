#!/usr/bin/env python3
"""Gera README.md a partir de data/ferramentas.yml + data/resolvido.json.

Uso:  python3 scripts/gerar_readme.py
Só entram no README: versões resolvidas e artigos cujo DOI foi conferido (status "ok").
"""
import html
import json
import re
import sys
from pathlib import Path

import yaml

RAIZ = Path(__file__).resolve().parent.parent
d = yaml.safe_load((RAIZ / "data" / "ferramentas.yml").read_text(encoding="utf-8"))
resolvido = json.loads((RAIZ / "data" / "resolvido.json").read_text(encoding="utf-8"))
res, data_ref = resolvido["itens"], resolvido["gerado_em"]

# Fluxo de referência: etapa -> [(texto exibido, seção, nome na lista)]
FLUXO = [
    ("1. Qualidade de reads e k-mers", "qc", ["fastp", "Kraken 2", "Bracken", "Jellyfish", "GenomeScope 2.0", "MultiQC"]),
    ("2. Montagem e controle de qualidade", None, [("montagem", "SPAdes"), ("montagem", "Flye"), ("montagem", "Polypolish"),
                                                   ("qualidade_montagem", "FCS (FCS-GX)"), ("qualidade_montagem", "QUAST"),
                                                   ("qualidade_montagem", "BUSCO"), ("qualidade_montagem", "Merqury"),
                                                   ("qualidade_montagem", "pyani-plus")]),
    ("3. Anotação", "anotacao", ["Funannotate", "Liftoff", "eggNOG-mapper", "InterProScan"]),
    ("4. Genômica comparativa e pangenoma", "comparativa", ["OrthoFinder", "GENESPACE", "CAFE 5", "ntSynt"]),
    ("5. SNPs, clados e filogenia", None, [("variantes", "MycoSNP"), ("variantes", "snp-dists"), ("filogenia", "IQ-TREE 2"),
                                           ("filogenia", "iTOL")]),
    ("6. Resistência antifúngica", None, [("resistencia", "ChroQueTas"), ("resistencia", "FungAMR"), ("variantes", "SnpEff"),
                                          ("variantes", "mosdepth")]),
    ("7. Virulência e proteínas de superfície", None, [("bancos", "PHI-base"), ("proteinas", "SignalP 6.0"),
                                                       ("proteinas", "DeepTMHMM"), ("proteinas", "NetGPI")]),
    ("8. Integração e associação", None, [("filogenia", "ComplexHeatmap"), ("comparativa", "Scoary2"),
                                          ("comparativa", "pyseer"), ("comparativa", "treeWAS")]),
]


def slug(titulo: str) -> str:
    t = titulo.lower().strip()
    t = re.sub(r"[^\w\s-]", "", t)
    return re.sub(r"\s", "-", t)


def ancora(secao_id, nome):
    return f"#{slug(next(s['titulo'] for s in d['secoes'] if s['id'] == secao_id))}"


def limpa_versao(v: str) -> str:
    """'quast_5.3.0' -> '5.3.0'; 'hmmer-3.4' -> '3.4'; 'v2.8.1' fica como está."""
    return re.sub(r"^[A-Za-z][A-Za-z0-9]*[-_](?=v?\d)", "", v)


def linha(secao_id, it, chave):
    r = res.get(chave, {})
    url = it.get("u") or (f"https://github.com/{it['r']}" if it.get("r") else None)
    nome = f"[{it['n']}]({url})" if url else it["n"]
    partes = [f"- **{nome}**"]
    if r.get("versao"):
        origem = {"Bioconda": " (Bioconda)", "PyPI": " (PyPI)"}.get(r.get("fonte"), "")
        partes.append(f"`{limpa_versao(r['versao'])}`{origem}")
    texto = f" {it['d'].rstrip('.')}."
    extras = []
    if it.get("u") and it.get("r"):
        extras.append(f"[código](https://github.com/{it['r']})")
    art = r.get("artigo", {})
    if art.get("status") == "ok":
        rotulo = "artigo" if art.get("periodico") else "preprint"
        extras.append(f"[{rotulo}, {art['ano']}](https://doi.org/{art['doi']})")
    if it.get("nota"):
        extras.append(f"_{it['nota']}_")
    return " ".join(partes) + " —" + texto + ((" " + " · ".join(extras)) if extras else "")


def referencia(art):
    titulo = html.unescape(re.sub(r"<[^>]+>", "", art["titulo"])).replace("\n", " ")
    titulo = re.sub(r"\s+", " ", titulo).strip()
    titulo = re.sub(r"\s+([,.;:])", r"\1", titulo)
    return (f"- {art['autor1']} et al. ({art['ano']}). {titulo}. *{html.unescape(art['periodico'])}*. "
            f"[doi:{art['doi']}](https://doi.org/{art['doi']})")


def main():
    L = []
    w = L.append
    w("# Awesome Genômica Fúngica")
    w("")
    w("> Lista curada, em português, de ferramentas, bancos de dados e leituras para genômica de fungos patogênicos, "
      "com foco em *Candida auris* (*Candidozyma auris*), e de recursos vizinhos que costumam ser necessários: "
      "expressão gênica, genômica de consumo, estrutura de proteínas e reprodutibilidade.")
    w("")
    w(f"Cada ferramenta traz a **última versão estável** (tag do GitHub ou pacote do Bioconda/PyPI) e o **artigo para citar**, "
      f"com DOI conferido no Crossref. Dados verificados em **{data_ref}**; versões mudam, então confira sempre a página do projeto antes de fixar uma "
      f"em um método. Ferramentas sem versão ou artigo listados são sites, bancos de dados ou projetos sem artigo revisado por pares.")
    w("")
    w("Esta lista nasceu de uma triagem da *Awesome Bioinformatics* (domínio público), mas é organizada por **fluxo de trabalho**, não por tipo de arquivo, "
      "e é gerada a partir de um arquivo de dados ([`data/ferramentas.yml`](data/ferramentas.yml)). Para contribuir, veja o [guia](CONTRIBUTING.md).")
    w("")
    w("## Sumário")
    w("")
    w("- [Fluxo de referência](#fluxo-de-referência-genoma-de-um-patógeno-fúngico-haploide)")
    for s in d["secoes"]:
        w(f"- [{s['titulo']}](#{slug(s['titulo'])})")
    w(f"- [{d['leituras']['titulo']}](#{slug(d['leituras']['titulo'])})")
    w("- [Contribuindo e licença](#contribuindo-e-licença)")
    w("")
    w("---")
    w("")
    w("## Fluxo de referência: genoma de um patógeno fúngico haploide")
    w("")
    w("Um roteiro em oito etapas, montado só com ferramentas desta lista. É um ponto de partida: valide cada escolha com os seus dados.")
    w("")
    w("| Etapa | Ferramentas | Onde na lista |")
    w("|---|---|---|")
    nomes = {(s["id"], it["n"]) for s in d["secoes"] for it in s["itens"]}
    titulos = {s["id"]: s["titulo"] for s in d["secoes"]}
    for titulo, sec, itens in FLUXO:
        nomes_ok, secoes = [], []
        for x in itens:
            sid, nome = (sec, x) if isinstance(x, str) else x
            if (sid, nome) not in nomes:
                print(f"AVISO: '{nome}' não existe na seção '{sid}'", file=sys.stderr)
                continue
            nomes_ok.append(nome)
            if sid not in secoes:
                secoes.append(sid)
        onde = "; ".join(f"[{titulos[i].split(' (')[0]}](#{slug(titulos[i])})" for i in secoes)
        w(f"| {titulo} | {', '.join(nomes_ok)} | {onde} |")
    w("")
    w("Dica para fungos haploides: confira a ploidia nos parâmetros de qualquer chamador de variantes e use o *lineage* fúngico nas avaliações de completude.")
    w("")
    for s in d["secoes"]:
        w(f"## {s['titulo']}")
        w("")
        if s.get("intro"):
            w(s["intro"])
            w("")
        for it in s["itens"]:
            w(linha(s["id"], it, f"{s['id']}:{it['n']}"))
        w("")
    lt = d["leituras"]
    w(f"## {lt['titulo']}")
    w("")
    w(lt["intro"])
    w("")
    pend = 0
    for i, it in enumerate(lt["itens"]):
        art = res.get(f"leituras:{i}", {}).get("artigo", {})
        if art.get("status") == "ok":
            w(referencia(art))
        else:
            pend += 1
            print(f"AVISO: leitura {i} sem DOI conferido: {it['p'][:60]}", file=sys.stderr)
    w("")
    w("## Contribuindo e licença")
    w("")
    w("Sugestões são bem-vindas. Leia o [guia de contribuição](CONTRIBUTING.md): toda ferramenta nova precisa de repositório ou site verificável, "
      "e todo artigo citado precisa ter DOI conferido.")
    w("")
    w("Dedicado ao domínio público sob [CC0 1.0](LICENSE).")
    w("")
    (RAIZ / "README.md").write_text("\n".join(L), encoding="utf-8")
    print(f"README.md gerado ({len(L)} linhas); leituras pendentes: {pend}")


if __name__ == "__main__":
    main()
