#!/usr/bin/env python3
"""Resolve versões e DOIs de data/ferramentas.yml e grava data/resolvido.json.

- Versão: última tag estável do repositório GitHub (git ls-remote); se não houver,
  versão do pacote no Bioconda; se não houver, no PyPI.
- Artigo: busca no Crossref por título + sobrenome do 1º autor + ano (±1) e só aceita
  o resultado se o título for praticamente idêntico. Casos duvidosos ficam como "revisar".

Uso:  python3 scripts/atualizar_dados.py [--so-versoes | --so-dois]
Requer: Python 3.9+, PyYAML e acesso à internet (git, Crossref, conda.anaconda.org, PyPI).
"""
import argparse
import concurrent.futures as cf
import datetime as dt
import difflib
import json
import re
import subprocess
import sys
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import yaml

RAIZ = Path(__file__).resolve().parent.parent
ENTRADA = RAIZ / "data" / "ferramentas.yml"
SAIDA = RAIZ / "data" / "resolvido.json"
UA = "awesome-genomica-fungica/0.1 (lista curada; verificacao de metadados)"
PRE = re.compile(r"(rc|alpha|beta|dev|pre|nightly|test|snapshot|preview|edge)", re.I)


def norm(s: str) -> str:
    s = unicodedata.normalize("NFKD", s or "").encode("ascii", "ignore").decode()
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def http_json(url: str, timeout: int = 40, tentativas: int = 5):
    """GET JSON com espera crescente em 429/5xx (o Crossref limita requisições)."""
    for i in range(tentativas):
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and i < tentativas - 1:
                time.sleep(min(60, 5 * 2 ** i))
                continue
            raise
        except (urllib.error.URLError, TimeoutError):
            if i < tentativas - 1:
                time.sleep(5 * (i + 1))
                continue
            raise


# ---------------------------------------------------------------- versões
def numeros(tag: str):
    m = re.search(r"\d+(?:\.\d+)*", tag)
    return tuple(int(x) for x in m.group(0).split(".")) if m else None


def melhor_tag(tags, regex=None):
    cand = []
    for t in tags:
        if regex and not re.search(regex, t):
            continue
        if PRE.search(t):
            continue
        n = numeros(t)
        if n:
            cand.append((n, t))
    return max(cand)[1] if cand else None


def versao_github(repo: str, regex=None):
    p = subprocess.run(
        ["git", "ls-remote", "--tags", "--refs", f"https://github.com/{repo}"],
        capture_output=True, text=True, timeout=90,
        env={"GIT_TERMINAL_PROMPT": "0", "PATH": "/usr/bin:/bin:/usr/local/bin"},
    )
    if p.returncode != 0:
        return {"existe": False, "erro": p.stderr.strip()[-200:]}
    tags = [l.split("refs/tags/")[1] for l in p.stdout.splitlines() if "refs/tags/" in l]
    return {"existe": True, "tag": melhor_tag(tags, regex), "n_tags": len(tags)}


_conda = {}


def carrega_conda():
    for canal in ("linux-64", "noarch"):
        d = http_json(f"https://conda.anaconda.org/bioconda/{canal}/current_repodata.json", 300)
        for bloco in ("packages", "packages.conda"):
            for pkg in d.get(bloco, {}).values():
                v = pkg["version"]
                n = numeros(v)
                if n and (pkg["name"] not in _conda or n > _conda[pkg["name"]][0]):
                    _conda[pkg["name"]] = (n, v)


def versao_conda(nome: str):
    return _conda.get(nome, (None, None))[1]


def versao_pypi(nome: str):
    try:
        return http_json(f"https://pypi.org/pypi/{nome}/json")["info"]["version"]
    except Exception:
        return None


def resolve_versao(it):
    out = {}
    if it.get("r"):
        g = versao_github(it["r"], it.get("tag"))
        out["repo_existe"] = g["existe"]
        if not g["existe"]:
            out["erro"] = g["erro"]
        elif g["tag"]:
            out["versao"], out["fonte"] = g["tag"], "GitHub (tag)"
    if "versao" not in out and it.get("c"):
        v = versao_conda(it["c"])
        if v:
            out["versao"], out["fonte"] = v, "Bioconda"
    if "versao" not in out and it.get("y"):
        v = versao_pypi(it["y"])
        if v:
            out["versao"], out["fonte"] = v, "PyPI"
    return out


# ---------------------------------------------------------------- DOIs
def ano_de(c):
    imp = (c.get("published-print", {}).get("date-parts") or [[None]])[0][0]
    return imp or (c.get("issued", {}).get("date-parts") or [[None]])[0][0]


def resolve_doi(p: str, doi_fixo: str = None):
    titulo, autor, ano = (p.split("|") + ["", ""])[:3]
    ano = int(ano) if ano.isdigit() else None
    campos = "DOI,title,author,issued,published-print,container-title,type"

    if doi_fixo:  # DOI indicado à mão: só vale se o Crossref confirmar título e autor
        try:
            c = http_json("https://api.crossref.org/works/" + urllib.parse.quote(doi_fixo))["message"]
        except Exception as e:
            return {"status": "erro_rede", "erro": str(e)[:120]}
        t = (c.get("title") or [""])[0]
        sim = difflib.SequenceMatcher(None, norm(titulo), norm(t)).ratio()
        aut = c["author"][0].get("family", "") if c.get("author") else ""
        issued = ano_de(c)
        r = {"doi": c["DOI"], "titulo": t, "autor1": aut, "ano": issued,
             "periodico": (c.get("container-title") or [""])[0], "sim": round(sim, 3), "doi_fixo": True}
        r["status"] = "ok" if (sim >= 0.90 and ((not autor) or norm(autor) in norm(aut))) else "revisar"
        return r

    def busca(com_filtro):
        q = {"query.bibliographic": f"{titulo} {autor}".strip(), "rows": "6", "select": campos}
        if com_filtro and ano:
            q["filter"] = f"from-pub-date:{ano-1},until-pub-date:{ano+1}"
        return http_json("https://api.crossref.org/works?" + urllib.parse.urlencode(q))["message"]["items"]

    try:
        itens = busca(True) or busca(False)
    except Exception as e:
        return {"status": "erro_rede", "erro": str(e)[:120]}
    melhores = []
    for c in itens:
        t = (c.get("title") or [""])[0]
        sim = difflib.SequenceMatcher(None, norm(titulo), norm(t)).ratio()
        aut = ""
        if c.get("author"):
            aut = c["author"][0].get("family", "")
        ok_autor = (not autor) or norm(autor) in norm(aut) or sim >= 0.97
        issued = ano_de(c)
        melhores.append((sim, ok_autor, c.get("type") == "journal-article", c, t, aut, issued))
    melhores.sort(key=lambda x: (round(x[0], 2), x[2]), reverse=True)
    if not melhores:
        return {"status": "sem_resultado"}
    sim, ok_autor, _, c, t, aut, issued = melhores[0]
    r = {"doi": c["DOI"], "titulo": t, "autor1": aut, "ano": issued,
         "periodico": (c.get("container-title") or [""])[0], "sim": round(sim, 3)}
    r["status"] = "ok" if (sim >= 0.90 and ok_autor) else "revisar"
    return r


# ---------------------------------------------------------------- principal
def itens_do_yaml(d):
    for s in d["secoes"]:
        for it in s["itens"]:
            yield f'{s["id"]}:{it["n"]}', it
    for i, it in enumerate(d.get("leituras", {}).get("itens", [])):
        yield f"leituras:{i}", it


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--so-versoes", action="store_true")
    ap.add_argument("--so-dois", action="store_true")
    ap.add_argument("--refazer-por-doi", action="store_true", help="reconfere por DOI os artigos já aceitos (atualiza o ano de impressão)")
    ap.add_argument("--so-pendentes", action="store_true", help="refaz só os artigos que não estão com status ok")
    a = ap.parse_args()
    d = yaml.safe_load(ENTRADA.read_text(encoding="utf-8"))
    itens = list(itens_do_yaml(d))
    antigo = json.loads(SAIDA.read_text()) if SAIDA.exists() else {"itens": {}}
    res = antigo.get("itens", {})
    hoje = dt.date.today().isoformat()

    if not a.so_dois:
        precisa_conda = any(it.get("c") for _, it in itens)
        if precisa_conda:
            print("Carregando índice do Bioconda…", flush=True)
            t0 = time.time()
            carrega_conda()
            print(f"  {len(_conda)} pacotes em {time.time()-t0:.0f}s", flush=True)
        with cf.ThreadPoolExecutor(8) as ex:
            futs = {k: ex.submit(resolve_versao, it) for k, it in itens if it.get("r") or it.get("c") or it.get("y")}
            for i, (k, f) in enumerate(futs.items(), 1):
                for velho in ("versao", "fonte", "repo_existe", "erro"):
                    res.setdefault(k, {}).pop(velho, None)
                res[k].update(f.result())
                res[k]["versao_em"] = hoje
                if i % 20 == 0:
                    print(f"  versões {i}/{len(futs)}", flush=True)
    if not a.so_versoes:
        n_p = sum(1 for k, it in itens if it.get("p") and not (a.so_pendentes and res.get(k, {}).get("artigo", {}).get("status") == "ok" and res[k]["artigo"].get("consulta", it["p"]) == it["p"]))
        feito = 0
        for k, it in itens:
            if it.get("p"):
                ja = res.get(k, {}).get("artigo", {})
                if a.refazer_por_doi and ja.get("status") == "ok":
                    novo = resolve_doi(it["p"], it.get("doi") or ja["doi"])
                    if novo["status"] == "ok":
                        novo["consulta"] = it["p"]
                        res[k]["artigo"] = novo
                    feito += 1
                    time.sleep(0.4)
                    continue
                if a.so_pendentes and res.get(k, {}).get("artigo", {}).get("status") == "ok" \
                        and res[k]["artigo"].get("consulta", it["p"]) == it["p"] \
                        and (not it.get("doi") or res[k]["artigo"]["doi"] == it["doi"]):
                    continue
                res.setdefault(k, {})["artigo"] = resolve_doi(it["p"], it.get("doi"))
                res[k]["artigo"]["consulta"] = it["p"]
                feito += 1
                if feito % 20 == 0:
                    print(f"  artigos {feito}/{n_p}", flush=True)
                time.sleep(0.6)

    SAIDA.write_text(json.dumps({"gerado_em": hoje, "itens": res}, ensure_ascii=False, indent=1), encoding="utf-8")

    # resumo de pendências
    print("\n== Repositórios inexistentes ==")
    for k, v in res.items():
        if v.get("repo_existe") is False:
            print(" ", k, v.get("erro", "")[:100])
    print("\n== Sem versão resolvida (com r/c/y) ==")
    for k, it in itens:
        if (it.get("r") or it.get("c") or it.get("y")) and "versao" not in res.get(k, {}) and res.get(k, {}).get("repo_existe") is not False:
            print(" ", k)
    print("\n== Artigos a revisar ==")
    for k, v in res.items():
        art = v.get("artigo")
        if art and art.get("status") != "ok":
            print(f'  {k}: {art.get("status")} sim={art.get("sim")} -> {art.get("titulo","")[:80]} | {art.get("autor1")} {art.get("ano")} {art.get("doi","")}')
    return 0


if __name__ == "__main__":
    sys.exit(main())
