# Como contribuir

Obrigado por querer melhorar esta lista. O `README.md` é **gerado**: não o edite à mão. Toda mudança é feita em [`data/ferramentas.yml`](data/ferramentas.yml).

## Critérios para entrar na lista

1. **Existe e é verificável.** Repositório público no GitHub (ou site/banco de dados estável).
2. **Tem uso real em genômica de fungos ou em um dos temas da lista** (expressão, genômica de consumo, estrutura de proteínas, reprodutibilidade). Para temas fora do foco fúngico, prefira ferramentas amplamente adotadas.
3. **Está mantida** (atividade recente ou versão estável recente) ou é a referência estabelecida do seu método. Ferramentas abandonadas só entram com um aviso no campo `nota`.
4. **Funciona para o organismo.** Se a ferramenta foi desenhada para bactérias ou humanos, diga isso em `nota`. Exemplo: Prokka e Bakta são para procariotos e não servem para fungos.
5. **Nenhuma referência inventada.** Todo artigo citado precisa ser encontrado no Crossref com título e primeiro autor conferidos (o script faz essa checagem). Preprints só entram com `nota` dizendo que são preprints.

## Passo a passo

1. Adicione a entrada na seção certa de `data/ferramentas.yml`:

   ```yaml
   - {n: NomeDaFerramenta, r: dono/repositorio, d: "Uma frase, em português, dizendo o que faz e quando usar.", p: "Título do artigo|SobrenomeDoPrimeiroAutor|Ano"}
   ```

   Campos: `n` nome · `d` descrição · `r` repositório GitHub · `u` URL (quando não há GitHub) · `c` pacote Bioconda · `y` pacote PyPI · `p` artigo · `nota` aviso de uso.
2. Instale as dependências e rode os scripts:

   ```bash
   pip install pyyaml
   python3 scripts/atualizar_dados.py   # resolve versões e confere os DOIs no Crossref
   python3 scripts/gerar_readme.py      # regenera o README.md
   ```
3. Leia o relatório de pendências impresso no fim do primeiro script. Itens com `revisar` não aparecem com artigo no README até que o título e o autor sejam corrigidos em `p`.
4. Faça o commit de `data/ferramentas.yml`, `data/resolvido.json` e `README.md` juntos e abra o pull request, dizendo em uma frase por que a ferramenta merece estar na lista.

## Estilo

- Descrições curtas, factuais, sem adjetivos de propaganda.
- Não escreva números de versão na descrição; eles vêm do script.
- Mantenha nomes de ferramentas como os autores os escrevem.
- Informações regulatórias (leis, cadastros) devem apontar para a fonte oficial.
