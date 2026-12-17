# Publicação no GitHub

Este ZIP é a árvore de desenvolvimento da versão 1.7.7, não uma nova versão matemática. A distribuição auditada original permanece separada e imutável. A reorganização não altera `mobs/`, `tests/`, `examples/`, a referência consolidada ou os relatórios originais. Não foi atribuída licença nova; o autor deve escolher uma licença antes de disponibilizar o projeto como software livre.

## Repositório novo

Crie um repositório vazio no GitHub (sem README automático), extraia o ZIP e entre na pasta `MOBS-Core-1.7.7`.

```bash
git init -b main
git add .
git status --short
git commit -m "MOBS Core 1.7.7"
git remote add origin https://github.com/SEU_USUARIO/SEU_REPOSITORIO.git
git push -u origin main
git tag -a v1.7.7 -m "MOBS Core 1.7.7"
git push origin v1.7.7
```

Se o repositório já existe, trabalhe em um clone, copie a árvore nova para ele, revise `git status` e faça commit sem reinicializar o histórico. Arquivos removidos do novo layout podem precisar ser excluídos conscientemente do clone; não use `git push --force`.

## Release

Anexe a distribuição completa original e, opcionalmente, o wheel e a auditoria original ao GitHub Release. Não commite ZIPs, wheels, ambientes virtuais ou bancos locais de execução. O arquivo `release/original_release.json` identifica a distribuição original por SHA-256 e registra os arquivos raiz realocados e omitidos desta árvore. Todos os omitidos permanecem disponíveis no ZIP original.

Os documentos históricos e scripts legados conservam seus caminhos originais no conteúdo. Para reproduzir experimentos antigos que dependem desses caminhos, utilize a distribuição original em um diretório de trabalho descartável. Os scripts históricos que modificam `reference.json` não devem ser executados diretamente sobre o checkout principal.

## Testes

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[cad]'
python release/check_repository.py
python -m unittest discover -s tests -v
python -m mobs.verify reference.json
```

O manifesto de arquivos preservados verifica a identidade de bytes, não prova matemática nem resultados de CI. Após alterações intencionais em arquivos cobertos, o manifesto histórico deve permanecer como evidência da versão publicada; atualize a checagem para a nova versão conscientemente. O CI incluído foi preparado, mas ainda não executado nos servidores GitHub.
