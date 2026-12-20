# MOBS Core 1.6.65 — Controlled Sequential Acquisition

Extensão do MOBS Core 1.6.64 para síntese minimax de políticas de aquisição com kernels de observação dependentes do histórico de intervenções. A referência consolidada preserva os trabalhos anteriores e acrescenta controles certificados. O projeto permanece um toolkit de pesquisa; a certificação é relativa ao contrato matemático, não uma validação empírica de desempenho.

- [Documentação da extensão](docs/AQUISICAO_CONTROLADA_SEQUENCIAL.md)
- [Documentação da versão anterior](README_1.6.64.md)
- `controlled_acquisition_controls.json`: oito novos trabalhos com certificados racionais.
- `controlled_acquisition_crosscheck.json`: comparação independente da enumeração em 144 controles.
- `release_validation_1.6.65.json`: escopo e resultados efetivamente executados nesta versão.

Instalação: `python -m pip install dist/mobs_minimax-1.6.65-py3-none-any.whl`.
Reprodução: `python -m unittest discover -s tests -v` e `python -m mobs.verify reference.json`. Os módulos de verificação dos novos controles não necessitam de NumPy/SciPy.
