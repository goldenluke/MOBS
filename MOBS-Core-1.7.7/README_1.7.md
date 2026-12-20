# MOBS Core 1.7 — Resumable CAD & Persistent Checkpoints

Toolkit de pesquisa em perfis de obstruções minimax, representação, otimização certificada, aquisição informacional e decomposição algébrica cilíndrica.

A versão 1.7 acrescenta retomada por diário persistente de operações algébricas nas CAD integral, parcial, equacional e local, inclusive nas modalidades heurísticas instrumentadas das três últimas. Preserva o núcleo e a referência da 1.6.70. Não é um snapshot completo da memória: a lógica de controle é reconstruída e os resultados algébricos concluídos são reutilizados. Certificação final exige replay a frio.

- [Documentação dos checkpoints](docs/CHECKPOINTS_CAD.md)
- [README da versão anterior](README_1.6.70.md)
- [Controles e checkpoints reproduzíveis](release/evidence/checkpoint_1.7/)
- [Relatório de validação 1.7](release_validation_1.7.json)
- [Referência consolidada](reference.json)

## Instalação

```bash
python -m pip install 'mobs-minimax[cad] @ file:///CAMINHO/dist/mobs_minimax-1.7-py3-none-any.whl'
# ou na raiz do projeto:
python -m pip install '.[cad]'
```

## Retomada pela CLI

```bash
python -m mobs.cad_checkpoint start examples/cad_checkpoint.json /tmp/state.json --ops 3
python -m mobs.cad_checkpoint resume /tmp/state.json --ops 5
# Repetir até status finished.
python -m mobs.cad_checkpoint certify /tmp/state.json /tmp/proof.json
python -m mobs.verify /tmp/proof.json
```

Use `--verify-prefix` para verificar um checkpoint antes de reutilizá-lo. O resultado `finished` pode ser inconclusivo por limite de recursos; a gravação do checkpoint não o transforma em resposta matemática.

## Testes e auditoria

```bash
python -m unittest discover -s tests -p 'test_cad_checkpoint.py' -v
python -m unittest discover -s tests -v
python -m mobs.verify reference.json
python -m mobs.release_audit .
```

O relatório da versão distingue controles novos, reexecuções realizadas, evidência herdada e limitações. A existência de um certificado reprodutível não garante superioridade computacional nem validação externa. O código é destinado à pesquisa.
