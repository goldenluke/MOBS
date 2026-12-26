# Release e evidências

- `release/*.py`: automações de reprodução, auditoria e geração de controles
  que já fazem parte do fluxo de distribuição.
- `release/evidence/`: resultados congelados, logs e proveniência de cada
  release ou experimento.
- `release/artifacts/reports/`: relatórios históricos JSON e texto.
- `release/artifacts/logs/`: logs, stderr e códigos de saída históricos.
- arquivos de auditoria na raiz: `reference.json`, `verification.json`,
  `wheel_verification.json` e `SHA256SUMS`, preservados porque o contrato de
  auditoria (`mobs.release_audit`) verifica esses caminhos fixos.

O índice do arquivo histórico está em
[`release/artifacts/README.md`](artifacts/README.md).

Para gerar novos resultados, use um diretório de saída fora do checkout ou
uma subpasta nova em `release/evidence/`; não reutilize um arquivo histórico.
O fluxo recomendado para conferir a distribuição é:

```bash
.venv/bin/python -m mobs.release_audit .
.venv/bin/python release/reproduce.py --out /tmp/mobs-reproduce
```

## 1.7.8 — Empirical Decision Engine

See [executed release report](evidence/empirical_1.7.8/RELEASE_REPORT.md), [mathematical contract](../docs/EMPIRICAL_DECISION_1_7_8.md), and [Portuguese overview](../docs/EMPIRICAL_DECISION_1_7_8_PT.md). The original 1.7.7 reference jobs are retained and expanded.
