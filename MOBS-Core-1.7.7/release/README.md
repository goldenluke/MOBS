# Release e evidências

- `release/*.py`: automações de reprodução, auditoria e geração de controles
  que já fazem parte do fluxo de distribuição.
- `release/evidence/`: resultados congelados, logs e proveniência de cada
  release ou experimento.
- arquivos de evidência na raiz: artefatos históricos preservados porque o
  contrato de auditoria (`mobs.release_audit`) verifica a cobertura completa
  de `SHA256SUMS` e os relatórios consolidados nessa localização.

Para gerar novos resultados, use um diretório de saída fora do checkout ou
uma subpasta nova em `release/evidence/`; não reutilize um arquivo histórico.
O fluxo recomendado para conferir a distribuição é:

```bash
.venv/bin/python -m mobs.release_audit .
.venv/bin/python release/reproduce.py --out /tmp/mobs-reproduce
```
