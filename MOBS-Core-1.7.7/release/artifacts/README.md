# Arquivo de artefatos históricos

Esta pasta concentra os resultados gerados por releases e experimentos
anteriores que não fazem parte da API instalável:

- `reports/`: referências antigas, relatórios JSON e saídas textuais;
- `logs/`: logs, códigos de saída e stderr de execuções históricas.

Os quatro arquivos necessários à auditoria atual permanecem na raiz do
projeto: `reference.json`, `verification.json`, `wheel_verification.json` e
`SHA256SUMS`. Novos resultados devem ser gravados aqui, em
`release/evidence/`, ou fora do checkout — nunca sobrescrevendo um artefato
histórico.
