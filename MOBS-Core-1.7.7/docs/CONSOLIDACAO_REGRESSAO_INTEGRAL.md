# Consolidação e regressão integral — Core 1.6.55

## 1. Escopo e invariantes

Esta release é uma consolidação, não uma nova extensão teórica. A referência `reference.json` da 1.6.54 é preservada byte a byte, incluindo seus metadados de geração. A versão do software é 1.6.55; a versão de geração dos trabalhos matemáticos permanece 1.6.54. Os relatórios históricos são mantidos como evidência histórica, não como execução atual.

Seja R = (J, C, V) a referência: identificadores dos trabalhos J, certificados C e resultados esperados V. A regressão exige:

1. igualdade de conjuntos de identificadores entre trabalhos e relatórios;
2. preservação dos trabalhos e relatórios herdados;
3. reprodução do relatório de cada trabalho, pelo verificador atual, exatamente segundo a serialização canônica do protocolo;
4. igualdade integral dos relatórios reproduzidos pelo código-fonte e pelo wheel;
5. consistência entre versão de execução, pyproject.toml e metadados do wheel;
6. igualdade byte a byte entre os módulos Python do wheel e seus arquivos-fonte;
7. cobertura integral e igualdade SHA-256 dos arquivos distribuídos, sem arquivos extras ou ausentes.

A igualdade de relatórios implica igualdade dos valores reportados sob os contratos existentes, não uma prova independente da correção universal dos contratos ou das bibliotecas usadas. A contagem `exact` significa a classificação emitida pelo verificador correspondente; não significa que todas as instâncias de um problema geral sejam decidíveis pelo software com seus orçamentos atuais.

## 2. Inconsistência corrigida

O ZIP 1.6.54 continha 1.373 trabalhos em `reference.json`, mas `verification.json` e `wheel_verification.json` registravam os 1.343 trabalhos até 1.6.53. A implementação preserva esses dois relatórios como `release/artifacts/reports/verification_assembled_1.6.53.json` e `release/artifacts/reports/wheel_verification_assembled_1.6.53.json`. O log específico da 1.6.54 é preservado como `release/artifacts/logs/tests_partial_1.6.54.log`. Os nomes genéricos da release devem indicar a referência atual, não uma montagem de resultados antigos.

## 3. Auditoria estática independente

`mobs.release_audit` usa apenas a biblioteca padrão do Python. Rejeita divergência de identificadores, resultados ou totais, divergência entre módulos do wheel e do código-fonte, manifesto incompleto, linhas duplicadas, travessia de diretório, links simbólicos, arquivos extras e adulterações de conteúdo. O manifesto não inclui seu próprio hash, para evitar autorreferência. O SHA-256 do ZIP é informado externamente após o empacotamento; não é inserido no próprio ZIP.

A auditoria estática verifica os **relatórios armazenados**, não os executa novamente. Em particular, um agente capaz de substituir todos os arquivos e o manifesto pode produzir uma distribuição internamente coerente; SHA-256 sem uma assinatura ou digest confiável não autentica autoria. A reprodução matemática deve ser realizada separadamente.

## 4. Regressão executável

`release/reproduce.py` realiza uma nova execução em diretório de saída separado: auditoria estática, testes, referência pelo código-fonte, referência pelo wheel fora da árvore-fonte, pacote portátil e, por padrão, todos os exemplos JSON da CLI. Os estados são registrados explicitamente; falhas e timeouts não são tratados como sucessos. `--skip-examples` é uma opção explícita e registrada. `release/run_examples.py` é também utilizável isoladamente; cada exemplo constrói seus trabalhos e o comando `mobs run` verifica os certificados gerados antes de retornar.

Para reproduzir a release:

```bash
python -m pip install '.[cad,projection,algebraic]'
PYTHONDONTWRITEBYTECODE=1 python -m mobs.release_audit .
python release/reproduce.py --out ../mobs-repro-1.6.55
```

As dependências da execução usada na distribuição estão registradas no relatório de release. A verificação portátil utiliza `python -S`, sem dependências externas de Python. A verificação integral utiliza as dependências históricas: Z3 nativo para algumas decisões algébricas e SymPy para CAD, além dos proponentes numéricos em testes e exemplos.

A opção `--write-manifest` é destinada ao mantenedor, depois de produzir todos os arquivos e remover diretórios de cache e build. Não deve ser usada para aceitar alterações desconhecidas em uma distribuição recebida.

## 5. Riscos residuais

- A regressão usa os casos de teste e certificados existentes; não substitui revisão matemática externa, prova formal em Lean ou teste de todas as entradas admissíveis.
- Os resultados `unknown` preexistentes são preservados; uma reprodução bem-sucedida de `unknown` é uma verificação de contrato, não um teorema resolvido.
- Testes de desempenho e tempos de execução dependem do hardware, sistema operacional e dependências; igualdade de tempos não é exigida.
- Não foram promovidas novas alegações de originalidade, completude geral de solvers ou validação empírica de aplicações.
- A auditoria de ZIP destina-se a distribuições locais conhecidas; não é um sandbox para arquivos arbitrários hostis, nem uma verificação de assinatura criptográfica.

## 6. Evidências

Veja `release/artifacts/reports/release_validation_1.6.55.json` para os resultados efetivamente registrados na distribuição, `verification.json` e `wheel_verification.json` para os relatórios completos, `release/artifacts/logs/tests.log` para a regressão, `release/artifacts/logs/tests_release_audit_1.6.55.log` para os novos testes e `release/artifacts/reports/release_examples_1.6.55.json` para o estado dos exemplos. Os arquivos de evidência não devem ser substituídos por contagens estimadas.

Para conferir o ZIP contra a árvore extraída, passe a raiz por caminho absoluto, por exemplo `python -B -m mobs.release_audit "$(pwd)" --zip ../MOBS_Core_1.6.55.zip`. A forma com `.` e `--zip` não resolve o nome da pasta nesta versão; a auditoria estática sem ZIP aceita `.`.
