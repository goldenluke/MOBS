# MOBS Core 1.6.60 — Certified Contextual Bandits

## Contrato

A política escolhe uma rota permitida entre integral, parcial, equacional e local. A resposta conclusiva é produzida pela rota algébrica e submetida ao replay existente; nenhum escore aprendido é premissa da validade. O replay inclui o snapshot, a ordem, a distribuição, a amostra, os limites, a resposta e os certificados. Trata-se de reprodução algébrica dos procedimentos implementados, não de uma formalização em assistente de provas.

O contexto contém as 15 características da 1.6.59, tipo de tarefa, configuração e limites estruturais por tentativa. A expansão para 35 características não foi implementada. Observações de configurações ou limites diferentes não são misturadas. Ações são rotas explicitamente autorizadas; uma rota autorizada pode não ser aplicável e retornar `unknown`. Por padrão, contexto sem cobertura suficiente aciona a heurística. `cold_explore=True` permite aquisição inicial em estrato sem dados ou com vizinhança observada; não garante cobertura. Um `episode_id` distinto identifica cada execução; reutilizar o mesmo snapshot e ID produz o mesmo sorteio. A política fica congelada durante cada trabalho. Uma falha não constitui prova de falsidade. Não há orçamento rígido compartilhado, supervisão de processos, timeout real ou limite de memória.

## Política e recompensa

Perda de tentativa L = min(custo, C) + P(1 - sucesso), recompensa r = 1 - L/(C+P). C e P são positivos e configuráveis (2.000.000 unidades por padrão); o sucesso vem do replay, não da telemetria externa. O custo consumido é externo, não o tempo de conclusão censurado. O clipping limita a recompensa, mas também pode ocultar caudas. O seletor epsilon-greedy utiliza vizinhos ponderados da 1.6.59 com recompensa normalizada e regularização. LinUCB usa ridge por rota e o índice x^T theta + alpha sqrt(x^T A^-1 x), com intercepto e transformações limitadas das 15 contagens. A atualização de A e b é equivalente a reconstruí-los das observações da rota escolhida. Os escores são numéricos (NumPy), arredondados a 12 casas; replay validado no ambiente disponível, não decisão racional exata universal. Ambos podem misturar exploração uniforme epsilon, inclusive LinUCB, para registrar propensões não nulas nas rotas disponíveis quando não há fallback. Desempate pela heurística. O sorteio usa frações exatas e PRNG determinístico por snapshot/ID; isto é reprodução computacional, não prova de aleatoriedade independente física.

## API

```python
from mobs.contextual_cad import (
    contextual_cad_fit, contextual_cad_eliminate, contextual_cad_update,
    contextual_cad_replay, contextual_cad_verify_update,
)
from mobs.learned_cad_training import ROWS
from mobs.adaptive_cad_benchmark import cases
agent = contextual_cad_fit(ROWS, algorithm='linucb', epsilon='1/5', seed=7)
spec = cases()['square-root-qe'].copy(); spec.pop('kind')
job = contextual_cad_eliminate(**spec, agent=agent, episode_id='run-1', budget_divisors=[1])
verified = contextual_cad_replay(job)
# costs must be actually measured externally; example only:
# receipt = contextual_cad_update(agent, job, costs, 'instance-1', 'family')
# contextual_cad_verify_update(agent, job, receipt)
# agent = receipt['agent']
```

Também existem `contextual_cad_select`, `contextual_cad_optimize`, `contextual_cad_quantified_optimum`, `contextual_cad_profile`, `contextual_cad_regret` e `contextual_cad_evaluate`. `update` atualmente recebe trabalhos individuais, não perfis agregados. Retorna novo snapshot e recibos; não altera a versão anterior. O recibo vincula hash do trabalho/prova/snapshot, contexto, distribuição, probabilidade, status e recompensa; seu verificador rejeita adulterações inconsistentes, mas não autentica a medição de custo nem sua origem. O repositório de telemetria herda o limite de 1.024 registros e a proibição de duplicatas por instância/rota/configuração/tarefa/limites. Use IDs de instância distintos para repetições. Não há persistência automática.

## Avaliação

`python -m tools.contextual_cad_experiment` reanalisa a matriz completa de 96 observações de 24 instâncias e 32 observações de oito controles já usados na 1.6.59. A validação retrospectiva exclui a família do treinamento; a simulação prequential utiliza somente a observação escolhida para atualização, sobre uma ordem alfabética fixa e dez sementes. O custo é da primeira tentativa penalizada e truncada, não tempo total real até certificação. O modelo histórico e os dados não constituem validação externa nova. IPS e doubly robust verificam suporte e distribuições completas; a validade estatística exige propensões verdadeiras, ausência de confundimento e estimativas de recompensa adequadamente obtidas fora da observação avaliada. Nenhuma garantia sublinear de regret é reivindicada. A função de regret compara oráculo por instância e melhor rota fixa retrospectivos. O controle exato de perdas ((0,1),(1,0)) dá perfil (0,1/2), ordem 2 e gap informacional 1/2; não é um benchmark clínico nem evidência empírica.

## Reprodução

```sh
python -m unittest discover -s tests -p 'test_contextual_cad.py'
python -m unittest discover -s tests -p 'test_*cad*.py'
python -m mobs.verify release/artifacts/reports/contextual_cad_reference.json
python -m tools.contextual_cad_experiment
```

A referência histórica e relatórios originais da 1.6.59 são preservados. Consulte `release/artifacts/reports/release_validation_1.6.60.json` para distinguir replays novos de evidência histórica; o relatório consolidado não é uma nova execução integral. Thompson Sampling, censura, supervisão de recursos, aprendizagem sequencial, novos benchmarks externos, expansão das características e otimização geral de aquisição informacional são trabalhos posteriores.
