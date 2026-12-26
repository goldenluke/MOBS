# Aprendizagem do desempenho dos solucionadores CAD — Core 1.6.59

## 1. Objetivo e escopo

A extensão integra aprendizagem empírica da ordem de tentativa ao portfólio da 1.6.58 (CAD integral, parcial, equacional e local). O objetivo é reduzir o custo de encontrar uma decisão algébrica válida, não aprender a verdade de uma fórmula. O modelo é um estimador supervisionado por vizinhança, com regularização e abstenção explícita. As quatro rotas permanecem disponíveis no limite de tentativas declarado.

A versão não implementa um oráculo de tempo, aprendizado por reforço com garantias de regret, corrida paralela, timeout de parede, ou uma solução ótima para escalonamento com orçamento global. Nenhum dado clínico ou de domínio é utilizado.

## 2. Contrato de observação

Cada registro é uma tupla (i, g, a, x, b, c, t, s, u, o), contendo identificador da instância, grupo, rota, vetor estrutural, limites completos, impressão digital da configuração, tarefa (decisão ou extremo), conclusão booleana, custo inteiro positivo e origem. O contrato também fixa a unidade `microseconds` ou `work_proxy`. Não se misturam unidades. A dimensão do vetor é 15: dimensão original, livres, vinculadas, ativas, átomos, termos, grau, disjunções, conjunções, átomos livres, coordenadas vacuamente vinculadas, alternâncias, número de componentes, indicador equacional e grau de guarda. A extração usa o modelo compilado efetivamente recebido pelo seletor, inclusive reduções afins anteriores à otimização.

Os limites são os mesmos seis do contrato CAD. Contexto é SHA-256 da configuração canônica (`strategy`, `ordering`, `local_options`); os identificadores de instância e grupo são declarados pelo usuário. A separação por tarefa evita misturar o custo de decisão com o custo de obtenção do extremo. Não há garantia de transferência entre ambientes de hardware/software diferentes: mantenha bancos locais separados. O hash vincula o conteúdo do modelo, não constitui assinatura digital nem atesta a veracidade dos tempos.

Status de uma tentativa é `decided` (certificado concluído) ou `unknown`. Uma fórmula falsa demonstrada é uma conclusão bem-sucedida, assim como uma fórmula verdadeira, um domínio vazio ou um extremo ilimitado devidamente certificado. `unknown` não é rótulo de inviabilidade. Os custos da base histórica são tempos registrados nas comparações da 1.6.58, arredondados para microssegundos. Os novos controles foram medidos com `perf_counter_ns`. O campo `work_proxy` admite uma medida inteira fornecida pelo usuário, sem equipará-la a segundos.

## 3. Perda penalizada e previsão

Para uma tentativa de rota a em instância x, com custo observado C e indicador de conclusão S, definimos

    L_P = C + P (1-S), P>0.

O custo de uma tentativa interrompida é observado; não inferimos o tempo que seria necessário para concluí-la. P é uma preferência operacional, não uma inferência sobre esse tempo. O protocolo experimental usa P=2.000.000 microssegundos. Não é PAR10: os limites CAD são estruturais e não existe cutoff de tempo comum. Em particular não se deve chamar C de tempo de solução quando S=0.

A distância entre vetores é L1, usando diferenças de bit_length(x+1) nos índices de contagens grandes (átomos, termos, disjunções, conjunções, átomos livres) e peso 3 no indicador de equação. Os demais índices usam diferenças inteiras. Para cada rota, filtram-se registros com mesma configuração, tarefa e limites completos, ordenam-se por distância e chave canônica, e selecionam-se até k=5 vizinhos com distância <=24. Requerem-se pelo menos dois identificadores distintos. Para d_i, o peso é w_i=1/(1+d_i). Sejam W=sum_i w_i e a=2 a regularização padrão.

Com média global da rota no estrato Lbar, a estimativa é

    Lhat = (sum_i w_i L_i + a Lbar)/(W+a).

Seja Sbar=(sum S_i + b)/(n+2b), b=1. A estimativa de taxa de conclusão é

    Shat = (sum_i w_i S_i + a Sbar)/(W+a).

Quando o denominador é zero, a previsão retorna à média de referência (ou ao prior padrão em estrato vazio). As estimativas são calculadas por Fraction, sem empate dependente de floats. Não são intervalos de confiança, nem probabilidades calibradas. Ordena-se por Lhat crescente, com desempate pela ordem heurística. Se alguma rota não possui suporte mínimo, mantém-se toda a ordem heurística da 1.6.58. Uma ordem fixa explicitamente solicitada tem precedência.

### Propriedade condicional de seleção

Se para uma instância as verdadeiras perdas esperadas l_a e suas estimativas satisfizerem |l_a - Lhat_a| <= eps uniformemente, e a_hat minimizar Lhat_a, então

    l_(a_hat) <= Lhat_(a_hat)+eps <= Lhat_(a*)+eps <= l_(a*)+2eps.

Isso é uma garantia condicional para a primeira tentativa, não para a sequência completa. A extensão não certifica a hipótese uniforme sobre a distribuição de problemas. O custo de fallback e a dependência entre sucessos de rotas tornam a ordenação pela perda individual diferente do escalonamento sequencial ótimo.

## 4. Escalonamento e certificado

O modelo é congelado dentro de cada job. Por fase, obtêm-se os limites efetivos com `stage_limits` e calcula-se uma previsão apropriada ao estrato. Cada rota permanece elegível; não se descartam soluções com base na previsão. Se uma tentativa retorna `unknown`, o feedback estrutural do portfólio anterior reordena as rotas restantes. Se todas as tentativas autorizadas se esgotarem, retorna-se `unknown`. As cotas padrão continuam [4,1] e até oito tentativas. Não representam um limite global de tempo/memória.

Teorema de separação: suponha a correção do verificador da rota a. Se V_a(F,C)=1 prova F equivalente à saída, a escolha de a por qualquer função de telemetria (inclusive falsa) não altera a implicação matemática. A previsão não participa dos argumentos de delineabilidade, cobertura ou invariância de sinal. Por indução, uma sequência de tentativas inconclusivas não estabelece qualquer verdade adicional; somente uma decisão final cujo certificado foi reproduzido encerra a busca. Para otimização, exige-se também a conclusão da extração de extremos. Nos perfis, cada subconjunto é verificado separadamente.

`verify` reproduz a previsão determinística a partir do snapshot, as tentativas, seus limites, a prova da rota e, se necessário, a prova de extremo. Compara a saída e a árvore de provas canônicas. Alterações no ranking, resultado, hash do modelo ou prova são detectadas nos controles. O núcleo novo não chama Z3, mas a aritmética CAD continua dependendo de SymPy. O aprendizado usa somente biblioteca padrão; a reprodução integral histórica conserva as dependências anteriores. Trata-se de replay computacional, não de prova formal em Lean.

## 5. Coleta, persistência e atualização

`learned_cad_fit(rows, ...)` normaliza e valida uma lista com até 1.024 observações. Rejeita chaves duplicadas (instância, rota, configuração, tarefa, limites), grupos inconsistentes para a mesma instância, custos inválidos, unidades incompatíveis, modelos não canônicos e limites fora do contrato. Não valida fisicamente tempos nem autenticidade dos rótulos externos.

`learned_cad_collect(...)` mede as rotas autorizadas para uma eliminação, com orçamento integral de uma tentativa, e reproduz cada job por `verify_job`. Retorna observações e provas, permitindo guardar ambas. O tempo registrado é o da proposta (inclui overhead da chamada), sem incluir replay. Para extremos, a coleta pode ser realizada via jobs e atualização. `learned_cad_update(model, job, costs, instance, group)` primeiro reproduz o job, exige que o snapshot seja o mesmo da execução e extrai os rótulos dos resultados das tentativas. Os custos por tentativa são fornecidos pelo chamador. A função cria um novo modelo, preservando o anterior. O estado histórico não se altera retroativamente. A coleta ampla reduz viés de seleção; atualizações seletivas não identificam custos contrafactuais de rotas não executadas. Não há exploração automática obrigatória.

Modelo congelado: `release/artifacts/reports/learned_cad_model.json`; telemetria: `release/artifacts/reports/learned_cad_telemetry.json`. A cópia da base histórica em `mobs/learned_cad_training.py` torna os benchmarks reproduzíveis no wheel. O modelo não é carregado silenciosamente pelo ambiente; sem modelo explícito, usa-se cold start heurístico.

## 6. Avaliação empírica

O script `tools/learned_cad_experiment.py` reconstrói a base histórica de 24 controles (96 observações pareadas) a partir de `release/artifacts/reports/adaptive_cad_validation.json` da 1.6.58. Seis famílias foram definidas antes da avaliação por semelhanças semânticas: raízes, quantificadores, problemas triviais, otimização, decomposição, desigualdade. A validação leave-one-group-out remove todos os registros do grupo avaliado. Não é uma partição universal por equivalência algébrica de fórmulas: há possível semelhança entre famílias. Parâmetros da heurística aprendida foram fixados sem otimização automática de hiperparâmetros. Compara-se com a ordem heurística da 1.6.58, a rota única escolhida pela perda total no treino e o oráculo retrospectivo que conhece todas as medições do caso (não disponível em uso real). Todos usam as mesmas cotas por tentativa.

A seguir o modelo de 96 linhas é congelado e oito novos controles sintéticos são medidos (32 observações), sem incorporar seus rótulos ao treinamento. Esses controles são novos exemplos, não domínios independentes; são relativamente pequenos e partilham padrões algébricos com a base histórica. Em cada controle novo, a resposta do seletor é reproduzida por `verify_job` e comparada semanticamente às rotas isoladas (XOR para fórmulas livres, decisão direta para fórmulas fechadas). São 28 concordâncias exatas e quatro comparações inconclusivas, nenhuma divergência. Na avaliação retrospectiva, os resultados das rotas isoladas são importados das medições históricas. A referência nova executa novamente os jobs de seleção.

Métricas:
- proporção de primeiras tentativas conclusivas;
- média do custo da primeira tentativa mais penalidade por falha;
- custo simulado de uma sequência fixa de tentativas até a primeira conclusão, somando as medições isoladas, mais a penalidade se todas falharem;
- cobertura da aprendizagem (suficiência de vizinhos).

A simulação sequencial não incorpora feedback de falhas, overhead de extração, efeitos de cache, ou escalonamento multifase. Não é um benchmark de tempo de parede do portfólio efetivo, nem comparação sob orçamento global comum. Os tempos históricos incluem overhead do portfólio isolado; os novos são tempos de execução direta das rotas. Comparações dentro de cada conjunto são pareadas, não se somam os tempos dos dois conjuntos. São medições únicas, sem repetição estatística.

| Avaliação | Primeira tentativa aprendida | Heurística | Perda média aprendida | Heurística | Custo simulado aprendido | Heurística |
|---|---:|---:|---:|---:|---:|---:|
| Retrospectiva (24) | 24/24 | 23/24 | 70,929 ms | 150,604 ms | 70,929 ms | 68,029 ms |
| Novos controles (8) | 8/8 | 8/8 | 12,061 ms | 11,544 ms | 12,061 ms | 11,544 ms |

A queda de 52,90% na perda penalizada retrospectiva reflete principalmente uma falha a menos. O custo simulado aumentou 4,26%; nos oito controles novos, o custo aumentou 4,48%. Nesses oito, o seletor aprendido escolheu a rota local em todos. A cobertura foi 23/24 e 8/8. Esses dados não demonstram uma aceleração geral ou um benefício estatisticamente estabelecido. Os limites da base pequena e a concentração na rota local são objetivos de pesquisas futuras.

## 7. Uso

```python
import json
from mobs.learned_cad import learned_cad_eliminate, learned_cad_fit, learned_cad_collect
from mobs.cad_benchmark import cases
from mobs.verify import verify_job

case = dict(cases()['square-root-qe'])
case.pop('kind')
model = json.load(open('release/artifacts/reports/learned_cad_model.json'))
job = learned_cad_eliminate(**case, performance_model=model,
    limits={'max_cells':300, 'max_projection':80, 'max_work':100000},
    budget_divisors=[1])
r = verify_job(job)
print(r['selected_route'], r['rankings'][0]['learned'], r['formula'])
# Equivalente a x >= 0; ranking explícito, verificação algébrica.

# Coleta local independente, não usar os rótulos de teste para validar o modelo:
observed = learned_cad_collect(**case, instance='local-1', group='root',
    limits={'max_cells':300, 'max_projection':80, 'max_work':100000})
local_model = learned_cad_fit(observed['observations'])
```

O último modelo possui apenas uma instância, portanto abster-se-á até haver observações de outras instâncias compatíveis.

```bash
python -m unittest discover -s tests -p test_learned_cad.py -v
python -m mobs.verify release/artifacts/reports/learned_cad_reference.json
python -m mobs run examples/learned_cad.json --out /tmp/mobs-learned.json
python -m mobs.verify /tmp/mobs-learned.json
# Em cópia de trabalho; o script sobrescreve arquivos de telemetria e validação,
# e portanto altera o manifesto da distribuição original.
python -m tools.learned_cad_experiment
```

## 8. Referências e fronteiras

- Bischl, B. et al. ASlib: A benchmark library for algorithm selection. Artificial Intelligence 237 (2016), 41–58. https://doi.org/10.1016/j.artint.2016.04.003 (formato de instâncias, features e desempenhos; avaliação de seleção de algoritmos).
- Tornede, A. et al. A Decision-theoretic Approach to Algorithm Selection based on Survival Analysis. ACML 2020, PMLR 129. https://proceedings.mlr.press/v129/tornede20a.html (censura e seleção sensível ao risco). O presente estimador não é um modelo de sobrevivência.
- Documentação própria: `SELECAO_ADAPTATIVA_CERTIFICADA_CAD.md`, `CAD_LOCAL_PROJECAO_SOB_DEMANDA.md`.

Próximas etapas: expandir o corpus por famílias independentes, repetir medições sob condições controladas, usar censura temporal e sobrevivência quando houver timeouts reais, explorar escolha contextual e escalonamento de recursos conjuntos, validar calibração, avaliar custos de seleção, combinar estimativas com cotas formais de trabalho, e formalizar verificadores. Não se alega prioridade sobre técnicas de aprendizagem ou seleção de algoritmos existentes.
