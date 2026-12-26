# Instrumentação interna da CAD equacional e local — MOBS 1.6.70

## Contrato e objetivo

A extensão `mobs.internal_cad_routes` é opt-in e limitada à eliminação de quantificadores. Preserva os operadores de projeção, regras de poda, testes de nulificação e regras de combinação dos motores existentes. Não é um novo operador de projeção reduzida, nem uma demonstração independente de correção desses operadores. A política é determinística e heurística. A versão não aprende a política das novas rotas.

Seja s o estado computacional e z=Phi(s) um vetor de características. A decisão de escalonamento deve ser uma permutação admissível das obrigações existentes ou a seleção de um guarda entre os candidatos logicamente admissíveis. O invariante é que a ordem não altera o conjunto de obrigações necessárias à conclusão: os únicos descartes são aqueles já justificados pelas regras algébricas e booleanas dos motores. Para limites finitos, uma permutação pode alterar a capacidade de concluir dentro do orçamento; uma interrupção nunca se torna falsa ou verdadeira por decisão heurística.

## CAD equacional

No nível interno, após a identificação sintática do guarda e de seus fatores, consulta-se o número de polinômios, de fatores equacionais e os graus extremos. A ordenação prioriza os fatores equacionais, depois o grau, e utiliza desempate canônico. Todos os coeficientes, truncamentos, PSCs próprios dos fatores equacionais e PSCs cruzados exigidos pelo operador original continuam sendo calculados. A projeção inferior utiliza a mesma projeção conservadora instrumentada da CAD parcial. O levantamento utiliza apenas as seções equacionais admissíveis e a regra de poda original. Não cria setores excluídos pelo operador e não altera a seleção do guarda equacional. A nulificação provoca o fallback original, agora com o mesmo contador de consultas; as observações da tentativa descartada permanecem no replay. O histórico decisivo do levantamento é reiniciado.

## CAD local

A instrumentação observa o tamanho sintático e a quantidade de variáveis nos candidatos a guarda, componentes e ramos distributivos. A ordenação é crescente por suporte, tamanho e ordem original em caso de empate. Os guardas são selecionados apenas do conjunto que o algoritmo já admite; ambas as regiões complementares continuam sujeitas às regras originais. A enumeração DNF continua preguiçosa, sem materialização de todo o produto cartesiano. Cada subproblema sem cache executa a CAD parcial ou equacional instrumentada, conforme o backend fixado. O cache e o fallback original continuam ativos. Não se trata de CAD local de Hong/McCallum nem de um novo operador de projeção local.

## Orçamentos e replay

O controlador usa um limite comum de consultas (0 a 10.000), abrangendo projeção, levantamento e escalonamento local, inclusive subproblemas e fallback. Cada consulta algébrica custa uma unidade abstrata de trabalho do motor. Consultas de escalonamento local são contabilizadas separadamente, não somadas ao contador algébrico. O contador de trabalho do motor pode omitir tentativas descartadas por nulificação/fallback; não é custo agregado de parede, memória nem garantia de orçamento algébrico global entre subproblemas. A política não elimina obrigações por falta de consultas. A configuração com zero consultas reproduz o escalonamento original `zero_first`; por isso a API rejeita outras estratégias equacionais iniciais. `projection`, `lifting` e `local_queries` desligam individualmente as aquisições. O histórico de decisões inclui fase, tentativa, características, ação e, quando aplicável, permutação ou trabalho no momento da consulta. A verificação recalcula o episódio inteiro e compara representações canônicas de resumo e prova, inclusive o histórico. A verificação não confia na política como autoridade de verdade. O replay compartilha o motor algébrico e não é um verificador formal independente em Lean.

## API

```python
from mobs.internal_cad_routes import internal_cad_routes, verify_internal_cad_routes
job = internal_cad_routes(dimension=dimension, formula=formula,
                          route='local', max_queries=64,
                          projection=True, lifting=True, local_queries=True,
                          options={'backend':'equational'})
verify_internal_cad_routes(job)
```

Use `route='equational'` para executar diretamente a CAD equacional. Os parâmetros de quantificadores, variáveis livres e recursos são os mesmos das rotas históricas. As opções dependem da rota. Para reproduzir:

```bash
python -m unittest discover -s tests -p test_internal_cad_routes.py -v
python -m mobs.cli internal-cad-routes examples/internal_cad_routes.json --out /tmp/routes.json
python -m mobs.verify /tmp/routes.json
python -m mobs.verify reference.json
```

## Evidência

O catálogo de 30 controles reutiliza instâncias dos benchmarks equacional e local, sem alegação de teste fora da amostra. Para cada instância conclusiva, a equivalência de fórmulas com a execução convencional foi verificada por refutação exata do XOR pela CAD parcial (ou comparação booleana para fórmulas fechadas). Quatro interrupções permaneceram inconclusivas. Os 19 testes específicos abrangem orçamento, replay, adulteração, fallback e equivalência. Os resultados e as entradas estão em `release/evidence/internal_routes_1.6.70/` e `examples/internal_cad_routes.json`. A comparação não demonstra aceleração: nos 14 controles equacionais conclusivos, células 148→146 e trabalho registrado 850→926; nos 12 locais conclusivos, células 73→73 e trabalho 551→601, excluída a sobrecarga das consultas locais e eventual trabalho descartado. São contadores descritivos dos motores, não medições de tempo.

## Próximas etapas

Aprendizagem e síntese minimax das novas políticas, integração com otimização e perfis, aquisição seletiva de características, retomada de estados, orçamento computacional global real, e validação por solucionador externo. Não se reivindica completude para estratégias sequenciais arbitrárias ou superioridade de desempenho.
