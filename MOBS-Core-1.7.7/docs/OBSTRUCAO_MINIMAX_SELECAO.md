# Obstruções minimax na seleção contextual — Core 1.6.61

## Contrato matemático

Cenários i, contextos x, ações a, kernel racional K (linhas estocásticas) e perdas não negativas L[i][x][a]. Todas as ações estão disponíveis em todos os contextos. A política é uma distribuição de ações por contexto, sem acoplamento entre contextos. A perda de oportunidade é d[i,x,a] = L[i,x,a] − min_b L[i,x,b]; em modo absoluto usa-se d=L. O oráculo de referência conhece i e x. Para cada subfamília J, minimiza-se o máximo de sum_xa K[i,x] p[x,a] d[i,x,a]. A função dual é sum_x min_a sum_i lambda[i] K[i,x] d[i,x,a]. A minimização sobre um produto compacto de simplexos e a maximização sobre o simplexo de cenários satisfazem a dualidade minimax bilinear. Uma política e um prior admissíveis fornecem cotas U e D, respectivamente. A igualdade racional D=U certifica o valor. Um gap não nulo é devolvido como intervalo, sem alegação de igualdade.

O perfil acumulado O_k é o máximo dos valores sobre subconjuntos de cardinalidade até k. A agregação verifica todas as cotas, e usa a testemunha da maior cota inferior. A ordem crítica somente é reportada quando o valor global é exato e todos os níveis anteriores à ordem candidata têm cota superior estritamente menor. No modo regret, O_1=0; no modo absoluto, não necessariamente.

### Decomposição determinística

Se cada cenário produz um único contexto, as classes de igualdade contextual são independentes: para qualquer J, S_J = max_C S_(J ∩ C), omitindo interseções vazias. As decisões de classes distintas podem ser combinadas em uma política única. Portanto O_k é o máximo dos perfis locais. Para q ações, cada política local tem dimensão afim q−1; Helly aplicado aos conjuntos de nível implica uma testemunha de tamanho no máximo q. Enumerar os subconjuntos de cada classe até essa ordem é suficiente, inclusive para perfis de ordem superior.

### Kernel estocástico

Para m+ contextos ativos e q ações, a dimensão do produto de simplexos é m+(q−1). Para qualquer subfamília de risco S_J, aplique Helly aos conjuntos de nível em t<S_J; passando ao limite por uma subsequência de testemunhas repetidas, existe testemunha com tamanho até 1+m+(q−1). O limite inclui n. Contextos de probabilidade zero não afetam o risco. A enumeração de todos os subconjuntos até o limite certifica o perfil completo; não se aplica a políticas acopladas, ações dependentes do cenário ou restrições sequenciais. A enumeração é potencialmente exponencial; os limites explícitos rejeitam instâncias acima do orçamento, não retornam um perfil parcial como completo.

### Aquisição estática de características

Para um catálogo de d características discretas e custos racionais não negativos, cada subconjunto H induz uma partição pelos valores observados. A extensão enumera todos os 2^d candidatos dentro do limite de catálogo. Se cada risco possui intervalo [D_H,U_H], o objetivo mínimo de risco mais eta vezes custo pertence a [min_H(D_H+eta c_H), min_H(U_H+eta c_H)]. Para tolerância t, candidatos com D_H>t são impossíveis; candidatos com U_H<=t são viáveis. A menor despesa entre candidatos não excluídos dá cota inferior, e a menor despesa entre candidatos comprovadamente viáveis dá cota superior, quando existentes. A escolha reportada minimiza a cota superior do objetivo, não é necessariamente um ótimo exato quando há gap. Não é aquisição sequencial, nem escolha de características em dados futuros.

### Sensibilidade à perda

Se cada elemento da perda do cenário i varia no máximo r_i em valor absoluto e o kernel é fixo, toda perda esperada varia no máximo r_i no modo absoluto, ou 2r_i no modo regret (por subtração de um mínimo). Logo cada S_J varia no máximo max_{i in J} r_i (ou o dobro); o perfil inteiro é Lipschitz pelo máximo global. `perturbation_bounds` retorna os raios por cenário; não estima intervalos de confiança. Nenhuma cobertura estatística ou validação populacional é reivindicada.

## Implementação e verificação

- `solve_game`, `verify_game`: LP numérico propõe política/prior; frações exatas verificam limites. Reconstrução racional pode falhar em fechar o gap.
- `partition_profile`, `verify_partition`: perfil por colisões, cobertura local completa.
- `stochastic_profile`, `verify_stochastic`: kernel estocástico, cobertura pelo limite dimensional.
- `feature_catalog`, `verify_feature_catalog`: catálogo estático certificado.
- `selection_job`, `verify_selection_job`: integração com `mobs.verify`, validação de resumo, cobertura e cotas. Verificadores não invocam otimizador nem requerem NumPy/SciPy.
- `tools/selection_obstruction_audit.py`: auditoria e vínculo com a telemetria herdada, com hash da fonte. Custos observados de primeira tentativa em microssegundos, teto 2.000.000 e penalidade 2.000.000 se inconclusiva. O embedding auditado é a transformação de bits do vetor, com tarefa/configuração/recursos/métrica fixos; não é o seletor completo com fallback.

```sh
python -m mobs.cli selection examples/selection_obstruction.json --out /tmp/selection_controls.json
python -S -m mobs.verify /tmp/selection_controls.json
python -m tools.selection_obstruction_audit release/artifacts/reports/learned_cad_telemetry.json --out /tmp/selection_history.json
python -m tools.selection_obstruction_audit release/artifacts/reports/learned_cad_telemetry.json --out /tmp/selection_history.json --verify
python -m unittest discover -s tests -p test_selection_obstruction.py -v
```

## Resultados e limites

Controles: par 1/2; obstrução coletiva pura (0,0,1/3); canal binário ruidoso 1/4; catálogo de características custo 2 e objetivo 1/5; decomposição Helly e custo absoluto. A telemetria combinada contém 32 instâncias, 128 registros. O perfil de regret do contexto original e do embedding atinge 4227678/4639 microssegundos (ordem 2); o custo absoluto global é 1026950 microssegundos, igual ao valor do oráculo por identidade. Separadamente, treinamento e controles reservados têm regret contextual global zero nesta matriz finita. A obstrução positiva combinada depende de comparar instâncias de ambos os conjuntos; não é um teste prospectivo independente de generalização.

A certificação é da matriz declarada, não dos custos reais futuros, nem da correção de um modelo estatístico. Os verificadores CAD herdados conservam seu próprio contrato; esta extensão não modifica a aceitação de resultados CAD nem implementa políticas sequenciais. A prioridade bibliográfica não foi avaliada. A numeração 1.6.61 foi adotada para esta integração; a linha de Thompson Sampling proposta anteriormente permanece em aberto.
