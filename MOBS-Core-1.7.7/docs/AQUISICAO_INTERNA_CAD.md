# Aquisição de características dentro da CAD — 1.6.67

## Contrato e escopo

Este módulo instrumenta a projeção conservadora completa e o levantamento parcial do motor CAD racional/algebraico existente. Ele não implementa uma CAD nova, nem modifica o comportamento padrão dos motores históricos. A extensão é opt-in, pela interface `internal_cad_eliminate`. Suporta eliminação de quantificadores, incluindo fórmulas abertas, dentro dos limites já existentes. Os motores equacional e local, otimização, perfis e bandits históricos não são automaticamente instrumentados.

O controlador adquire características do estado atual: no nível de projeção, após o fechamento por derivadas, observa a quantidade de fatores, graus mínimo/máximo na variável principal e quantidade de fatores inferiores; se os graus diferirem, ordena os fatores por grau crescente. Todos os coeficientes, truncações e pares necessários são processados, com a mesma deduplicação e as mesmas regras de projeção da CAD integral. A ordenação da saída continua canônica.

No levantamento, depois do isolamento e união exatos das raízes de uma fibra, observa a quantidade de raízes, existência de seção em zero, tipo de quantificador, identificador do pai, número de polinômios, nulificações e quedas de grau acumuladas, e o último filho decisivo no mesmo nível. Prioriza zero se houver uma seção em zero; caso contrário, utiliza o tipo da última célula decisiva, quando disponível; sem esse histórico, usa seções para existenciais ou após queda de grau e setores para os demais casos. O controlador só reordena os filhos de coordenadas quantificadas. Coordenadas livres mantêm a ordem padrão. A poda usa apenas a regra já existente: existencial verdadeiro ou universal falso, ou verdade constante da fibra demonstrada pelo motor parcial. Nenhuma decisão do controlador estabelece verdade algébrica.

## Propriedade de preservação condicional

Considere uma execução que não excede os limites algébricos. No nível k, a permutação dos fatores deixa invariantes os conjuntos de truncações, pares distintos, subresultantes e fatores inferiores gerados. A deduplicação por pares preserva a cobertura das obrigações. Indução descendente em k estabelece a mesma projeção canônica. Em levantamento, as células de cada pilha são as mesmas; permutar a visita preserva disjunções existenciais e conjunções universais. A interrupção da visita por um filho decisivo preserva o valor da combinação quantificada. Indução ascendente na árvore, sob a correção do motor CAD original, estabelece a preservação semântica. Essa argumentação não prova a correção do teorema de projeção original de forma independente. Sob limites finitos, ordens distintas podem terminar diferentemente (`unknown` versus conclusão); o contrato nunca promove uma execução interrompida a uma conclusão.

## Custo e replay

`max_queries` (0 a 10000) limita a quantidade de aquisições em todo o trabalho, não por fibra. Cada aquisição debita uma unidade do contador abstrato `max_work` antes da leitura; se o débito exceder o limite, a execução retorna `unknown`. A unidade não mede tempo, memória, custo real de isolamento nem custo exato da extração de graus. `projection` e `lifting` podem ser desabilitados separadamente. Sem orçamento ou com aquisição desabilitada, volta à ordem canônica de projeção e `zero_first` de levantamento. Um orçamento zero reproduz os certificados e sumários da CAD parcial padrão (exceto os metadados novos).

A política é determinística e não treinada. As escolhas são não antecipativas: dependem só do estado computacional disponível, não de resultados de operações futuras. O registro contém fase, nível, observações, ação e contador de trabalho; o certificado contém a decomposição CAD e a trilha de aquisição. Em `unknown` a decomposição não é apresentada como certificada. `verify_internal_cad` reconstrói a execução e compara exatamente os registros e o sumário, e é chamado pelo verificador central. Trata-se de replay independente dos registros fornecidos, mas utilizando o mesmo algoritmo, não de uma formalização independente em Lean ou um segundo CAD independente. O controle com CAD integral usa o motor de projeção compartilhado.

## Interface

```python
from mobs.internal_cad_acquisition import internal_cad_eliminate, verify_internal_cad
job = internal_cad_eliminate(dimension=1, formula={'op':'true'}, max_queries=8)
report = verify_internal_cad(job)
```

```bash
python -m mobs.cli internal-cad examples/internal_cad_acquisition.json --out /tmp/internal.json
python -m mobs.verify /tmp/internal.json
python -m unittest discover -s tests -p 'test_internal_cad_acquisition.py' -v
```

## Evidência

23 trabalhos de referência adicionados, dos quais 21 conclusivos e dois explicitamente inconclusivos por limites de células/trabalho. Os 17 testes específicos incluem 14 comparações com CAD integral, igualdade da fórmula, verdade e conjunto de projeção, fallback, limites e adulterações. O arquivo `release/artifacts/reports/internal_cad_comparison.json` compara 23 controles com CAD parcial `zero_first`, incluindo configurações repetidas de uma mesma fórmula. Nos 21 pares conclusivos, a redução no número de células não implica economia de trabalho: a aquisição tem sobrecarga. Esses controles não são amostra independente nem teste de superioridade em tempo de execução. Não há garantia de melhora nem otimização minimax da política interna. Próximas etapas: custos medidos de aquisição, seleção de consultas individuais, checkpoints e retomada, instrumentação equacional/local, treinamento de políticas e avaliação prospectiva independente.
