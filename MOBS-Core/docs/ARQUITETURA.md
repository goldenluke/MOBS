# Arquitetura e separação de responsabilidades

O núcleo é independente de domínio. As entradas são objetos matemáticos finitos; nenhum significado aplicado é pressuposto.

| Componente | Contrato |
| --- | --- |
| core | risco escalar, escalas e certificados primal–dual |
| common | modelo, composição estocástica, agregação de perfis e cotas estatísticas |
| engine | auditoria, fases, capacidade, amostragem, transferência e triagem |
| verify | validação racional de certificados e agregados |
| scenarios | dez famílias abstratas de kernels e duas grades de parâmetros |
| protocol / cli | importação, serialização, comandos e manifestos |

A revisão 1.0.1 mantém os contratos de cálculo e o esquema JSON 1.0, substitui os geradores específicos por construções abstratas e regenera todos os artefatos de referência. Os documentos e distribuições anteriores permanecem separados e inalterados. A revisão não reivindica autoria nova para componentes já existentes.

## Extensão 1.1.0

`experiments` propõe kernels de aquisição, cotas robustas e desenhos de orçamento; `verify_experiments` verifica por aritmética exata sem importar gerador nem solucionador. Contratos legados preservados; o esquema recebe três tipos adicionais. As famílias de referência são abstratas.

## Extensão 1.2.0
`vector_contract.py` valida perdas poliédricas; `vector.py` propõe soluções LP e constrói decomposições; `verify_vector.py` verifica racionalmente os certificados sem importar o solver. `vector` e `hypergraph` são novos tipos do protocolo existente.

## Extensão 1.3.0
`combinatorial_contract` define o espaço discreto e orçamento; `combinatorial` propõe cortes por priors e resolve mestre enumerativo exato; `verify_combinatorial` reconstitui cada transformação e corte independentemente do solver; `combinatorial_benchmark` fornece controles abstratos. O tipo `combinatorial` estende o protocolo sem alterar os tipos anteriores.

## Capacidade global (1.4)

`global_contract.py` define o LP racional e as provas estruturais; `global_capacity.py` propõe candidatos, duais e árvore; `verify_global.py` verifica a cobertura e os limites, sem bibliotecas numéricas. O tipo `global_capacity` é uma extensão do tipo legado `capacity`, que permanece um catálogo.

## Dinâmica e topologia (1.5)

`topology_contract.py` define faces, fechamento monótono e estabilidade; `topology.py` propõe certificados de regret e reduz fronteiras; `verify_topology.py` verifica os LP por aritmética racional e calcula multiplicidades persistentes por postos de inclusões em homologia, sem importar o gerador. `topology_benchmark.py` contém controles abstratos. O tipo `topology` estende o protocolo preservando os anteriores.

## Aquisição adaptativa (1.6)

`adaptive_contract.py` valida a árvore de kernels condicionais, poda por orçamento duro e reconstrói sequências fixas. `adaptive.py` propõe estratégias por LP de pesos de realização. `verify_adaptive.py` recompõe perdas por propagação de massa e o limite inferior por Bellman em aritmética racional, sem importar o LP. `adaptive_benchmark.py` contém controles abstratos. O novo tipo `adaptive` preserva todos os tipos anteriores.

## Estado oculto variável (1.6.1)

`dynamic_contract` valida matrizes conjuntas por resultado, cenários iniciais e orçamento, e constrói árvores de comparação. `dynamic` propõe políticas por forma de sequência propagando massas de estados por cenário. `verify_dynamic` avalia políticas por recursão de valores condicionais e verifica limites Bayes por Bellman com massas não normalizadas. O tipo `dynamic` é aditivo, sem alteração da semântica do tipo `adaptive`.

## Horizonte infinito descontado (1.6.2)

`infinite_contract.py` normaliza os kernels homogêneos e controladores de memória finita. `infinite.py` propõe políticas prefixo-cauda com dois LPs em forma de sequência. `verify_infinite.py` resolve a cauda infinita racionalmente, verifica a política e calcula o limite inferior global por Bellman truncado e cota uniforme de perda futura. `infinite_benchmark.py` registra controles exatos e intervalares. Ver `HORIZONTE_INFINITO.md`.

## Custo esperado isolado (1.6.3)

`expected_contract.py` constrói contratos de árvore finita e prefixo-cauda descontado; `expected.py` propõe soluções do LP com restrições de recursos por cenário; `verify_expected.py` recompõe perdas, custos, limites por Bellman com massas separadas e prova de inviabilidade. Os tipos novos preservam a semântica dos legados. Ver `CUSTO_ESPERADO.md`.

## Perfis cardinais adaptativos (1.6.4)

`profile_contract.py`: restrição canônica de cenários sem eliminar estados ocultos. `adaptive_profile.py`: composição dos solucionadores anteriores. `verify_profile.py`: verificação das subfamílias, transferência dual e por inclusão, ordens e diferenças certificadas. `profile_benchmark.py`: controles abstratos. Ver `PERFIS_ADAPTATIVOS.md`.

A revisão 1.6.7 acrescenta `conditional_contract` (classes de ambiguidade,
contrato estrutural, mestres em blocos), `conditional` (separação adversarial)
e `verify_conditional` (Bellman robusto, cotas TV, perfis e checagem dos
certificados). Reutiliza os decodificadores poliédricos de 1.6.6 e o mestre
sequencial de custo esperado, preservando os tipos de trabalho anteriores.
