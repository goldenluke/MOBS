# CAD parcial de alta eficiência — MOBS 1.6.54

## Escopo

Eliminação de quantificadores sobre os reais para fórmulas booleanas polinomiais racionais em forma prenexa, com variáveis livres e blocos existenciais/universais. A extensão usa o operador de projeção conservador da CAD 1.6.49 (coeficientes, truncações, derivadas e PSCs). A economia principal vem do levantamento parcial, não de um novo operador de projeção reduzida. Trata-se de uma implementação de ideias clássicas de CAD parcial, não de uma reivindicação de novidade do método. Collins e Hong, *Partial Cylindrical Algebraic Decomposition for Quantifier Elimination*, JSC 12(3), 299–328, 1991, https://www.sciencedirect.com/science/article/pii/S0747717108801526.

## 1. Contrato e invariância

Fixe uma ordem x=(y,z), com y livre e z quantificado. A projeção integral dos átomos relevantes produz níveis P_k. Por invariância de sinal, um átomo cujo maior índice de variável é <= k é constante sobre cada célula de base C de R^k. Os polinômios originais são produtos de fatores projetados, logo seus sinais também são constantes. A propriedade de delineabilidade é herdada da CAD integral, inclusive nas quedas de grau e nulificações; nenhum resultado exige regularidade adicional. A implementação conserva a representação exata das amostras, o isolamento racional e a filtragem de conjugados do módulo anterior.

## 2. Poda booleana

Para cada átomo dependente apenas de coordenadas já levantadas, avalia-se seu sinal exatamente. Para os demais, atribui-se `None` (desconhecido). As operações seguem a lógica forte de Kleene: ¬?=?, falso ∧ ?=falso, verdadeiro ∨ ?=verdadeiro; implicação é ¬a∨b. Se a avaliação parcial é verdadeira ou falsa, toda extensão de valores dos átomos desconhecidos tem essa mesma avaliação. Prova: indução estrutural sobre a fórmula. Isso implica constância da fórmula sobre C×R^(n-k), e portanto constância da fórmula residual quantificada, pois R é não vazio. Para preservar a descrição semialgébrica das variáveis livres, somente se encerra uma fibra quando k>=m, sendo m o número de coordenadas livres. A simplificação de constantes antes da projeção elimina átomos de ramos logicamente mortos; não se omitem polinômios ativos.

## 3. Poda de quantificadores

A pilha completa sobre C contém 2r+1 setores/seções, para r raízes distintas da união das especializações não nulas. A verdade residual é constante sobre cada filho, por indução regressiva na CAD. Para ∃, um único filho verdadeiro basta; se nenhum é verdadeiro, todos os filhos precisam ser verificados. Para ∀, um único filho falso basta; se nenhum é falso, todos os filhos precisam ser verificados. Não é necessário gerar amostras ou levantar descendentes de irmãos dispensáveis. As raízes da pilha visitada são calculadas integralmente. A lista de índices visitados e as raízes são registradas no certificado.

Teorema: sob as hipóteses da CAD integral, uma execução parcial terminada retorna a mesma verdade ou a mesma descrição semialgébrica (até equivalência) que o levantamento integral. Prova: as podas booleanas seguem da constância, as quantificadas da disjunção/conjunção sobre cobertura integral; todos os níveis livres são cobertos em ordem canônica; indução sobre o número de coordenadas restantes. O caso base é avaliação exata de átomos. Na construção da fórmula final, usam-se as assinaturas de sinais das células livres verdadeiras. A propriedade de unicidade das assinaturas é conferida como na CAD integral.

## 4. Heurísticas seguras

`strategy=ordered`: ordem geométrica; `sections_first`: prioriza raízes; `zero_first`: prioriza a seção/setor contendo zero, depois seções. Elas só afetam a ordem de visita em níveis quantificados. As amostras de setores são geradas sob demanda. `ordering=sparse_first` usa peso sintático de grau, suporte e número de termos para posicionar coordenadas dentro de cada bloco homogêneo; não altera a ordem das variáveis livres nem atravessa uma alternância de quantificadores. A comutação dentro do bloco preserva a fórmula. `pruning=False` desativa as duas podas de levantamento para controle; a simplificação constante permanece ativa. Caches de fatores, raízes, sinais, intervalos e corpos algébricos são os do motor integral. Não se promete uma ordem ótima nem ganho de tempo para toda entrada.

## 5. Otimização e perfis

`partial_cad_optimize` usa a redução afim exata anterior e projeta o conjunto de valores de uma função polinomial. `partial_cad_quantified_optimum` recebe uma relação de limiares e mantém uma variável livre. Todas as seções e setores da reta livre são visitados em ordem crescente. O primeiro/último componente verdadeiro determina ínfimo/supremo; uma seção verdadeira na extremidade prova atingimento, enquanto um setor aberto adjacente indica não atingimento. Sem fronteira finita, o extremo é ilimitado; sem célula verdadeira, o conjunto é vazio. `partial_cad_profile` decide todas as subfamílias (até sete restrições), sem converter `unknown` em compatibilidade ou incompatibilidade.

Integração: consultas semialgébricas já compiladas pelos módulos causal, kernel racional e síntese podem ser encaminhadas para a rota parcial explicitamente usando `partial_cad_eliminate(**query)` ou `partial_cad_quantified_optimum` com a variável livre do limiar e os blocos correspondentes. Não houve troca silenciosa dos verificadores históricos nem alteração de seus certificados.

## 6. Certificados

O objeto guarda ordem, projeção, células visitadas, amostras algébricas, sinais, verdades, raízes das pilhas e justificativas de poda. `verify_job` recompila a entrada e reproduz exatamente essa construção. Alterar raízes, sinais, fórmula, índices de filhos ou poda invalida a reprodução. Não depende de Z3; depende de SymPy e do núcleo CAD anterior. É um certificado por reprodução determinística, não uma prova formal independente em Lean. `unknown` após limite de trabalho/células/projeção não possui certificado de verdade. O limite de células conta somente as construídas; os custos da projeção e isolamento continuam sujeitos aos limites anteriores.

## 7. Evidência

`tools/partial_cad_validation.py` compara 18 controles com a CAD integral anterior. Todos coincidiram em verdade, fórmula, status e/ou valor/atingimento conforme aplicável; 3357 células integrais versus 456 parciais (86,42% menos). Obstrução coletiva: 2715 versus 117 (95,69% menos), mesmo valor algébrico 1−sqrt(3)/2. Os tempos medidos são descritivos, uma execução por método, não uma avaliação estatística de desempenho. O custo de projeção permaneceu igual nesses controles não constantes. O controle de 7 variáveis com contradição na primeira coordenada visita 3 células, sem levantar as demais. Um controle constante termina sem nenhuma célula nem polinômio projetado. Os 30 trabalhos novos incluem uma interrupção deliberada. 38 testes específicos aprovados.

## 8. Limites e reprodutibilidade

Até 12 coordenadas, opções `max_cells`, `max_projection`, `max_degree`, `max_terms`, `max_matrix`, `max_work` herdadas. Projeção completa ainda pode ser proibitiva; CAD parcial não elimina o pior caso duplamente exponencial. Não implementa CAD local, projeção reduzida por restrições equacionais, covering incremental, propagação por intervalos, paralelização ou Lean. A regressão acumulada de 2203 testes da base não foi repetida nesta versão; os relatórios e trabalhos históricos foram preservados byte a byte quanto aos objetos JSON. Novos trabalhos reproduzidos pelo fonte e wheel, 10 exemplos CLI aprovados. Instalar `.[cad]` e executar `python -m unittest discover -s tests -p test_partial_cad.py`, `python -m mobs.verify release/artifacts/reports/partial_cad_reference.json`, `python -m tools.partial_cad_validation`, `python -m mobs run examples/partial_cad.json --out result.json`, `python -m mobs.verify result.json`, `sha256sum -c SHA256SUMS`.
