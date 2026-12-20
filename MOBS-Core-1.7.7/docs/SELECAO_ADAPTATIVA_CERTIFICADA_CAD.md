# Seleção adaptativa certificada de rotas CAD — MOBS Core 1.6.58

## 1. Objetivo, domínio e escopo

A decisão semialgébrica exata pode ser realizada por diferentes algoritmos que possuem perfis de custo muito distintos. A escolha de uma rota computacional não deve alterar o significado de uma fórmula, a classe de mecanismos, a ordem de seus quantificadores ou o conjunto de valores factíveis. Esta extensão implementa um portfólio determinístico de quatro rotas já existentes no MOBS: CAD integral, parcial, equacional e local. Não implementa um motor de Cylindrical Algebraic Covering (CAC) incremental, nem substitui os contratos históricos.

Entrada: fórmula prenexa sobre os reais, com matriz booleana de condições de sinal de polinômios racionais, até 12 coordenadas, lista ordenada de coordenadas livres e prefixo de blocos existenciais/universais. A otimização admite função objetivo polinomial racional ou uma fórmula quantificada com coordenada de valor livre. Perfis categóricos admitem até sete restrições. Os módulos de aritmética algébrica dos solucionadores utilizam SymPy 1.14.0. O novo portfólio não chama Z3; os trabalhos históricos continuam utilizando suas próprias dependências.

O objetivo não é demonstrar que a seleção é globalmente ótima em tempo de execução. É adaptar a execução à estrutura da fórmula e aos resultados inconclusivos das tentativas, mantendo a correção de cada resultado conclusivo.

## 2. Contrato abstrato

Escreva $F(x)=Q_1y_1\dots Q_my_m\,\varphi(x,y)$, com $x$ livre. Para uma rota $a\in\mathcal A=\{I,P,E,L\}$ e um orçamento $B$, a execução devolve

$$A_a(F,B)\in\{(\Psi,C),\bot\},$$

onde $\bot$ representa `unknown`, e $C$ é um certificado de que $\Psi$ é uma fórmula sem quantificadores equivalente a $F$. Se não há coordenadas livres, $\Psi$ é uma constante booleana. Não há interpretação de $\bot$ como falso ou verdadeiro.

| Rota | Garantia utilizada | Situações motivadoras |
| --- | --- | --- |
| Integral | Projeção conservadora e levantamento integral | Domínio pequeno, sem quantificadores ou fórmula constante |
| Parcial | Projeção conservadora e poda de fibras justificadas | Fórmulas acopladas sem equação designada |
| Equacional | Projeção reduzida e seções da equação obrigatória | Guarda equacional no quantificador interno |
| Local | Identidades lógicas, localização e subprojeções exatas | Componentes separáveis, guardas, disjunções, variáveis vacuamente vinculadas |

As justificativas das quatro rotas são as dos documentos `ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md`, `CAD_PARCIAL_ALTA_EFICIENCIA.md`, `PROJECAO_REDUZIDA_RESTRICOES_EQUACIONAIS.md` e `CAD_LOCAL_PROJECAO_SOB_DEMANDA.md`. A correção da extensão é relativa à correção desses motores e da aritmética simbólica subjacente.

## 3. Características estruturais exatas

Todas as características são extraídas da representação polinomial original, não de uma aproximação numérica. A função `features` registra dimensão, quantidade de variáveis livres e vinculadas, variáveis ativas, quantidade de átomos e termos, grau total máximo, conectivos disjuntivos/conjuntivos, alternâncias de quantificador, átomos restritos a coordenadas livres e variáveis vinculadas ausentes da matriz.

Para os componentes, usa-se o grafo de incidência dos suportes polinomiais **restritos a coordenadas vinculadas**. Duas variáveis vinculadas são ligadas se aparecem em um mesmo átomo. O fecho transitivo determina os componentes. Compartilhamento de parâmetros livres não une componentes por si só. Isso é apenas uma característica para seleção: a rota local é quem verifica a admissibilidade de cada decomposição lógica. A seleção não conclui independência causal ou estatística.

A presença de uma equação obrigatória é determinada pela função `guards` da CAD equacional, após a ordenação segura. No último quantificador existencial, procura-se uma equação implicada pela verdade da matriz; no universal, uma equação implicada por sua falsidade. Exige-se dependência da coordenada eliminada. A característica `guard_degree` guarda o menor grau total das guardas encontradas. Uma ausência sintática não demonstra que nenhuma equação obrigatória existe.

A ordem das coordenadas livres permanece inalterada. A opção `ordering="sparse_first"` pode trocar coordenadas exclusivamente dentro de blocos homogêneos de quantificadores, conforme o contrato parcial/equacional; as rotas integral e local preservam suas próprias ordens. Nenhum rearranjo altera a alternância de quantificadores.

## 4. Política de seleção implementada

Para o modo padrão `selection="adaptive"`:

1. Se a dimensão é um, não há quantificadores ou não há átomos, a ordem inicial prioriza a integral.
2. Se há componentes vinculados separáveis, variáveis vacuamente vinculadas ou disjunções associadas a guardas livres / várias condições, a local é priorizada.
3. Caso contrário, se existe guarda equacional sintática interna, a equacional é priorizada.
4. Nos demais casos, a parcial é priorizada.
5. A ordem contém somente as rotas permitidas na lista `routes`.

Após cada `unknown`, a ordem das rotas ainda não tentadas na etapa é atualizada. Limites de projeção, grau, coeficientes, matriz ou norma favorecem a localização e a redução equacional; limites de células e trabalho favorecem a poda e as seções equacionais; falhas locais e equacionais podem devolver a prioridade às rotas conservadoras. O desempate é determinístico. A lista explícita `selection="ordered"` desativa essa reordenação e fornece um controle comparativo reproduzível.

Essas regras não são inferências sobre a verdade de $F$. Em particular, mesmo uma escolha deliberadamente ruim não autoriza nenhuma conclusão sem o respectivo certificado. Não foi treinado um modelo de aprendizagem de máquina, nem adotada uma corrida baseada em tempos de parede.

## 5. Escalonamento de orçamentos

O parâmetro `budget_divisors` é uma lista estritamente decrescente de inteiros positivos (padrão `[4,1]`). Para cada divisor $d$, as cotas de células, quantidade de polinômios de projeção e trabalho são substituídas por $\max(1,\lfloor B_j/d\rfloor)$. As cotas estruturais de grau, matriz e termos permanecem as da consulta. O limite `max_attempts` (padrão 8, máximo 32) controla o número total de tentativas. Pares repetidos (rota, limites) são descartados.

Uma fase tenta cada rota autorizada no máximo uma vez. Só se a fase não conclui, passa-se à próxima, com orçamento maior. O algoritmo aceita a primeira tentativa conclusiva. O modo `ordered` também respeita essa escalada. O resultado contém o traço de todas as tentativas realmente realizadas.

**Importante:** os limites são os limites operacionais de cada execução CAD, não uma cota estrita de tempo, memória ou células totais de todo o portfólio. Uma tentativa local pode realizar diversas projeções, cada uma com seus limites, e uma otimização local pode exigir uma decomposição unidimensional adicional. Os limites locais (`max_subproblems`, `max_regions`, `max_clauses`, `max_nodes`) são também configuráveis. O fallback externo das rotas equacional e local é desativado no portfólio para que a troca seja explícita; subprojeções internas da rota local ainda podem utilizar seu fallback conservador conforme seu contrato. Não se reivindica complexidade menor no pior caso. As métricas reportadas podem omitir trabalho/células de tentativas abortadas.

### Teorema 1 — correção independente da escolha

Suponha que cada rota aceita satisfaça seu contrato de correção. Se o portfólio retorna $(\Psi,C)$ pela rota $a$, o certificado corresponde à execução sobre a **mesma fórmula e o mesmo prefixo**, com limites possivelmente menores. A equivalência $F\iff\Psi$ decorre do contrato de $a$. Nenhum resultado inconclusivo anterior é usado como premissa. Logo, a política de seleção não pode introduzir erro lógico adicional, independentemente de sua qualidade preditiva.

A prova é direta pela escolha da primeira tentativa conclusiva. O verificador recompõe a sequência inteira, de modo que alterações no orçamento, na escolha de rota, na fórmula, no resultado ou na prova são detectadas pela comparação canônica. Não é uma prova formal em Lean da correção dos quatro motores.

### Teorema 2 — cobertura condicional

Se `max_attempts` permite executar toda a lista de fases e rotas e uma delas conclui com seus respectivos limites, o portfólio conclui nessa tentativa ou antes. A ordem adaptativa não elimina rotas autorizadas dentro da fase. Se todas as fases falham, retorna `unknown`. Esta proposição não afirma que qualquer fórmula será decidida com limites finitos. Com uma única fase de limites completos, o portfólio pode custar a soma de várias tentativas, em vez do custo de uma única rota. Não há garantia de ser tão rápido quanto um oráculo que conhece a rota mais barata.

### Teorema 3 — otimização por eliminação

Para $V(z)=\exists y[F(y)\land z=f(y)]$, a eliminação exata determina o conjunto de valores atingíveis. Uma CAD com uma coordenada livre ordena os intervalos e pontos verdadeiros; sua extremidade inferior/superior dá o ínfimo/supremo. Se a extremidade é uma seção verdadeira, há atingimento; se é a fronteira de um setor verdadeiro e não pertence ao conjunto, não há atingimento. Se o setor se estende até infinito na direção procurada, o objetivo é ilimitado; se não existe célula verdadeira, o domínio é inviável. As rotas que possuem a decomposição final reutilizam as suas células livres; a local compila sua fórmula resultante em uma CAD unidimensional exata. Se esta última etapa não conclui, o portfólio tenta outra rota, sem apresentar um extremo não certificado.

### Teorema 4 — perfil cardinal

Para uma família finita de restrições $F_i$ e um domínio $D$, o perfil categórico usa a consulta $\exists x[D(x)\land\bigwedge_{i\in J}F_i(x)]$ para cada subfamília não vazia $J$. Uma subfamília inviável prova a incompatibilidade do nível de sua cardinalidade; todas as subfamílias factíveis provam a compatibilidade daquele nível. Em qualquer outro caso, o nível é `unknown`. A ordem crítica só é declarada se todos os níveis anteriores foram provados compatíveis. A rota pode variar por subfamília.

## 6. Certificado, verificador e interfaces

`mobs.adaptive_cad_contract.compute` recebe o modelo, revalida a configuração, recompila a eliminação quando a entrada é uma otimização, extrai as características, escolhe a ordem e executa as tentativas. Cada tentativa guarda limites, rota, divisor, estado, motivo de falha, métricas disponíveis, relatório de eliminação, prova e eventual prova de extremidade. Um resultado conclusivo conta como um registro exato; tentativas falhas não são contadas como certificações adicionais. Para perfis, a contagem é por subfamília. `verify_job` reproduz deterministicamente a execução e compara a serialização canônica de conclusão e certificado. O traço reproduzível não é uma prova da optimalidade computacional da seleção.

Interfaces públicas:

```python
from mobs.adaptive_cad import (
    adaptive_cad_eliminate, adaptive_cad_optimize,
    adaptive_cad_quantified_optimum, adaptive_cad_profile,
)
from mobs.exact_real_benchmark import audit_problem
from mobs.verify import verify_job

domain, objective = audit_problem()
job = adaptive_cad_optimize(3, domain, objective)
r = verify_job(job)
assert r['value'] == {'polynomial': [1,-8,4], 'root': 1}
assert r['attainment'] == 'attained'
print(r['selected_route'], r['attempts'])
```

Uma falha de configuração ou entrada inválida é rejeitada; não é convertida em `unknown` sem explicação. `unknown` é o estado de esgotamento dos limites implementados. Os limites não são um mecanismo geral de isolamento de falhas do processo ou de dependências externas.

## 7. Avaliação reproduzível

`tools/adaptive_cad_validation.py` avalia 24 controles sintéticos com limites declarados comuns por tentativa (até 300 células, 80 polinômios projetados e 100.000 unidades de trabalho, salvo limites específicos do controle). Cada consulta é executada pelo seletor e pelas quatro rotas isoladas. A equacional isolada tem fallback externo desativado, logo pode retornar `unknown` por ausência de guarda ou nulificação, e não deve ser confundida com a interface equacional histórica cujo fallback padrão é ativo. A CAD local isolada pode usar múltiplas subprojeções. As fórmulas livres são comparadas mediante refutação exata de sua diferença simétrica (XOR) pela CAD parcial; extremos são comparados por representação algébrica e atingimento; consultas fechadas por seu Booleano.

Resultado observado: 24/24 controles decididos pelo seletor, 83 concordâncias exatas entre 96 comparações, zero divergências e 13 comparações inconclusivas. Rotas isoladas: integral 21/24, parcial 23/24, equacional 15/24, local 24/24. O seletor escolheu integral em 4, parcial em 3, equacional em 12 e local em 5 controles. A local igualou a cobertura do portfólio; não se demonstra vantagem geral de tempo ou cobertura. Os tempos são descritivos, dependem da máquina e da carga, e não formam uma comparação de orçamento total fixo. O script não usa os resultados de validação para treinar o seletor.

Controles de interesse: torre irracional com limite de 12 células (integral inconclusiva, parcial conclusiva); nulificação (equacional inconclusiva, parcial conclusiva); rota equacional sem guarda (fallback do portfólio); cap de subproblemas locais (fallback parcial); escalada de 16 para 1; esgotamento de todas as rotas; limite deliberado de uma tentativa. A obstrução coletiva é identificada exatamente como a primeira raiz real de $4t^2-8t+1$, sem candidato fornecido.

A extensão adiciona 40 trabalhos à referência, com 46 registros de certificação, 44 exatos. Os dois resultados inconclusivos são controles deliberadamente restritos. Foram aprovados 46 testes novos e 235 testes CAD (189 anteriores + 46 novos). A regressão histórica completa não foi repetida nesta versão. Os 1.462 trabalhos anteriores e seus relatórios esperados permanecem idênticos. A referência integral de 1.502 trabalhos foi reproduzida pelo código-fonte e pelo wheel, com relatórios idênticos byte a byte. Os nove exemplos CLI geram 15 registros, 14 exatos; o inconclusivo é proposital.

## 8. Limitações e extensão futura

Não há treinamento estatístico, garantia de rota de custo mínimo, execução concorrente com cancelamento, checkpoint de levantamentos, reuso de projeção entre rotas, propagação certificada de intervalos, CAC incremental, seleção de ordem ótima de variáveis ou formalização em Lean. Não se atribui prioridade científica à arquitetura sem revisão externa. As técnicas precedentes mantêm seus próprios contratos e hipóteses. Uma próxima etapa pode comparar estratégias sob um orçamento total comum, obter dados de desempenho independentes, permitir compartilhamento seguro de certificados intermediários e estabelecer provas formais do mecanismo de roteamento.

## Referências de contexto

- England, M.; Florescu, D. *Comparing machine learning models to choose the variable ordering for cylindrical algebraic decomposition* (2019), estudo de escolha de configuração algorítmica.
- England et al. *Using Machine Learning to Improve Cylindrical Algebraic Decomposition*. DOI: [10.1007/s11786-019-00394-8](https://doi.org/10.1007/s11786-019-00394-8).
- England, M. et al. *Lessons on Datasets and Paradigms in Machine Learning for Symbolic Computation: A Case Study on CAD*. DOI: [10.1007/s11786-024-00591-0](https://doi.org/10.1007/s11786-024-00591-0).
- England, M.; Bradford, R.; Davenport, J. H. *Cylindrical algebraic decomposition with equational constraints*. DOI: [10.1016/j.jsc.2019.07.019](https://doi.org/10.1016/j.jsc.2019.07.019).

Essas referências contextualizam seleção e projeção reduzida; os resultados quantitativos desta extensão provêm dos controles distribuídos, não da literatura citada.
