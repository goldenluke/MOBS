# MOBS 1.6.3 — Restrição isolada de custo esperado

## 1. Contrato

Em uma árvore finita de aquisição e controle, com estado oculto variável, alvos g e escalas positivas s, sejam R_i(pi) a perda absoluta terminal esperada e C_i(pi) o custo total esperado, condicionados ao cenário inicial i. O problema é

    V(B) = inf_pi max_i R_i(pi), sujeito a C_i(pi) <= B_i para todo i.

O orçamento é um vetor racional não negativo ou um escalar replicado. Não se usa penalização gamma no objetivo. `path_budget` é opcional e, se especificado, poda todas as trajetórias estruturais acima desse limite antes de otimizar. Ausência de `path_budget` não elimina a limitação de profundidade da árvore. A expectativa integra a aleatorização privada da política e as transições/observações; não é uma média entre cenários iniciais. Não há garantia de limite por trajetória, de probabilidade de excedência ou de custo de cauda (CVaR). Um limite esperado zero, com custos não negativos, implica custo zero quase certamente em cada cenário, mas não necessariamente em ramos estruturalmente impossíveis.

Para horizonte infinito homogêneo com desconto b em [0,1), a estimativa e aquisição precedem a próxima transição. R_i=E_i sum_{t>=0} b^t loss_t e C_i=E_i sum_{t>=0} b^t cost_t. A mesma restrição vale para o custo descontado, não para o custo total sem desconto. A política superior usa prefixo de comprimento H e controlador de memória finita; o limite inferior vale para toda política admissível de histórico observável. Os contratos de 1.6.1 e 1.6.2 permanecem separados e inalterados.

## 2. Convexidade e monotonicidade

Uma mistura privada de duas políticas, escolhida antes de qualquer observação, mistura seus vetores (R,C) linearmente. Em árvore finita com recordação perfeita a mistura é representável por pesos de realização e por uma política comportamental equivalente. Se B <= B' componente a componente, V(B') <= V(B). Se as políticas pi,pi' são factíveis para B,B', sua mistura de peso theta é factível para theta B+(1-theta) B', e max_i do vetor de riscos misturados é no máximo theta max_i R_i(pi)+(1-theta)max_i R_i(pi'). Logo V é convexa no domínio factível, também no caso infinito quando misturas privadas são admitidas (usar políticas epsilon-ótimas). Para árvore finita, basta estimar em alvos observáveis como valores de decisão: entre dois alvos a perda é afim para cada estado e uma mistura dos extremos reproduz o vetor de perdas. Truncar ao intervalo dos alvos nunca piora perdas. Há um LP finito e a fronteira é poliédrica no domínio factível. Não se conclui que a fronteira para políticas determinísticas seja convexa.

## 3. Forma de sequência

Para cada nó h e escolha j, a variável y_hj é a probabilidade de realização das decisões privadas até essa escolha, sem incluir probabilidades dos resultados. Na raiz a soma é 1. Em um filho, a soma das escolhas é igual à soma dos pesos das escolhas parentais que conduzem a esse filho. Cada cenário i tem um vetor de massas q_i(h) calculado com as matrizes conjuntas condicionais, sem probabilidades da política. Assim R_i e C_i são formas lineares nos pesos. No modelo infinito, as escolhas terminais são controladores avaliados por (I-bP)^(-1) tanto para perdas quanto para custos. As contribuições são descontadas no instante correto.

O LP minimiza U, com R_i <= U, C_i <= B_i e conservação de fluxo. Os pesos são convertidos em probabilidades comportamentais locais. HiGHS propõe soluções em ponto flutuante; o programa tenta reconstrução racional, inclusive por equações ativas de suporte limitado. Nenhuma solução é aceita sem verificar a viabilidade exata de todos os custos. Se a reconstrução de um incumbente factível falhar, pode ser retornado `unresolved`, com limite inferior e sem limite superior; não se presume inviabilidade.

## 4. Certificado dual: dois vetores de massas

Para lambda no simplex dos cenários, mu >= 0 independente de lambda, defina

    D(lambda,mu;B) = inf_pi [sum_i lambda_i R_i(pi) + sum_i mu_i C_i(pi)] - sum_i mu_i B_i.

Para qualquer política factível, o termo de custo líquido é <= 0 e a média ponderada de riscos é <= ao risco máximo. Portanto D <= V. No caso finito factível, a dualidade do LP dá igualdade no máximo sobre lambda,mu; a prova computacional usa apenas a desigualdade fraca e a igualdade com incumbente quando obtida. Os multiplicadores mu são preços duais de recursos, não probabilidades e não necessariamente proporcionais a lambda. Para um orçamento alternativo B', o mesmo certificado dá V(B') >= D(lambda,mu;B)-mu.(B'-B); é uma cota, não uma promessa de benefício marginal global.

Propague massas de risco w= sum_i lambda_i q_i e massas de custo v=sum_i mu_i q_i separadamente. No caso finito, para uma escolha de parada d, o valor é sum_x w_x loss(x,d). Para aquisição a, é c(h,a) sum_x v_x + sum_o F(h,a,o,w M_o,v M_o). O mínimo entre escolhas legais é a recursão de Bellman. Subtrair mu.B na raiz fornece D. No caso infinito, o custo e a perda por etapa antecedem a transição, a recursão é descontada e a fronteira de H tem valor zero para a cota global, não o mínimo sobre o catálogo de controladores. Uma cota estrutural adicional vale para etapas t>=H>=1: a perda de recuperação por etapa é pelo menos delta, calculada com um oráculo que revela o estado anterior, e o custo é pelo menos c_min. Acrescenta-se b^H/(1-b) [delta sum(lambda)+c_min sum(mu)] à cota da raiz. A garantia é em expectativa sobre todos os resultados, não uma cota condicional para cada folha.

## 5. Certificação de inviabilidade

Seja a fase I min_pi max_i(C_i(pi)-B_i). Para qualquer mu no simplex, inf_pi sum_i mu_i C_i(pi)-mu.B é limite inferior da fase I. Se o limite racional for estritamente positivo, nenhum plano pode atender todos os limites. Para o modelo infinito, a cota usa truncamento e custo mínimo futuro; a inviabilidade do catálogo, sozinha, nunca é prova global. Para inviabilidade estrutural finita basta a poda do contrato; nenhum certificado de igualdade de risco é contado nesse caso. `infeasible` é distinto de `unresolved`.

## 6. Exemplos e resultados

Uma observação perfeita de custo 1 é opcional, com dois estados de alvos 0,1 e escalas unitárias. Adquirir com probabilidade B (0<=B<=1), e estimar 1/2 ao parar sem observar, dá custo esperado B em ambos os cenários e risco (1-B)/2. Sob prior uniforme, parar custa 1/2, adquirir custa o preço dual 1/2 e a cota após subtrair B/2 é (1-B)/2. Cinco pontos racionais foram certificados. Para B=1/2 e `path_budget=1/2`, adquirir é impossível e o risco ótimo é 1/2. Se a aquisição for obrigatória e o orçamento esperado for 1/2, a violação mínima é 1/2.

No controle assimétrico, com limite esperado (1/4,1/4), o ótimo é 7/20, com custos (1/4,1/8) e multiplicadores (1/5,0). Com limite (1/2,1/8), o ótimo e a política de referência são os mesmos, mas os multiplicadores são (0,2/5). A identidade do recurso limitante depende do contrato.

No controle infinito de estado fixo com revelação de custo 1, desconto 1/2 e orçamento esperado 1/2, uma política admissível revela com probabilidade 1/2 no início e usa memória gratuita depois. O risco acumulado é 3/4. O verificador geral produziu [1/2,3/4], [1/2,3/4], [5/8,3/4] para H=1,2,3. Não declara o ótimo global exato. No controle de aquisição obrigatória de custo 1 e desconto 1/2, custo total descontado é 2; orçamento 1 é inviável, com violação inferior certificada 1.

## 7. Reprodução e escopo

    python -m mobs run examples/expected_cost.json --out novo.json
    python -S -m mobs.verify novo.json
    python -m unittest discover -s tests -p test_expected.py -v

19 novos trabalhos: 13 ótimos exatos, 3 intervalos e 3 inviabilidades (2 por dual, 1 estrutural). 18 registros de certificados novos. 23 testes novos, incluindo enumeração de políticas puras para verificar Bellman, adulteração e caso deliberadamente sem incumbente. A referência acumulada possui 143 trabalhos, 1726 registros (1715 igualdades exatas, 9 intervalos e 2 provas duais de inviabilidade), 193 testes. As contagens incluem subproblemas relacionados, não experimentos independentes.

Limites herdados: árvore finita de até 12 estados, 30 cenários, 6 etapas e 2000 nós; infinito com até 8 estados, 8 ações, 8 resultados por ação, 24 etapas e 3000 nós, sujeito ao produto dimensional; controladores de memória finita de até 8 estados de memória e 48 estados produto. O LP pode não fechar e a reconstrução ativa tem limite de 900 variáveis de suporte. O verificador é independente do solucionador, usa apenas biblioteca padrão, mas compartilha contratos de entrada; não constitui formalização Lean ou revisão externa. Não se implementam custo médio sem desconto, restrições probabilísticas, CVaR, incerteza dos kernels nem comparação não adaptativa automática nesta extensão. A prova de convexidade refere-se ao valor matemático, não garante que uma execução limitada do algoritmo atinja esse valor.
