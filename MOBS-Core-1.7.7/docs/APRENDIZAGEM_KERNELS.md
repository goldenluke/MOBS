# Aprendizagem de kernels desconhecidos — MOBS 1.6.11

## Escopo e contrato

Processo homogêneo finito com kernel conjunto M_a(x;o,y), estado de origem x,
ação a, observação o e estado de destino y. Alvos escalares, escalas e custos
conhecidos. Duas formas de treinamento, distintas e complementares:

* `learn_kernel`: transições rotuladas (origem e destino observados durante a
  coleta), distribuição de cada linha desconhecida. O estado pode permanecer
  oculto na fase de decisão. Não é estimação geral de modelos ocultos.
* `learn_catalog`: estados ocultos durante a coleta, catálogo finito de modelos
  candidatos conhecidos, um modelo verdadeiro persistente, distribuição de
  reinício conhecida. Somente as ações e observações são necessárias.

O planejamento opcional usa uma nova trajetória, com cenários iniciais
especificados independentemente do log. Não usa a crença posterior do último
estado do treinamento. Os certificados são condicionais às hipóteses do modelo e
à cobertura estatística: não são provas determinísticas de inclusão do kernel
verdadeiro a partir de uma amostra. Não há estimação de alvos nem validação
empírica das hipóteses de estacionariedade ou do catálogo.

## 1. Estimação por linhas, com cobertura simultânea

Sejam R o número de pares (a,x), m_a=|O_a| |X|, e N_ax o número de visitas
à linha. A estimativa empírica é p_hat(o,y)=C_ax(o,y)/N_ax. Para N=0,
usa-se o centro uniforme e raio 1 (simplex completo); se m=1 o raio é 0.

Para um subconjunto S do alfabeto, a desigualdade unilateral de Hoeffding dá
P(p_hat(S)-p(S)>e) <= exp(-2 N e²). Como TV(p_hat,p) = max_S(p_hat(S)-p(S)),
a união dos 2^m subconjuntos limita a probabilidade de falha por
2^m exp(-2 N e²). Para contagens fixadas previamente, escolha b como o menor
inteiro não negativo tal que 2^b >= R/alpha. Para validade simultânea em todos
os números de visitas positivos, escolha 2^b >= R N(N+1)/alpha. Em ambos:

    e(N) = min(1, ceil(10^9 sqrt((m+b)/(2N))) / 10^9).

A raiz é arredondada para cima por isqrt e comparações inteiras. Usando
exp(-z)<=2^-z para z>=0, cada linha tem falha <= alpha/R no modo fixo,
ou <= alpha/[R N(N+1)] no modo sequencial. A soma telescópica de 1/[N(N+1)]
é 1. Logo a interseção dos eventos de cobertura, em todas as linhas e visitas,
tem probabilidade pelo menos 1-alpha. A escolha do instante de parada ou da
linha a amostrar pode depender do passado no modo anytime. É necessário que,
antes da transição, origem e ação sejam conhecidas e a lei condicional do
resultado seja a mesma linha estacionária, mesmo dado o passado. Uma construção
por fitas de amostras independentes por linha justifica a união em números de
visitas, inclusive se algumas linhas forem visitadas poucas vezes. Contagens
agregadas não verificam por si sós esse protocolo. No modo fixo, não se pode
escolher N após examinar os resultados sem uma correção de seleção.

A implementação calcula cada raio, mas usa no planejador o máximo sobre ações
para cada estado de origem, por compatibilidade com o contrato TV anterior.
Isso é uma ampliação conservadora, incluindo linhas sem visitas. Os kernels
nominais são homogêneos; o planejador usa uma relaxação retangular que permite
mudança adversarial entre instantes. A classe verdadeira de kernels homogêneos
está incluída no evento de cobertura; não se afirma que a relaxação é exata
para a classe estacionária. A razão de cobertura é uma garantia frequentista,
não probabilidade posterior de um kernel específico.

## 2. Do aprendizado à decisão robusta

O planejador finito usa `conditional_robust` com a árvore homogênea desdobrada
até o horizonte indicado; `stop=True` permite parada antecipada. Também aceita
orçamento rígido, esperado e perfil cardinal completo sob os limites existentes.
O planejador infinito usa `robust_infinite` com desconto e controladores de
memória finita (sem restrição isolada de custo esperado infinito robusto).

Se o verdadeiro kernel pertence ao conjunto C(D) e a política pi(D) possui
sup_{M in C(D)} max_i R_i(pi(D),M) <= U(D), então
max_i R_i(pi(D),M_true) <= U(D). A implicação vale para políticas selecionadas
pelos mesmos dados porque a cobertura é uniforme nos kernels; não se exige
amostra separada para selecionar a política. O mesmo argumento vale para os
custos robustamente factíveis. A cota inferior D do problema robusto **não é**
necessariamente uma cota inferior para o risco ótimo no modelo verdadeiro.
`true_policy_upper` é uma garantia probabilística para a política concreta,
não uma estimativa pontual do risco verdadeiro. O status `optimal` do
planejador se refere ao conjunto de ambiguidade construído. Se não há política
robustamente factível certificada, a garantia superior fica ausente.

Para perdas limitadas, horizonte H e raio máximo rho, as cotas de acoplamento
anteriores dão desvio <= M[1-(1-rho)^H]. No horizonte infinito descontado,
para perda por etapa <=M, o desvio é <= M beta rho / [(1-beta)(1-beta+beta rho)].
Se todas as linhas são visitadas indefinidamente, os raios vão a zero, com
ordem O(sqrt((m+log(R/alpha)+log N)/N)) no modo anytime. Sem restrições
adicionais dependentes do modelo, o valor robusto tende ao verdadeiro valor
ótimo sob essas cotas, no evento de cobertura. Isso não garante convergência
do solucionador numérico ou fechamento do gap computacional, nem convergência
de política única. A presença de orçamento esperado pode causar descontinuidade
na fronteira de viabilidade. Não se afirma monotonicidade de centros ou valores
robustos em dados arbitrários.

## 3. Aprendizagem com estados ocultos: catálogo persistente

Cada modelo B possui probabilidade de um prefixo observacional (condicionada à
regra comum de ações) L_B. Em cada episódio, comece com vetor de massas
w_B=L_B(anterior) mu, onde mu é a distribuição de reinício conhecida. Ao observar
o após ação a, atualize w_B <- w_B M^B_{a,o}; L_B=sum(w_B). O produto de
probabilidades da política de coleta cancela nas razões de verossimilhança,
se as ações/reinícios dependem apenas do histórico registrado e aleatorização
comum independente do modelo. Reinícios devem fornecer a lei conhecida.

Com q modelos, L_mix=(sum_B L_B)/q. Sob o modelo verdadeiro B*, a razão
L_mix/L_B* é um supermartingal não negativo de valor inicial 1 (martingal
quando há continuidade absoluta apropriada). A desigualdade de Ville dá
P_B*(sup_t L_mix/L_B* >= 1/alpha)<=alpha. O módulo elimina B quando
L_B<alpha L_mix, e mantém a interseção das regiões em todos os prefixos.
Logo o verdadeiro modelo permanece no conjunto em todos os instantes com
probabilidade >=1-alpha, se pertencer ao catálogo. A escolha adaptativa de
experimentos e a parada são permitidas sob o protocolo anterior. Não há
suposição de prior verdadeiro uniforme; a mistura uniforme serve para formar
a testemunha de teste. Modelo removido não retorna. Se a interseção ficar
vazia, a API não inventa um modelo: retorna `empty`, sem plano. Se todos os
modelos dão probabilidade zero ao log, o log é incompatível com o catálogo.

O conjunto retido alimenta o planejador de ambiguidade persistente (`fixed`),
não a relaxação retangular. O catálogo pode conter até 16 modelos, sujeito
aos limites agregados do planejador. Não é ajuste paramétrico contínuo.

## 4. Identificabilidade observacional exata

Para cada par retido A,B e distribuição inicial de treinamento mu, forme
v=(mu,-mu) e, para cada símbolo (a,o), a matriz bloco-diagonal
T_{a,o}=diag(M^A_{a,o},M^B_{a,o}). Para uma palavra w,

    v T_w 1 = P_A(w | ações prescritas) - P_B(w | ações prescritas).

O algoritmo explora o espaço linear alcançável, adicionando apenas vetores
linearmente independentes a uma base racional e expandindo suas imagens
por cada símbolo. Se algum vetor tem soma não nula, a palavra armazenada é
uma testemunha finita de distinção, com ambas as probabilidades calculadas.
Se a exploração termina com todos os vetores de soma zero, o espaço gerado é
invariante por todas as matrizes e está contido no núcleo da soma. Logo todas
as palavras têm probabilidades iguais. A dimensão é no máximo 2|X|, e o
comprimento da palavra testemunha é no máximo 2|X|. A equivalência para todas
as palavras implica equivalência para qualquer política de coleta comum
baseada no histórico, incluindo aleatorização e reinícios na mesma lei.
Uma testemunha fornece uma possível experiência discriminante, mas não
necessariamente o melhor plano estatístico de exploração. Equivalência é
relativa à distribuição de reinício e ao menu declarado; não implica igualdade
física dos kernels nem igualdade das perdas de recuperação.

Exemplo: identidade versus inversão determinística de um estado binário,
com apenas um símbolo observável constante. As leis observacionais são
idênticas sob toda política e nenhuma quantidade de observações identifica
o kernel. Já no controle de calibração, o primeiro símbolo identifica
perfeitamente o modelo persistente.

## 5. Interfaces e reprodução

```
from mobs.learning import learn_kernel, learn_catalog
from mobs.learning_benchmark import perfect
from mobs.verify import verify_job
r=verify_job(learn_kernel(perfect(1000),[0,1],plan={'mode':'finite'}))
print(r['state_radii'],r['true_policy_upper'])
```

`count_events(structure,n,events)` agrega registros `[ação,origem,observação,destino]`,
com alfabeto pré-declarado por `{'ação': {'cost':..., 'observations':[...]}}`.
O log pode provir de amostragens diretas ou trajetórias; a função não verifica
continuidade física entre registros, nem que a amostragem respeita o protocolo.

`learn_kernel` recebe contagens por ação e observação, em matrizes n x n de
inteiros não negativos; `alpha` é racional em (0,1), `anytime` booleano.
`learn_catalog` recebe o catálogo no formato de `robust_infinite`, episódios
(listas de pares `[ação,observação]`), `training_initial` e `alpha`.
`plan=None` produz somente a região de confiança e diagnósticos. O campo
`plan` admite `mode='finite'` (horizon, stop, initial, path_budget,
expected_budget, gamma, rounds, profile, threshold, tol), ou `mode='infinite'`
(initial, discount, gamma, horizon, controllers). `s` é opcional.

O verificador recompõe as contagens normalizadas, raios, verossimilhanças,
exclusões e teste de identificabilidade; compara exatamente o modelo do
certificado de planejamento ao derivado dos dados e revalida o certificado
interno sem NumPy/SciPy. Compartilha as rotinas racionais de inferência com
o gerador; não é uma implementação estatística independente. Os registros
contam certificados de otimização internos, não eventos de cobertura
observados ou experimentos independentes. As contagens sintéticas são
prescritas para validar o comportamento, não amostras experimentais externas.

Limites: até 8 estados, 8 ações, 8 observações por ação, 10^12 por célula de
contagem; até 100 mil eventos rotulados na função de agregação; até 16 modelos
e 1024 pares ação/observação no catálogo. Permanecem os limites dos planejadores.
Não há exploração ótima por regret, aprendizagem contínua de modelos ocultos
arbitrários, kernels não estacionários, identificação fora do catálogo ou
formalização Lean. A reprodução externa e prioridade bibliográfica não foram
estabelecidas. As desigualdades de Hoeffding e Ville e a análise por espaços
lineares alcançáveis são técnicas clássicas.
