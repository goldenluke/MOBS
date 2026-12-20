# MOBS 1.6.2 — Horizonte infinito descontado

## 1. Contrato matemático

Estados ocultos finitos x, ações a, resultados o. Para cada ação, M[a,o][x,x'] é a probabilidade conjunta de passar de x para x' e observar o. As matrizes são racionais, não negativas, com soma conjunta de cada linha igual a 1. A família de distribuições iniciais I é finita (por padrão, todas as massas pontuais). O modelo é homogêneo no tempo, mas admite ações controladas e políticas dependentes de todo o histórico de ações e observações. A estimativa d_t e a ação a_t são escolhidas antes da nova transição e observação. O custo imediato é l(x,d)=|d-g(x)|/s(x), mais gamma*c(a), com s>0, gamma>=0 e custos finitos não negativos. Não há parada nem orçamento acumulado rígido nesta extensão: o objetivo é rastreamento contínuo, com desconto 0<=b<1.

V = inf_pi max_{mu in I} E_mu^pi [sum_{t>=0} b^t (l(X_t,d_t)+gamma*c(a_t))].

O inf abrange políticas arbitrárias de histórico e aleatorização. Restringir as estimativas aos alvos distintos não altera o valor: truncamento ao intervalo dos alvos não aumenta a perda, e dentro de cada intervalo entre alvos a perda é afim para todo estado; uma mistura dos extremos reproduz todas as perdas esperadas. A estimativa não influencia a transição; a escolha aleatória e a memória privada podem ser marginalizadas em políticas comportamentais condicionadas ao histórico de ações e observações (as probabilidades do histórico condicionado ao estado inicial fatoram em probabilidades de decisão e do ambiente). Nenhuma independência iid de observações é presumida.

## 2. Problema truncado e forma de sequência

Para H>=1, V_H é o mesmo minimax com soma de t=0 a H-1. Todos os custos são não negativos, logo V_H<=V. A árvore prefixo tem um nó por histórico. Seja q_mu(h,x) a massa não normalizada do estado x para a distribuição inicial mu, com ações forçadas, sem probabilidades da política. As massas são propagadas por q_mu(h,a,o)=q_mu(h) M[a,o].

A variável de realização y[h,a,d] é a massa da sequência de decisões incluindo a escolha conjunta de ação e estimativa. A soma na raiz é 1. Em cada filho (h,a,o) a soma das variáveis de decisão é a soma das variáveis do pai referentes à ação a. A perda por cenário é linear: somar b^t*y[h,a,d] vezes (q_mu(h)·l_d+gamma*c(a)*sum(q_mu(h))). Um LP minimiza o máximo. A solução numérica não é aceita como prova.

Para um prior racional lambda sobre cenários, w0=sum lambda_mu mu. A recursão de Bellman truncada é

F_H(w)=0;
F_t(w)=min_d w·l_d + min_a (gamma*c(a)*sum(w)+b*sum_o F_{t+1}(w M[a,o])).

O prior fornece D_H=F_0(w0)<=V_H por dualidade fraca; a minimização de Bayes usa a homogeneidade das massas. Essa prova não depende da otimalidade numérica do prior.

## 3. Cota inferior para o horizonte infinito

Para t>=1, revele ao decisor (como informação adicional) o estado anterior e a ação anterior, além do resultado corrente. Mesmo com esse recurso, a perda esperada de recuperação é pelo menos

delta = min_{x,a} sum_o min_d sum_{x'} M[a,o][x,x'] l(x',d).

Com efeito, para cada história anterior, estado anterior x e ação anterior a, as massas conjuntas do estado corrente e do resultado são as entradas de M. Minimizar separadamente por o fornece um limite inferior para qualquer estimador. Tomar o menor valor sobre x,a produz uma cota uniforme; ela é incondicional por estágio, e não se afirma que seja válida após condicionar a um resultado específico. O custo corrente é pelo menos gamma*c_min. Portanto, com f=delta+gamma*c_min,

D = D_H + b^H f/(1-b) <= V.

Isso pode fechar o ótimo infinito com um prefixo de apenas uma etapa. A cota pode ser conservadora quando algum estado ou ação tem delta zero, mesmo que nunca seja atingido pelo problema efetivo.

## 4. Cota superior com cauda realmente infinita

Um controlador de memória finita é uma máquina com estado de memória j, ação a(j), estimativa d(j) e atualização j'=u(j,o). A transição conjunta de (j,x) é

P[(j,x),(j',x')] = sum_{o:u(j,o)=j'} M[a(j),o][x,x'].

O custo imediato r(j,x)=l(x,d(j))+gamma*c(a(j)). A matriz P é estocástica e b<1, portanto I-bP é invertível (por série de Neumann). O vetor de valor descontado infinito é v=(I-bP)^(-1)r. O verificador resolve o sistema por eliminação racional e confere a equação exatamente. Não se trata de simulação truncada.

No final do prefixo, a política escolhe aleatoriamente um controlador de um catálogo (inclui automaticamente todos os pares constantes de ação/estimativa). A escolha pode depender de todo o histórico. Uma segunda otimização linear usa o valor exato dos controladores como custo terminal descontado. Seu resultado é convertido em política comportamental racional. O verificador avalia essa política de trás para frente, começando pelo valor infinito exato de cada controlador, e calcula U como o máximo dos valores iniciais por cenário. Assim V<=U. O catálogo limita apenas a construção do incumbente, não o domínio do limite inferior. D=U demonstra ótimo global sobre todas as políticas; D<U é intervalo. Não se afirma que o solver numérico sempre encontre o melhor incumbente do catálogo.

## 5. Convergência e erro de truncamento

Se M=max_{x,d} l(x,d)+gamma*max_a c(a), então para toda política de estimativas truncadas o custo futuro descontado está entre 0 e b^H M/(1-b). Consequentemente

V_H <= V <= V_H + b^H M/(1-b).

Para o limite superior, prolongue qualquer política ótima truncada por um controlador constante admissível. Logo o ótimo da classe prefixo + cauda constante também pertence a esse intervalo. Com soluções exatas dos dois LPs, o gap do método é no máximo b^H M/(1-b), ainda menor com f positivo. A reconstrução racional numérica pode acrescentar gap; a garantia entregue é o intervalo efetivamente verificado, não uma promessa de erro menor que a cota de truncamento em toda execução. Se b=0, só a etapa inicial importa. Quando b se aproxima de 1, a cota decai lentamente; os limites de tamanho podem impedir alcançar uma precisão desejada. O resultado não cobre b=1, custo médio, horizonte infinito sem desconto, parada ótima infinita, restrição de custo total, transições desconhecidas, estados contínuos ou aprendizado de controladores gerais.

## 6. Controles de referência

Todos os controles são sintéticos. Para alvos binários e escalas unitárias, desconto 3/4, estado estático sem observação, o prior uniforme garante perda 1/2 em toda etapa, e uma estimativa constante ou aleatorizada adequada atinge 1/2 por cenário. Logo o valor infinito é 2. A cota implementada, mais conservadora, é [2(1-(3/4)^H),2] para H=1,2,4,8,16. O gap decai geometricamente; a prova analítica de valor 2 não é utilizada como certificado pelo programa.

No reset iid uniforme sem observação, delta=1/2; o verificador fecha [2,2]. Com transição binária simétrica p=1/4, a revelação do estado após a transição permite risco zero em todas as etapas a partir da segunda, e a primeira tem risco 1/2. O valor é 1/2. A revelação do estado antes da transição implica perda 1/4 nas etapas posteriores, e o valor é 1/2+(3/4)(1/4)/(1-3/4)=5/4. Ambos são certificados exatamente usando controladores que armazenam a última observação. O controle de escolha de ação tem intervalo [11/16,3/4] com H=3. O controle de alvo constante e custo obrigatório 1/3, gamma=1/2, b=3/4 tem valor 2/3. O controle heterogêneo com alvos (0,3), escalas (2,5) e reset uniforme tem valor 7/10 para b=1/2. Desconto zero tem valor 1/2 no controle binário sem informação.

## 7. Reproduzir

`python -m mobs run examples/infinite.json --out infinite.json`

`python -S -m mobs.verify infinite.json`

`python -m unittest discover -s tests -p test_infinite.py -v`

A referência inclui 12 trabalhos novos, 6 exatos e 6 intervalares. O verificador utiliza somente biblioteca padrão. Os limites de entrada são 8 estados, 30 cenários iniciais, 8 ações, 8 resultados por ação, H<=24, até 3000 nós da árvore explícita, 32 controladores personalizados com até 8 estados de memória e produto memória×estado <=48. O catálogo de caudas não constitui otimização global de máquinas de memória finita. A revisão por terceiros permanece pendente.
