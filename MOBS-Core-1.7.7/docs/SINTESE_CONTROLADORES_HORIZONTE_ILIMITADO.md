# Síntese de controladores em horizonte ilimitado

## Escopo e contrato

Esta extensão da Teoria Matemática dos Perfis de Obstrução Minimax trata a síntese de políticas de memória finita, não apenas a avaliação de uma política fornecida. A solução é global na classe finita explicitada, quando os certificados inferior e superior coincidem. Para classes irrestritas, obtém limites inferiores por relaxação da informação, limites superiores por controladores implementáveis e, em casos particulares, optimalidade global por coincidência. Não se reivindica um algoritmo decisório universal para POMDPs de horizonte infinito.

Cada modelo tem estados físicos finitos $X$, ações $A$, observações $O$, lei inicial $\mu$ e kernel conjunto $M_a(x;o,y)$. As perdas determinísticas condicionadas ao estado e à ação são $c(x,a)\in[0,1]$. A primeira decisão precede qualquer observação. As observações são o único feedback ao agente. Os modelos de um catálogo compartilham os alfabetos e o número de estados físicos, mas podem ter leis iniciais e kernels diferentes. Não se pressupõem irreducibilidade, ergodicidade ou distribuições estacionárias iniciais.

Um controlador com até $m$ estados de memória tem estado inicial de memória 0, distribuição de ações $u_j(a)$ e regra de atualização $v_{j,a,o}(k)$. A cada decisão, a ação é sorteada com $u_j$, o ambiente produz $(o,y)$ segundo o kernel, e a memória seguinte é sorteada com $v_{j,a,o}$. Os sorteios do controlador são novos a cada etapa, condicionalmente independentes da aleatoriedade ambiental dados os argumentos especificados. A classe discreta usa probabilidades múltiplas de $1/d$, com denominador fixado. Para $d=1$ contém todos os controladores determinísticos de até $m$ nós. Admite-se, opcionalmente, uma mistura privada inicial de controladores desta classe: uma escolha de controlador antes da interação, persistente durante a execução. A memória necessária para implementar essa mistura como um único controlador pode exceder $m$; o limite refere-se a cada componente da mistura. Não se confunde esta mistura com a aleatorização renovada internamente.

No catálogo persistente a natureza escolhe um modelo antes da interação, sem conhecer a realização da escolha privada inicial. Na extensão de switching, o controlador é determinístico e conhecido pela natureza, que observa estado físico e memória e escolhe um kernel antes de cada transição, conhecendo portanto a ação corrente. Pode escolher a lei inicial dentre as leis do catálogo. Não há orçamento de trocas nesse módulo. A otimização é sobre o pior desempenho esperado sob todas as estratégias causais desse adversário. Não é um modelo de adversário cego, com memória limitada, ou de ambiguidade persistente privada.

## 1. Redução de um controlador a uma cadeia de Markov

**Teorema 1 (produto físico-informacional).** A execução de um controlador estacionário fixado induz uma cadeia homogênea em $Y=X\times J$ com matriz

$$P((x,j),(y,k))=\sum_{a,o}u_j(a)M_a(x;o,y)v_{j,a,o}(k),\qquad r(x,j)=\sum_a u_j(a)c(x,a).$$

A lei inicial é $\bar\mu(x,j)=\mu(x)\mathbf1_{j=0}$. As distribuições marginais do processo físico e a esperança das perdas acumuladas são preservadas.

**Prova.** Condicionar ao estado físico e à memória atuais. Pela regra de amostragem, o produto de probabilidades no somatório é a probabilidade conjunta da ação, observação, novo estado físico e nova memória. Somar sobre ação e observação produz a matriz acima. A lei inicial e a igualdade de transições implicam, por indução, igualdade das distribuições em todo horizonte. A esperança condicional da perda é $r$. ∎

O código usa a ordem de índice `j*n+x`. Os estados de memória estruturalmente inacessíveis podem ser removidos sem alterar a lei. O verificador constrói a cadeia diretamente a partir dos kernels racionais e das probabilidades de decisão; não usa dados fornecidos sobre o valor de uma política como premissas.

## 2. Quatro avaliações exatas em horizonte ilimitado

Defina $Z_T=\sum_{t=0}^{T-1}c(X_t,A_t)$.

- Custo médio esperado: $J_{avg}=\lim_{T\to\infty}T^{-1}\mathbb E Z_T$.
- Custo descontado normalizado: $J_\beta=(1-\beta)\mathbb E\sum_{t\ge0}\beta^t c(X_t,A_t)$, $0<\beta<1$.
- Violação de segurança: $J_B=\Pr(\exists t\ge0:X_t\in B)$; inclui o estado inicial.
- Cauda assintótica: $J_u=\Pr(\lim_{T\to\infty}Z_T/T>u)$. O limiar é estrito; não é o evento de cruzar a fronteira em algum instante finito.

**Teorema 2 (avaliação multiclasse).** Seja $g=Pg$ e $g+h=r+Ph$, com $g$ igual ao ganho da classe recorrente em cada estado dessa classe. Então $J_{avg}=\bar\mu g$. Para o desconto, $J_\beta=(1-\beta)\bar\mu(I-\beta P)^{-1}r$. Para um conjunto alvo $D$, a probabilidade de alcançá-lo é $\bar\mu q$, onde $q=1$ em $D$, $q=0$ nos estados que não podem alcançá-lo e $q=Pq$ nos demais. Para a cauda assintótica use $D=\bigcup_{C:g(C)>u}C$, união das classes recorrentes fechadas cujo ganho excede $u$.

**Prova.** Cada classe recorrente finita possui distribuição estacionária única, mesmo quando periódica. O ganho nessa classe é sua média de recompensa. Estados transientes são absorvidos quase certamente por alguma classe recorrente, e a extensão harmônica de $g$ pondera as probabilidades de absorção. A identidade de Poisson dá $\mathbb E Z_T=T\bar\mu g+\bar\mu h-\bar\mu P^Th$, com resíduo limitado. A convergência quase certa da média da recompensa condicional segue da lei forte para cadeias finitas; a diferença entre perda realizada e sua esperança condicional é uma soma de diferenças martingais limitadas, cuja média converge a zero quase certamente. Logo a média realizada converge ao ganho da classe atingida. A equação de desconto segue da série geométrica matricial. Para o alcance, remover estados incapazes de chegar ao alvo torna transiente o sistema restante antes da absorção; a equação linear resultante tem solução única. ∎

As equações são resolvidas com frações racionais e detecção exata de componentes recorrentes. Não se estima uma cadeia longa por simulação. O verificador usa o algoritmo racional herdado para ganhos e potenciais e recalcula a probabilidade de alcance.

## 3. Enumeração completa e minimax

**Teorema 3 (cobertura da malha).** Para $d$ e $m$ fixos, defina $\Delta_d(k)=\{p\in\Delta(k):dp\in\mathbb Z^k\}$. A quantidade de opções locais de um nó, omitindo atualizações de ações de probabilidade zero, é

$$B_m=\sum_{u\in\Delta_d(|A|)}\left|\Delta_d(m)\right|^{|O|\,|\operatorname{supp}u|},\qquad |\Delta_d(k)|=\binom{d+k-1}{k-1}.$$

Há $B_m^m$ controladores rotulados com memória inicial 0, antes da remoção de nós inacessíveis. Toda política da classe com até $m$ nós aparece, pois pode ser completada com nós inacessíveis e renomeada de modo que a memória inicial seja 0. O enumerador usa representação em base mista: um índice determina cada opção local, e a opção local determina as distribuições das atualizações. Remover estados estruturalmente inacessíveis e renomear os restantes preserva toda a lei de ação/observação, por indução. A redução não precisa encontrar todas as isomorfias entre grafos; basta preservar pelo menos um representante de cada política.

Para um catálogo persistente, construa a matriz $G_{ip}$ com o valor exato de cada controlador $p$ no cenário $i$. Se a mistura inicial é permitida, temos

$$ V=\min_{w\in\Delta}\max_i\sum_p w_pG_{ip}=\max_{\lambda\in\Delta}\min_p\sum_i\lambda_iG_{ip}.$$

**Prova.** Condicionalmente ao componente selecionado inicialmente, a execução tem a lei do controlador correspondente. Para cada critério da Seção 2 a avaliação é linear na mistura de trajetórias. A identidade minimax finita fornece a segunda igualdade. Se não se permite mistura, basta minimizar a pior linha de cada coluna. ∎

A programação linear em ponto flutuante apenas propõe os pesos $w,\lambda$. O verificador reenumera os controladores e recomputa os valores, verifica as duas distribuições e calcula os objetivos racionais. A optimalidade só é declarada quando os limites coincidem. Com enumeração parcial, o mínimo sobre controladores examinados é limite superior, não inferior. Os limites inferiores globais usam relaxações independentes: para cada modelo, permitir a um oráculo observar o estado físico, conhecer o modelo e escolher ações ótimas é uma ampliação das políticas. O máximo dos ótimos individuais é limite inferior minimax. Para o desconto, uma cota adicional é $(1-\beta)\min_a\sum_i\lambda_i\mathbb E_i c(X_0,a)$, válida porque o custo futuro é não negativo. Para a cauda assintótica, usa-se o piso trivial zero como relaxação geral. Se a cota irrestrita coincide com uma política implementável, o certificado abrange até políticas com memória arbitrária.

A opção de enumeração parcial mantém sempre os controladores constantes, além de um prefixo de até `max_controllers` controladores rotulados; o número efetivamente avaliado pode exceder esse prefixo pelo número de ações. Outros limites computacionais ocasionam rejeição explícita. O verificador não aceita pesos ou relatórios adulterados.

## 4. Regret assintótico e perfis

Seja $C_i(m,d)=\min_p J_{avg,i}(p)$ o comparador que conhece o modelo, mas pertence à mesma classe de controladores. O módulo `average_regret` avalia $J_{avg,i}(p)-C_i$. O módulo `limit_regret` avalia $\Pr(\lim_T Z_T/T-C_i>u)$. A referência não é uma realização independente do comparador. No caso de enumeração incompleta, $C_i$ pertence a um intervalo entre a relaxação plenamente observável e o melhor controlador examinado. O programa subtrai o limite inferior de $C_i$ ao calcular cotas superiores de regret, não o melhor valor observado; a cota inferior global de regret nessa situação é zero.

**Teorema 4 (perfis).** Para um critério de risco fixo, as classes de memória $m$ estão encaixadas por preenchimento com estados inacessíveis, logo $V_{m+1}\le V_m$. As cotas inferiores podem ser propagadas de memórias maiores para menores, e as superiores de menores para maiores. Essa inferência não é aplicada aos critérios de regret porque o comparador também pode melhorar quando aumenta a memória. Para um limite de memória e denominador fixados, defina $\mathfrak A_k=\max_{1\le|J|\le k}V(J)$. O perfil é não decrescente pela definição, e cada nível admite intervalo pela maximização dos limites das subfamílias. O excesso coletivo é $\mathfrak A_n-\mathfrak A_2$ para $n\ge2$. ∎

O contraexemplo de regimes revelados após a primeira decisão fornece memória 1: valor $1/2$ no catálogo binário com mistura inicial; memória 2: valor 0 (a primeira observação determina as ações futuras). Com desconto $\beta=9/10$, a perda inicial tem peso $1-\beta$, e o ótimo de memória 2 é $1/20$, também ótimo sobre políticas irrestritas pela cota da primeira ação. Para três regimes sem memória o perfil de regret médio é $(0,1/2,2/3)$.

## 5. Limite para síntese de probabilidades contínuas (desconto)

**Teorema 5 (cota de discretização).** Para controladores com $m$ nós, cada distribuição de $k$ coordenadas pode ser arredondada à malha de denominador $d$ com TV não superior a $(k-1)/d$ (arredondar para baixo e distribuir as unidades restantes pelas maiores partes fracionárias). Acoplar ações e, se coincidentes, as atualizações de memória produz probabilidade condicional de desacordo por etapa não maior que $e=\min(1,(|A|+m-2)/d)$. Até a primeira divergência, pode-se compartilhar a transição do ambiente. Portanto

$$|J_\beta(C)-J_\beta(C_d)|\le (1-\beta)\sum_{t\ge0}\beta^t[1-(1-e)^{t+1}]=\frac{e}{1-\beta+\beta e}=:\epsilon_d.$$

A desigualdade é uniforme sobre o catálogo e se preserva sob mistura inicial. Para o ótimo contínuo da mesma classe de memória, se $D_d\le V_d\le U_d$ certifica a malha, então $\max(L_{global},D_d-\epsilon_d)\le V_{cont}\le U_d$. Com cobertura completa e erro de otimização tendendo a zero, há convergência conforme $d\to\infty$. Os limites computacionais desta implementação impedem refinamento arbitrário. ∎

Não se transfere o resultado automaticamente ao custo médio ou à segurança infinita: se uma ação possui uma pequena probabilidade positiva de causar uma absorção ruim, sua repetição pode causar violação com probabilidade um, enquanto a probabilidade zero evita a violação. A distribuição de classes recorrentes pode ser descontínua em probabilidades de transição nulas. A classe contínua geral sem desconto permanece aberta para a implementação, não se presume convergência por malha.

## 6. Síntese robusta com adversário de estado informado

**Teorema 6 (redução a MDP do adversário).** Fixado um controlador determinístico conhecido, cada estado aumentado $y$ dispõe de uma coleção finita de pares $(P_i(y,\cdot),r_i(y))$. Escolher um kernel a cada etapa, em função de todo o passado físico e da memória, define um MDP finito plenamente observável para o adversário. Para maximização de custo médio esperado (limsup de médias esperadas), custo descontado normalizado e probabilidade de atingir um alvo, existe uma política estacionária determinística ótima. Logo é suficiente enumerar todos os mapas que selecionam uma linha para cada estado aumentado. O mesmo resultado de minimização se aplica aos oráculos plenamente observáveis usados como relaxação.

**Justificativa da optimalidade estacionária.** Para desconto, o operador de Bellman é uma contração e um seletor determinístico ótimo existe. Para alcance, tornar o alvo absorvente e descontar a recompensa de primeira chegada fornece aproximações monótonas à probabilidade de alcance. Há apenas um número finito de seletores estacionários determinísticos; um seletor ótimo ao longo de uma subsequência de descontos convergindo a um obtém a probabilidade ótima (no mínimo, a desigualdade por cada política segue tomando limites; no máximo, idem). Para custo médio, selecione uma política estacionária determinística descontada ótima ao longo de uma subsequência de descontos tendendo a um. Para sua cadeia, a expansão do valor não normalizado é $g/(1-\beta)+h+O(1-\beta)$ com ganho harmônico e viés de Poisson (uma normalização de viés apropriada decorre da expansão). As desigualdades de Bellman para maximização implicam $P_ag\le g$; nas ações com igualdade, $r_a+P_ah\le g+h$. Substituir $h$ por $h+Kg$ para $K$ finito suficientemente grande estende a segunda desigualdade às ações com desigualdade estrita, pois há finitos pares estado-ação. Somar as desigualdades condicionais fornece $\mathbb E Z_T\le T\mu g+\operatorname{osc}(h+Kg)$ para qualquer política adversarial, e o seletor estacionário atinge $\mu g$ assintoticamente. A minimização é análoga com sinais invertidos. ∎

O solucionador calcula o pior valor exato para cada controlador enumerado. Para o catálogo persistente, a mistura inicial privada pode reduzir o risco; no regime switching aqui implementado a natureza conhece o controlador, e a otimização é determinística. Os resultados não equivalem a uma síntese geral de estratégias estocásticas com informação privada sob switching. O custo por enumerar mapas pode ser exponencial; há limite de 4.096 mapas por controlador/grupo e 20.000 no total de cada busca.

No exemplo de predição do regime, a natureza reativa escolhe um regime diferente da ação corrente. Mesmo com dois nós de memória, o custo médio minimax é 1, em contraste com 0 no catálogo persistente. A separação é informacional, não numérica.

## 7. Síntese de garantias de regret de alta probabilidade

Para cada controlador determinístico e grupo de modelos, procure o menor escalar $g^+$ tal que exista $h$ com

$$r_i(y)+P_i h(y)-h(y)\le g^+\quad\forall i,y.$$

Para o comparador plenamente observável, procure o maior $g^-$ para o qual existe $v$ com

$$c_i(x,a)+P_{i,a}v(x)-v(x)\ge g^-\quad\forall i,x,a.$$

Em catálogo persistente, os potenciais e ganhos podem ser diferentes para cada modelo. Sob switching, um único potencial deve valer para todos os kernels; o comparador inferior é uma relaxação que pode selecionar livremente ações e regimes (não se afirma que tenha a mesma regra causal da natureza). O objetivo sintetizado é minimizar o pior gap escalar $g^+-g^-$, uma condição suficiente de regret sublinear, não o quantil ótimo geral em horizonte ilimitado.

**Teorema 7 (optimalidade do ganho escalar).** O menor $g^+$ admissível é o maior ganho de longo prazo sobre todos os estados aumentados iniciais e todos os seletores de linhas. O maior $g^-$ é o menor ganho sobre todos os estados físicos iniciais e seletores de linhas ação-regime. Necessidade: somar a desigualdade de deriva em cada cadeia e fazer $T\to\infty$. Suficiência: aplicar o certificado vetorial ganho/viés construído no Teorema 6; substituir o ganho vetorial pelo máximo escalar (ou mínimo na cota inferior). Assim, a enumeração racional calcula exatamente o menor gap teórico de cada controlador. O programa seleciona o controlador de menor gap encontrado; um LP secundário tenta minimizar a amplitude dos potenciais mantendo os ganhos ótimos. O verificador recalcula as derivas e a concentração, e compara o gap efetivamente certificado com o mínimo teórico; pode retornar intervalo caso a proposta de potenciais não atinja o limite. A minimização secundária não constitui certificado de optimalidade global da amplitude ou da fronteira de regret. ∎

Por telescopagem e concentração martingal uniforme da versão 1.6.33, com $B=\operatorname{osc}(h)+\operatorname{osc}(v)$, $w$ a máxima amplitude condicional de $h(Y_{t+1})$ e $j=\lfloor\log_2 t\rfloor$, segue, simultaneamente em todos os horizontes, com probabilidade pelo menos $1-\alpha$,

$$R_t\le t(g^+-g^-)+B+w\sqrt{2^j\lceil\log_2((j+1)(j+2)/\alpha)\rceil}.$$

O cálculo utiliza arredondamento racional para cima, e pode ser limitado pelo máximo trivial $t$. Se os ganhos coincidem, o controlador sintetizado tem cota sublinear uniforme $O(\sqrt{t\log\log(et)})$ para confiança fixa; a afirmação é sobre o regret realizado relativo ao comparador esperado. Se o gap ótimo for positivo, não se conclui impossibilidade geral de regret sublinear: as desigualdades são fortes, uniformes sobre todos os estados, inclusive os não alcançados, e o oráculo plenamente observável é uma relaxação. A análise de cauda assintótica da Seção 2 é distinta do evento de cruzamento uniforme em todos os horizontes.

No exemplo revelado de dois regimes e dois nós, a perda acumulada é no máximo uma unidade, o comparador tem custo zero e a amplitude de ruído do potencial é zero. A síntese fornece $R_t\le1$ para todo $t$. Um estado absorvente raro de perda persistente tem gap 1 no certificado uniforme, mesmo sendo o custo médio esperado apenas $1/10$; a probabilidade de regret médio superior a $1/2$ relativamente ao comparador esperado é $1/10$.

## 8. Uso e reproducibilidade

```python
from mobs.controller_synthesis import synthesize_controller, synthesize_uniform
from mobs.nonstationary_benchmark import mode_catalog
from mobs.verify import verify_job

M = mode_catalog()
a = synthesize_controller(M, memory=2, objective='average')
print(verify_job(a)['bounds'])  # [0, 0]
b = synthesize_uniform(M, memory=2, horizons=[100, 10000, 1000000])
print(verify_job(b)['uniform_certificate']['upper_bounds'])  # [1, 1, 1]
```

A política retornada em `controller_support` é executável: sortear um componente uma vez por execução com o peso indicado, iniciar em nó zero, sortear `nodes[j]['action']`, executar ação, obter a observação e sortear o nó seguinte com `nodes[j]['update'][a][o]`. Índices de ações e observações seguem os alfabetos do modelo. Nos controladores determinísticos de `synthesize_uniform`, os campos `actions` e `next` são índices diretos. Para `synthesize_switching`, o campo `controller` usa o formato de nós probabilísticos, com probabilidades 0 ou 1.

```bash
python -m mobs run examples/controller_synthesis.json --out resultado.json
python -S -m mobs.verify resultado.json
python -S -m mobs.verify reference.json
```

O verificador utiliza a biblioteca padrão. A proposta de estratégias e potenciais usa SciPy/NumPy. Limites: até quatro nós, 32 estados aumentados, denominador até oito, prefixo de até 4.096 controladores rotulados (mais controladores constantes) e limites adicionais de trabalho. O perfil cardinal admite até seis cenários, o perfil de memória até quatro nós. Resultados de horizonte infinito são obtidos de equações e teoremas de cadeias finitas, não por truncamento não certificado.

## 9. Delimitações científicas

- A optimalidade em uma malha não implica optimalidade sobre todos os controladores estocásticos. A cota contínua de desconto é uma extensão explícita, não vale em geral para objetivos sem desconto.
- Aumentar o limite de memória não fornece um critério efetivo universal de parada. Problemas de existência de políticas para POMDPs de horizonte infinito são indecidíveis em geral, incluindo variantes de recompensa média; mesmo problemas quantitativos de limite médio quase certo com memória finita não limitada podem ser indecidíveis. Limitar o tamanho da memória e o denominador torna a classe aqui investigada efetivamente finita.
- Não há síntese ótima geral do evento de cruzamento de fronteira em tempo ilimitado, nem CVaR dinâmico aninhado, nem garantia de que o gap escalar positivo caracterize uma obstrução inevitável. Não foram tratados orçamentos infinitos de aquisição, adversários com estado oculto para si próprios, nem aprendizado de um kernel arbitrário durante a execução.
- A verificação racional e a regressão são controles internos de reprodutibilidade, não revisão científica externa, formalização em assistente de provas ou reivindicação de prioridade.

## Referências

- Puterman, M. L. *Markov Decision Processes: Discrete Stochastic Dynamic Programming*. Wiley, 1994. (MDPs finitos, critérios descontado e médio.)
- Madani, O.; Hanks, S.; Condon, A. On the undecidability of probabilistic planning and related stochastic optimization problems. *Artificial Intelligence* 147, 5–34, 2003. https://doi.org/10.1016/S0004-3702(02)00378-8
- Chatterjee, K.; Chmelík, M. POMDPs under probabilistic semantics. *Artificial Intelligence* 221, 46–72, 2015. https://doi.org/10.1016/j.artint.2014.12.009
- Howard, S. R.; Ramdas, A.; McAuliffe, J.; Sekhon, J. Time-uniform, nonparametric, nonasymptotic confidence sequences. *Annals of Statistics* 49, 1055–1080, 2021. https://doi.org/10.1214/20-AOS1991
- Documentação herdada: [REGRET_SEM_DESCONTO.md](REGRET_SEM_DESCONTO.md), [LEIS_CARDINAIS_ASSINTOTICAS.md](LEIS_CARDINAIS_ASSINTOTICAS.md), [HORIZONTE_INFINITO_ROBUSTO.md](HORIZONTE_INFINITO_ROBUSTO.md).
