# Regret geral de alta probabilidade: distribuição, quantis e certificação minimax

MOBS Core 1.6.29 — extensão matemática independente de domínio.

## 1. Contrato e definições

Considere um catálogo finito de modelos `models`, cada um com estado físico finito, distribuição inicial, alfabeto comum de ações e observações, kernel conjunto `rows[a*n+x][o*n+y]` e perdas racionais `losses[a][x]` em [0,1]. O decisor conhece o catálogo, mas não o índice verdadeiro. O kernel é persistente no episódio; processos não estacionários exógenos são tratados por relógio. O decisor só observa suas ações e as observações, não os estados ou as perdas acumuladas, salvo quando a informação estiver codificada na observação. Políticas têm memória perfeita, sorteio privado inicial e orçamento rígido válido em todo ramo. H é horizonte, beta em (0,1], M=sum beta^t. Defina Z_i(pi)=sum beta^t c_i(X_t,A_t). O oráculo C_i=min_pi E Z_i(pi) conhece i, mas não o estado oculto, e respeita as mesmas restrições. Seu cálculo utiliza o Bellman esperado de 1.6.24, com desempate determinístico pela ordem das ações.

Dois comparadores são implementados:

- `expected_oracle`: R_i=Z_i(pi)-C_i.
- `independent_oracle`: R_i=Z_i(pi)-Z_i(pi_i*)', com execução do oráculo independente e distribuição de custo calculada exatamente; pi_i* é o minimizador esperado com o desempate especificado.

E R_i=E Z_i-C_i>=0 nos dois contratos. R_i pode ser negativo em uma realização, e tem suporte contido em [-M,M]. Não se trata automaticamente de regret externo contra o melhor braço em hindsight, nem de regret contrafactual com ruído compartilhado. A escolha do acoplamento muda a distribuição: em um modelo com uma única política, a diferença entre duas execuções com mesma aleatoriedade é zero; entre execuções independentes não precisa ser zero. O contrato independente fixa o desempate do oráculo; outro minimizador esperado pode ter outra lei de custo.

Para limiar u, `tail` usa L_i=1{R_i>u}, estritamente maior; `excess` usa L_i=(R_i-u)_+. Defina T(u,J)=min_pi max_i em J P(R_i>u), E(u,J)=min_pi max_i em J E(R_i-u)_+. Quantil robusto Q(alpha,J)=min{u:T(u,J)<=alpha}, 0<=alpha<1. Não é a esperança do quantil nem a média dos modelos. Uma única política serve a todos os modelos. O quantil robusto equivale a min_pi max_i VaR_(1-alpha)(R_i(pi)). VaR é o menor limiar com CDF >=1-alpha. A política pode mudar com u ou alpha: a fronteira ponto a ponto não implica uma política ótima para todos os limiares.

## 2. Teorema da redução a perdas terminais ocultas

Para prior lambda, mantenha massas v_i(x,z) = lambda_i P_i(h,X_t=x,Z_t=z). Inicialmente z=0. Dada a ação a e observação o,

    v'_i(y,z+beta^t c_i(x,a)) += v_i(x,z) M_i(a,x;o,y).

É essencial não tratar z como observação. A decisão no nó é comum para todos os pares (x,z) e todos os modelos. O terminal possui valor F_H(v)=sum_i,x,z v_i(x,z) phi_i(z). Para o comparador esperado, phi_i(z)=1{z-C_i>u} ou (z-C_i-u)_+. Para o independente, phi_i(z)=sum_c p_i^*(c) phi(z-c). Para t<H,

    F_t(v,b)=min_a admissível sum_o F_(t+1)(step(v,a,o,t), b-cost[a]).

A ação é admissível se cost[a]+(H-t-1) min cost <= b. Não há desconto adicional na recursão: o desconto já está incorporado em z. Para políticas pré-fixadas, some os operadores sobre o antes da recursão, sem ramificar por observações.

**Prova.** Indução retroativa. No terminal, a soma é exatamente a perda ponderada do histórico. No nó anterior, as escolhas de ações são comuns e cada observação tem continuação independente, cuja massa não normalizada contém sua probabilidade. A soma sobre observações é a esperança total; minimizar entre ações admissíveis produz a melhor resposta determinística. A restrição de custo admite uma extensão em todos os ramos; zero probabilidade não autoriza ramo inválido. A indução fornece a melhor resposta sobre toda a classe. O sorteio de políticas não melhora uma função linear de Bayes. QED.

## 3. Teorema minimax e certificados

H finito e alfabetos finitos implicam conjunto finito de árvores determinísticas admissíveis P. Toda política comportamental de memória perfeita tem representação como mistura sobre árvores e vice-versa (fixe todos os sorteios antes do episódio). Para a matriz G_ip=E_i phi(Z_i(p)), vale

    V=min_w max_i sum_p w_p G_ip = max_lambda min_p sum_i lambda_i G_ip.

O proponente gera colunas por programação linear restrita, converte pesos não negativos em frações normalizadas e chama o Bellman exato para melhores respostas. Para quaisquer pesos simplex válidos w e lambda,

    D=F_0(lambda) <= V <= U=max_i sum_p w_p G_ip.

O verificador independente do otimizador numérico valida as árvores inteiras, propaga as leis de custo de cada política, convolui a lei do oráculo independente quando aplicável, verifica massa total um, recompõe a lei de regret da mistura e calcula D e U por aritmética racional. Não confia no resumo declarado. A rotina de propagação é compartilhada pelo oráculo e pelo verificador; testes independentes enumeram trajetórias e árvores pequenas. Igualdade racional implica optimalidade. Não fechamento, tolerância ou limite de iterações não implicam optimalidade. Limites de recurso podem levantar ValueError, não produzir um certificado falso. O limite de colunas é 256.

Para a cauda, todo payoff pertence a [0,1]. Para excesso, [0,max(0,M-u)]. O limite inferior aditivo cardinal geral segue da mistura de políticas das subfamílias: A_k >= max(0,(l A_l-(l-k)B)/k), B cota do payoff. O algoritmo implementa o perfil por enumeração completa (até oito cenários), sem depender desta cota. Perfis são não decrescentes em k; primeira ordem pode ser positiva por ruído físico irredutível. Ao contrário do regret esperado, a obstrução de cauda singleton não precisa ser zero.

## 4. Teorema do suporte e quantis certificados

Cada custo realizável pertence ao conjunto finito S_i=sum_t beta^t {c_i(x,a):x,a}. O conjunto é construído por somas de Minkowski, ignorando a alcançabilidade e orçamento; é uma supercobertura segura. Subtraia C_i, ou todos os pontos com massa positiva da lei do comparador independente, e tome a união ordenada B=(b_0,...,b_m). A função T(u) é não crescente, constante entre pontos consecutivos e contínua à direita; T(b_m)=0. Q pertence a B para alpha<1. Para qualquer certificado [D_j,U_j] de T(b_j), se D_j>alpha então Q>=b_(j+1), se U_j<=alpha então Q<=b_j. O algoritmo faz busca binária, mantendo intervalo de índices. Um teste inconclusivo encerra a busca com intervalo válido. O verificador exige uma política testemunha no limite superior, inclusive no ponto máximo. Duplicatas ou suporte alterado são rejeitados. A distribuição pode ter átomos; trocar > por >= altera o teorema. Não arredondar alpha nem o limiar.

## 5. Contraexemplos à transferência automática de garantias

### 5.1 Regret esperado zero e cauda linear

Única ação, estado absorvente inicial com perda 0 (prob. 9/10) ou 1 (prob. 1/10). C=H/10, E R=0, R=-H/10 (9/10) ou 9H/10 (1/10). Q(1/20)=9H/10. O modelo não possui incerteza de identificação: a obstrução é risco físico aleatório relativo ao oráculo esperado. Contra execução independente, P(R>0)=9/100. Contra execução acoplada idêntica, R=0. Nenhum teorema de concentração de E R=0 pode sozinho eliminar a cauda. Controle de H=8 executado.

### 5.2 Separação entre política esperada e de cauda

Ação arriscada com custo 0 (9/10), 1 (1/10), alternativa com custo certo 1/5. Oráculo C=1/10. Para u=3/20, arriscada tem P(R>u)=1/10; conservadora tem 0, e E R=1/10. Q(1/10)=-1/10 e Q(1/20)=1/10. Para alpha=1/10, o átomo negativo já possui probabilidade 9/10; para 1/20, qualquer u<1/10 exige risco>1/20. Não há contradição entre os critérios.

### 5.3 Obstrução coletiva e orçamento

Em m modelos de predição determinística, uma ação correta em cada modelo, H=1 e u=0, T=1-1/m por simetria e princípio da casa dos pombos. Perfil m=3 (0,1/2,2/3). Em duas decisões possíveis com feedback ruidoso e H=4, u=1/2, ótimo adaptativo 1/4 contra pré-fixado 1/2. Uma calibração de custo de perda 1/4 pode eliminar a excedência de u=1/4 sob orçamento de uma aquisição; sem calibração, probabilidade 1/2.

## 6. Teorema de continuidade com deslocamento de limiar

Para uma família multiafim em [0,1]^d representada pelos 2^d vértices, arredonde o parâmetro theta ao ponto eta mais próximo de malha 1/g. A cobertura de 1.6.24 produz raios di,dk,dl para distância TV inicial, TV de qualquer linha condicional e erro uniforme da perda, além de B=sum_t beta^t min(1, 1-(1-di)(1-dk)^t+dl). Acople o sorteio privado das políticas, o estado inicial e os operadores conjuntos de forma maximal enquanto os históricos coincidem. Com probabilidade >=1-eps, os estados e observações relevantes às perdas coincidem, eps=1-(1-di)(1-dk)^(H-1) para H>=1 (zero se H=0). No evento de acoplamento, |Z_theta-Z_eta|<=M dl. Pela cota uniforme de custo esperado, |C_theta-C_eta|<=B. Logo |R_theta-R_eta|<=s=M dl+B no evento, e

    P_theta(R>u) <= P_eta(R>u-s)+eps.

Isto vale para toda política comum. Como a malha é subconjunto do domínio,

    D_grid(u) <= T_Theta(u) <= min(1,U_grid(u-s)+eps).

O verificador recalcula malha, raios, deslocamento e dois certificados; o upper usa a política ótima/aproximada do limiar deslocado. Não supõe Lipschitz da probabilidade de excedência e não promete convergência pontual em átomos. Para limiares de continuidade, a margem diminui com a malha, sob hipóteses adequadas de continuidade do valor. O modo contínuo usa somente comparador esperado. O controle de dois intervalos de malha produz [1/2,1]; 16 intervalos [1/2,17/32].

## 7. Teorema de extensão descontada

Sem restrições de recurso e com beta<1, T_H=beta^H/(1-beta). Para uma política infinita e sua restrição prefixo, 0<=Z_inf-Z_H<=T_H. O oráculo ótimo esperado infinito satisfaz 0<=C_inf-C_H<=T_H (truncamento e continuação arbitrária). Assim |R_inf-R_H|<=T_H ponto a ponto. Quantis sob uma perturbação uniformemente limitada por T_H mudam por no máximo T_H; toda política finita admite extensão, portanto

    Q_H(alpha)-T_H <= Q_inf(alpha) <= Q_H(alpha)+T_H.

Intersecte com [-1/(1-beta),1/(1-beta)] e normalize multiplicando por 1-beta se desejado. A prova não depende de concentração, ergodicidade ou intercâmbio de limites. O certificado usa comparador esperado. Não se estende automaticamente ao custo médio sem desconto, nem à distribuição do oráculo independente infinito (a política oracular pode mudar).

## 8. Não estacionariedade exógena

Reutilize o contrato de 1.6.25: toda trajetória de regimes escolhida antes da interação, com orçamento de mudanças e variação, é convertida em modelo com estado (x,t). O relógio é conhecido, regimes não são revelados, perdas e observações são preservadas em lei e não só em esperança. Portanto os teoremas 2–4 se aplicam exatamente. O verificador recompõe todas as trajetórias, não permite truncamento da enumeração. Perfis contam trajetórias de regimes, não regimes individuais. O controle com 6 trajetórias, H=3 e até uma mudança tem perfil (0,0,0,1/4,2/7,1/3) para u=1; quantil 75%=2. O comparador conhece a trajetória, não o estado físico oculto. Não há suporte ao adversário causal endógeno de cauda nessa extensão; a separação assinada de expectativas da versão 1.6.27 não se transfere sem novo contrato de distribuição contrafactual.

## 9. Concentração martingal de alta probabilidade

Se D_t=Y_t-E[Y_t|F_(t-1)], com Y_t condicionalmente em intervalo de largura determinística c_t, então pelo lema de Hoeffding condicional,

    P(sum D_t >= r) <= exp(-2r² / sum c_t²), r>0.

A desigualdade unilateral dispensa independência. Defina k=menor inteiro com 2^-k<=alpha, então exp(-k)<=alpha. Use r>=sqrt(k sum c_t²/2), arredondado para cima a uma fração com denominador 10^9, ou a cota trivial sum c_t quando menor. Se todos os c_t forem zero, D=0. A garantia é P(sum D_t > r)<=alpha. Para `anytime=True`, distribua alpha_t=alpha/[t(t+1)] e use a união sobre tempos, cuja soma é <=alpha. Os raios não são necessariamente ótimos. `bounds` de concentração representa intervalo de cotas de desvio não uma otimização minimax, e `exact` conta aritmética exata do contrato conservador, não uma cauda atingida. Para obter garantia de regret, é preciso também limitar a soma previsível E[Y_t|F_(t-1)] menos a referência: uma cota g_t simultânea com falha delta implica R_t<=g_t+r_t com falha <=alpha+delta. Não confundir com uma simples esperança incondicional. O contraexemplo de estado absorvente está coberto por essa distinção: depois que o estado é conhecido pela filtração ampliada, a deriva previsível pode crescer linearmente.

A função excesso fornece ainda, para s>0, P(R>u+s)<=E[(R-u)_+]/s por Markov. Para qualquer u<M, E R<=u+(M-u)P(R>u) dá cota inferior de cauda a partir de uma cota inferior de esperança. CVaR com limiar comum pode ser majorado por u+E_H(u)/alpha para alpha>0; a extensão não declara solução exata da otimização CVaR com limiares específicos por modelo.

## 10. Execução e recursos

```python
from mobs.tail_regret import tail_regret, quantile_regret
from mobs.regret_benchmark import coin
from mobs.verify import verify_job
models=[coin('3/4'),coin('1/4')]
job=tail_regret(models,4,threshold='1/2',compare_open_loop=True)
print(verify_job(job)['bounds']) # [1/4,1/4]
print(verify_job(job)['open_loop_bounds']) # [1/2,1/2]
print(verify_job(quantile_regret(models,4,alpha='1/4'))['bounds']) # [1/2,1/2]
```

`python -m mobs run examples/tail_regret.json --out resultado.json`; `python -S -m mobs.verify resultado.json`; `python -m unittest discover -s tests -p test_tail_regret.py -v`. Modelos finitos: 64 modelos, H<=12, demais limites de `regret_contract.prepare`; perfis até 8 modelos, malha (g+1)^d<=64, d<=3; 4096 pontos de suporte de quantil; 20000 estados aumentados por modelo/histórico, 8 milhões de operações contabilizadas por passagem e limite de trabalho Bellman herdado. São limites de implementação, não teoremas de tratabilidade. O custo da distribuição acumulada pode crescer exponencialmente no horizonte; não há garantia de resolução em tempo polinomial. Concentração até 10000 incrementos, cobertura sequencial por união de eventos. Não se presume identificação do modelo, nem uma taxa de regret sublinear sem hipóteses adicionais. Não se resolve a otimização geral de CVaR, a alta probabilidade contra adversários endógenos, nem os critérios de regret externo em hindsight, acoplamentos contrafactuais arbitrários, POMDPs infinitos sem desconto, ou formalização em Lean. Certificação racional não substitui revisão científica externa.

## Referências e escopo de contribuição

- Audibert, J.-Y.; Bubeck, S. *Regret Bounds and Minimax Policies under Partial Monitoring*. JMLR 11 (2010), 2785–2836. https://jmlr.csail.mit.edu/papers/v11/audibert10a.html
- *Regret Distribution in Stochastic Bandits: Optimal Trade-off between Expectation and Tail Risk*. arXiv:2304.04341 (2023). https://arxiv.org/abs/2304.04341
- Lattimore, T.; Szepesvári, C. *Bandit Algorithms*: high-probability lower bounds. https://banditalgs.com/2016/10/14/high-probability-lower-bounds/
- Hoeffding, W. *Probability inequalities for sums of bounded random variables*. JASA 58 (1963), 13–30. Azuma, K. *Weighted sums of certain dependent random variables*. Tohoku Math. J. 19 (1967), 357–367.

O trabalho integra fundamentos conhecidos de dualidade, risco de cauda, processos parcialmente observáveis e concentração à arquitetura de perfis de obstrução minimax. Os resultados específicos são demonstrados sob os contratos declarados, sem reivindicação de prioridade científica.
