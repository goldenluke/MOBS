# Regret de alta probabilidade sem desconto

## 1. Escopo e contratos

Seja um processo estocástico controlado com ações e observações finitas, estados físicos ocultos, perdas por etapa `c_i(x,a)` em `[0,1]`, e um modelo desconhecido `i` de um catálogo. O decisor observa apenas ações e observações passadas, não perdas ocultas. Não se usa desconto. Denote por $Z_t=\sum_{s<t}c_i(X_s,A_s)$ a perda acumulada e por $C_i(t)$ o ínfimo da perda esperada de um comparador que conhece o modelo, mas está sujeito à mesma informação parcial e às restrições de recursos. Defina $R_i(t)=Z_t-C_i(t)$. Para um orçamento rígido total $B$ no problema finito, cada comparador de prefixo dispõe de $B$ para suas próprias $t$ decisões; não se exige que ele preserve recursos para o restante de $H$. O agente precisa respeitar $B$ em todos os ramos até $H$. A referência é esperada, não uma execução contrafactual aleatória. O regret realizado pode ser negativo.

Distinguimos (i) probabilidade de excedência no horizonte fixo; (ii) probabilidade de cruzar uma fronteira em algum prefixo até $H$; (iii) probabilidade de cruzar uma fronteira em algum instante positivo, sem limite de horizonte. Um conjunto de garantias marginais de confiança $1-\alpha$ não garante o mesmo nível de confiança para a interseção. Não se postula equivalência entre regret médio esperado, regret realizado médio, quantis e risco uniforme no tempo. As garantias uniformes valem para cada processo admissível individualmente, não exigem um acoplamento simultâneo entre modelos.

## 2. Teorema de minimax de cruzamento (horizonte finito)

Para fronteira racional arbitrária $b=(b_1,\ldots,b_H)$, seja

$$T_H(b;J)=\inf_\pi\max_{i\in J}\Pr_i(\exists t\le H: R_i(t)>b_t).$$

O perfil cardinal é $A_k(b)=\max_{1\le |J|\le k}T_H(b;J)$. Ao contrário do perfil de regret esperado, o nível 1 pode ser positivo, mesmo com modelo conhecido. O evento é estrito, inclusive em átomos. Fronteiras negativas são admitidas. Defina o indicador $I_t$ de cruzamento até $t$. Para uma política fixa, o estado físico aumentado é $(x,z,I)$, com $z$ a perda acumulada. Após a escolha de $a$ e a transição $(o,y)$, atualiza-se $z'=z+c_i(x,a)$ e $I'=I\lor(z'-C_i(t+1)>b_{t+1})$. A classe de políticas continua observável: não se fornece $z$ nem $I$ ao decisor. Uma vez ocorrido o evento, basta manter a massa conjunta do estado físico e do indicador, descartando o valor de $z$ nessa parte da massa.

**Teorema 1.** Em horizonte finito, a recursão de Bellman sobre massas não normalizadas do estado aumentado fornece a melhor resposta de Bayes exata para qualquer prior racional. A aleatorização sobre árvores determinísticas admissíveis gera o valor minimax do evento.

**Prova.** Seja $v_i(x,z,I)$ a massa conjunta do histórico e do estado aumentado, multiplicada pelo prior. O terminal é $\sum_{i,x,z}v_i(x,z,1)$. Antes do terminal, toma-se o mínimo sobre ações factíveis do somatório das recursões sobre observações. O orçamento restante é função das ações observadas; uma ação é factível somente quando permite completar o horizonte. A lei de probabilidade total garante a validade da atualização de massas. Por indução, a recursão minimiza a perda de Bayes entre árvores determinísticas. O número de árvores é finito, e uma política aleatorizada de memória perfeita é representável por mistura de árvores. A dualidade do jogo matricial fornece a conclusão. QED.

Para um conjunto de árvores candidatas $p_j$ com pesos $w_j$, o limite superior é $U=\max_i\sum_jw_jP_i(\text{cruzamento}\mid p_j)$. Para qualquer prior $\lambda$, $D=\min_p\sum_i\lambda_iP_i(\text{cruzamento}\mid p)$ é limite inferior. O algoritmo de geração de colunas propõe árvores, prior e pesos com LP numérico; o verificador reavalia todas as massas, o orçamento inclusive em ramos nulos e a resposta de Bayes por frações racionais. A busca incompleta preserva $D\le T_H\le U$. O código usa a sentinela racional $H+1$ para representar cruzamento, fora do intervalo de perdas acumuladas $[0,H]$; a sentinela permanece absorvente para o indicador, mas o estado físico continua evoluindo.

**Corolário.** Para qualquer política e conjunto de instantes, a probabilidade de cruzamento domina o maior risco de excedência individual; pode ser estritamente maior. A lei cardinal aditiva para riscos em $[0,1]$ segue pela mistura uniforme de políticas de subfamílias: $A_k\ge\max(0,(\ell A_\ell-(\ell-k))/k)$. A implementação computa diretamente o perfil por subfamílias, sem depender desta cota.

## 3. Quantil de máximo regret médio e deriva temporal

**Teorema 2.** Para $0\le\alpha<1$, o menor $u$ tal que $T_H((tu)_{t=1}^H;J)\le\alpha$ é um dos valores possíveis de $(z-C_i(t))/t$. O conjunto finito de candidatos pode ser ampliado para incluir todas as somas de perdas por etapa, ignorando alcançabilidade e recursos. Entre pontos consecutivos deste suporte, todas as entradas do jogo são constantes; o cruzamento estrito torna a função de cauda contínua à direita. Busca binária certificada elimina limiares somente se $D>\alpha$ e aceita um superior somente com política verificada de $U\le\alpha$. A lista contém os limiares de todos os estados e modelos, e o maior é sempre factível. Uma interrupção retorna um intervalo. O quantil refere-se ao máximo iniciado em $t=1$; não é, em geral, uma medida de convergência assintótica, pois perdas iniciais permanecem no máximo. Para ignorar prefixos iniciais, use uma fronteira trivial $b_t=t$ nesses instantes na API de cruzamento.

**Teorema 3.** A redução por relógio (versão 1.6.25) preserva a lei conjunta de todos os prefixos de perdas. Para trajetórias exógenas de regimes escolhidas antes da interação, com orçamentos de variação ou número de mudanças, o aumento de estado $(x,t)$ é uma isomorfia probabilística dos históricos e perdas. Para cada prefixo, o comparador conhece a trajetória inteira, mas não os estados físicos. Assim a redução preserva o jogo de cruzamento e o quantil, inclusive o orçamento de aquisição. O verificador reconstrói todas as trajetórias admissíveis e o modelo aumentado. A cardinalidade, se solicitada, conta trajetórias e não regimes.

## 4. Teorema de concentração uniforme sem desconto

Sejam $D_s$ incrementos martingais de média condicional zero e amplitude condicional no máximo $w$. A amplitude é a diferença entre os extremos do suporte condicional, não um limite absoluto. Pelo lema de Hoeffding, $\exp(\lambda\sum_{s=1}^tD_s-t\lambda^2w^2/8)$ é um supermartingale não negativo. A desigualdade maximal de Ville, com $\lambda=4r/(nw^2)$, implica

$$\Pr(\exists t\le n:\sum_{s=1}^tD_s\ge r)\le e^{-2r^2/(nw^2)}.$$

Para $w=0$, a soma é identicamente zero e não há cruzamento estrito de zero. Para $t\in[2^j,2^{j+1})$, use $n=2^{j+1}$ e $\alpha_j=\alpha/((j+1)(j+2))$. Defina

$$r_j(w,\alpha)=w\sqrt{2^j\left\lceil\log_2\frac{(j+1)(j+2)}\alpha\right\rceil}.$$

Como $\ln x\le\lceil\log_2 x\rceil$ para $x\ge1$, a probabilidade de cruzamento estrito da fronteira em cada época é no máximo $\alpha_j$. A soma telescópica de $\alpha_j$ é $\alpha$. Logo, com probabilidade $1-\alpha$, simultaneamente para todo $t\ge1$, a soma martingal é no máximo $r_{\lfloor\log_2 t\rfloor}$. A raiz é arredondada racionalmente para cima em resolução $10^{-6}$. O verificador usa inteiros e frações, sem logaritmos em ponto flutuante. Essa fronteira tem ordem $O(w\sqrt{t(\log\log(et)+\log(1/\alpha))})$. A desigualdade clássica é uma aplicação simples de técnicas de stitching e concentração uniforme, não uma reivindicação de prioridade.

## 5. Certificado de deriva para controladores de memória finita

Um controlador determinístico de memória finita tem estado $j$, ação $a(j)$ e atualização $j'=f(j,o)$. Para cada modelo, constrói-se a cadeia aumentada $Z_s=(X_s,J_s)$, com matriz $P_i$ e custo $r_i(z)=c_i(x,a(j))$. Denote por $P_{i,a}^{X}$ a transição marginal física. Escolha dois potenciais racionais: $h$ sobre estados aumentados, $v$ sobre estados físicos. Certifique as desigualdades

$$r_i(z)+P_i h(z)-h(z)\le g^+,$$
$$c_i(x,a)+P_{i,a}^{X}v(x)-v(x)\ge g^-$$

em todos os estados, ações e modelos da classe. Para catálogo persistente, permite-se um par de potenciais por modelo; o controlador é o mesmo para todos. Para switching arbitrário, exige-se um par comum a todos os regimes. Defina $w$ como a maior amplitude de $h$ no suporte de uma transição aumentada admissível, $B=\mathrm{osc}(h)+\mathrm{osc}(v)$, e $g=g^+-g^-\ge0$.

**Teorema 4.** Com probabilidade pelo menos $1-\alpha$, simultaneamente para todos os instantes positivos,

$$R_t\le t g+B+r_{\lfloor\log_2 t\rfloor}(w,\alpha).$$

A cota também vale para um comparador que conhece a regra causal adversarial, se todos os kernels escolhidos pertencem à classe e as desigualdades são comuns. Não depende de ergodicidade, periodicidade ou independência de perdas. O comparador é o ótimo esperado para cada horizonte, não um comparador assintótico arbitrário.

**Prova.** Por telescopagem, a primeira desigualdade implica $Z_t^\pi\le tg^++h(Z_0)-h(Z_t)+\sum_{s<t}D_{s+1}$, com $D_{s+1}=h(Z_{s+1})-E[h(Z_{s+1})\mid\mathcal G_s]$, onde $\mathcal G_s$ contém o histórico físico e a escolha corrente de kernel antes da transição. Os incrementos têm amplitude condicional no máximo $w$ e média zero também em relação à filtração anterior por esperança iterada; a escolha pode ser reativa à ação, mas não ao resultado ainda não produzido. Pela segunda desigualdade, para qualquer política contrafactual a perda esperada é pelo menos $tg^--\mathrm{osc}(v)$, inclusive quando o mecanismo causal escolhe kernels diferentes no contrafactual. O ínfimo sobre todas as políticas conserva essa cota inferior. Subtraindo, e aplicando a desigualdade de concentração da seção 4, resulta a fronteira. QED.

Se $g=0$, o regret médio converge a zero na garantia uniforme, com fronteira sublinear. Em particular, a probabilidade de que o regret acumulado ultrapasse a fronteira em algum instante é no máximo $\alpha$. Isso não demonstra que o controlador é minimax para todos os horizontes; fornece uma garantia para uma política executável. Se $g>0$, a ausência de certificado sublinear não é uma prova de impossibilidade. A cota inferior do comparador é mais conservadora que o ótimo parcialmente observável, pois vale até para políticas com acesso aos estados físicos. O LP busca potenciais de deriva escalar, com uma âncora e caixa de magnitude $10^5$; o verificador recalcula $g^+$ como o máximo dos resíduos racionais e $g^-$ como o mínimo. Potenciais fornecidos pelo usuário também são aceitos. A amplitude e os spans são recalculados. O limite trivial $R_t\le t$ é sempre utilizado. O controlador não aprende online os potenciais; eles são testemunhas de análise.

Controles: cadeia iid Bernoulli com perda oculta $x$ e ação única; cadeia periódica determinística; estado absorvente raro; catálogo iid com parâmetros distintos; switching arbitrário sobre os mesmos kernels. O catálogo persistente aceita potenciais por modelo; o switching comum possui gap $1/2$ neste controle, o que não certifica sublinearidade. Potenciais globais podem ser conservadores em estados não alcançáveis.

## 6. Bandit simétrico aprendível em tempo ilimitado

Seja a família de dois braços com recompensas Bernoulli independentes condicionais às ações, médias $1/2+\delta,1/2-\delta$ ou as mesmas trocadas, $0\le\delta\le1/2$. Transformando o feedback do segundo braço pelo complemento, a sequência de sinais é iid Bernoulli de parâmetro $1/2\pm\delta$, independentemente da adaptação das ações. A política de maioria utiliza os sinais anteriores, aleatorizando em caso de empate. Defina pseudo-regret pela soma das diferenças de médias de perdas (a perda por etapa usada no controle `coin` do Core). A variante realizada soma as perdas Bernoulli observadas e subtrai a perda esperada do braço ótimo; ela é um teorema analítico adicional e não uma reinterpretação das perdas determinísticas por ação no controle `coin`.

**Teorema 5 (taxa superior).** Aplique a fronteira de concentração da seção 4 aos dois sinais do desvio centrado, com orçamento total $a$, metade em cada direção. Depois de $s$ sinais, uma ação errada implica $s\delta\le |S_s-s(1/2\pm\delta)|$. No intervalo $2^j\le s<2^{j+1}$ a perda relativa por erro é portanto no máximo $\min(1,2r_j(1,a/2)/2^j)$. A decisão inicial custa no máximo um. Para todo $T\ge1$, com probabilidade pelo menos $1-a$,

$$R_T^{\mathrm{pseudo}}\le 1+\sum_{j:2^j<T} \min(2^j,T-2^j)\min(1,2r_j(1,a/2)/2^j).$$

A soma das raízes cresce geometricamente, salvo o termo lentamente variável em $j$, produzindo ordem $O(\sqrt{T(\log\log(eT)+\log(1/a))})$. A política não precisa conhecer $\delta$, $T$ ou $a$. Para perda realizada, some uma segunda fronteira unilateral de largura 1 para o martingale de diferenças entre perdas realizadas e suas médias condicionais. Use $a=\alpha/2$ para pseudo-regret e $\alpha/2$ para o martingale. Para horizonte fixo, a cota esperada da versão 1.6.24, $E[R_T^{\mathrm{pseudo}}]\le\min(T/2,\lceil\sqrt T\rceil+1)$, dá por Markov uma cota $O(\sqrt T/\alpha)$; na variante realizada, acrescente a cota de Hoeffding fixa usando a metade de $\alpha$. O verificador reporta a melhor das duas cotas para horizonte fixo, sem confundi-la com a garantia uniforme. Nenhuma dessas cotas é declarada a constante ótima geral.

**Teorema 6 (taxas inferiores).** Para o pseudo-regret em horizonte fixo, escolha $m=\lceil\sqrt T\rceil$, $\delta=1/(8m)$. A afinidade de Hellinger dos dois sinais Bernoulli é $\sqrt{1-4\delta^2}$. A distância TV das leis de $T$ sinais é no máximo $\sqrt{1-(1-4\delta^2)^T}\le2\delta\sqrt T\le1/4$. Acrescentar uma semente privada independente e transformar os sinais em ações não aumenta TV. O evento de escolher o primeiro braço pelo menos $T/2$ vezes e seu complemento implicam que, em um dos dois modelos, o agente erra pelo menos $T/2$ vezes com probabilidade no mínimo $(1-1/4)/2=3/8$. Assim, para $\alpha<3/8$, o quantil minimax de horizonte fixo é pelo menos $T/(8m)$. Na variante realizada, em $\delta=0$, todas as políticas têm perdas Bernoulli justas. Para a soma $S$ de $T$ Rademachers independentes, $E S^2=T$, $E S^4=3T^2-2T$. Paley–Zygmund fornece $\Pr(S^2\ge T/4)\ge3/16$; pela simetria, $\Pr(S\ge\sqrt T/2)\ge3/32$. O regret realizado é $S/2$, de modo que o quantil é pelo menos $\lfloor\sqrt T\rfloor/4$ quando $\alpha<3/32$. Os limites são para todo algoritmo no modelo especificado, não apenas a política de maioria. Para confiança fixa nesses intervalos, os limites fixos são de ordem $\Theta(\sqrt T)$, enquanto a fronteira uniforme demonstrada é de ordem $\sqrt{T\log\log T}$; não se reivindica optimalidade universal da fronteira uniforme.

## 7. Impossibilidades em horizonte ilimitado

**Teorema 7.** No lock-in endógeno (versão 1.6.27), a regra adversarial observa a primeira ação entre $m$ e escolhe um regime absorvente de custo zero ou um, sem alterações posteriores. Se pelo menos uma ação é favorável, a distribuição do regret contra o melhor comparador esperado tem valores $0,t$ em cada prefixo. A escolha uniforme inicial limita a probabilidade da trajetória desfavorável por $q=1-1/m$. Um adversário que torna favorável apenas a ação de menor probabilidade fornece a igualdade. Para uma fronteira não negativa $b_t$, o risco minimax uniforme é $q$ se existe um instante com $b_t<t$, e zero caso contrário. Se a fronteira tem um valor negativo, a regra que produz regret zero em todas as execuções garante cruzamento com probabilidade um. Em particular, qualquer fronteira não negativa $o(t)$ exige probabilidade de falha pelo menos $q$, sem nenhuma mudança de regime após a primeira ação. A API verifica a expressão sobre qualquer lista finita de fronteiras; a conclusão infinita segue analiticamente para toda fronteira sublinear não negativa.

**Teorema 8.** Com ação única e estado oculto absorvente Bernoulli de parâmetro $p$, o custo esperado ótimo é $pt$, e $R_t=(X-p)t$. Seu valor esperado é zero em todo horizonte. A probabilidade de cruzamento é $(1-p)\mathbf1_{\exists t:-pt>b_t}+p\mathbf1_{\exists t:(1-p)t>b_t}$. Para $0<p<1$ e fronteira não negativa sublinear, o risco é exatamente $p$ em horizonte ilimitado. Nem o conhecimento integral do kernel elimina essa variabilidade de realização. Os controles com 10% de probabilidade de perda persistente são limites de impossibilidade, não resultados de simulação.

## 8. APIs, verificação e limites de recursos

- `anytime_regret(models,horizon,boundary,action_costs=None,budget=None,profile=False,compare_open_loop=False,rounds=32,tol='0')`: fronteira arbitrária, certificado primal-dual; até 64 modelos, 12 etapas, e oito modelos para perfil completo, sujeitos aos limites Bellman já existentes.
- `anytime_quantile(models,horizon,alpha='1/20',...)`: quantil do máximo de regret médio; até 4.096 limiares candidatos e 64 verificações.
- `nonstationary_anytime_regret(...,boundary=...,alpha=None)`: trajetórias exógenas com até 64 trajetórias, ou `alpha` para quantil; limites do aumento por relógio herdados.
- `undiscounted_controller(models,controller,horizons,alpha='1/20',switching=False,potentials=None)`: até 32 estados de memória e 128 estados aumentados, catálogo até 64 modelos, sem orçamento de aquisição no horizonte ilimitado. A classe switching requer estados e alfabetos comuns; o adversário deve escolher antes da realização da transição. Não é um solucionador de controladores ótimos em POMDPs arbitrários.
- `undiscounted_bandit(horizons,alpha='1/20',realized=False)`: limites analíticos da família simétrica, até 256 horizontes consultados e $10^{12}$ etapas, sem simulação das trajetórias; a fórmula vale para todos os horizontes, não apenas os consultados.
- `undiscounted_lockin(actions,boundary)` e `undiscounted_persistent(probability,boundary)`: resultados analíticos exatos para fronteiras finitas, até 100 mil instantes.

A verificação usa `mobs.verify.verify_job`. Para o cruzamento, a recursão racional é compartilhada com o proponente, mas os testes incluem enumeração independente de árvores e avaliação de leis por trajetórias físicas. A busca de potenciais utiliza SciPy, e a verificação não depende de SciPy ou NumPy. Garantias de concentração são cotas, não igualdades de ótimo; contabilizadas como não exatas. A versão não resolve universalmente o regret ilimitado para POMDPs arbitrários, nem a síntese de controladores ótimos, acoplamentos contrafactuais multi-mundo ou CVaR dinâmico. O contrato probabilístico ilimitado usa referência esperada; não transfere automaticamente as cotas a comparadores de trajetória aleatória. Revisão científica externa e formalização Lean permanecem pendentes.

## 9. Referências

- Howard, S. R.; Ramdas, A.; McAuliffe, J.; Sekhon, J. *Time-uniform Chernoff bounds via nonnegative supermartingales*. Probability Surveys 17, 257–317, 2020. DOI: [10.1214/18-PS321](https://doi.org/10.1214/18-PS321).
- Howard, S. R.; Ramdas, A.; McAuliffe, J.; Sekhon, J. *Time-uniform, nonparametric, nonasymptotic confidence sequences*. Annals of Statistics 49(2), 1055–1080, 2021. DOI: [10.1214/20-AOS1991](https://doi.org/10.1214/20-AOS1991).
- *Concentration of Cumulative Reward in Markov Decision Processes*. JMLR 26, 2025. [Artigo](https://www.jmlr.org/papers/v26/24-2047.html).
- Documentação interna: [regret](MINIMIZACAO_OTIMA_REGRET.md), [leis cardinais assintóticas](LEIS_CARDINAIS_ASSINTOTICAS.md), [alta probabilidade](REGRET_ALTA_PROBABILIDADE.md), [não estacionariedade](APRENDIZAGEM_NAO_ESTACIONARIA.md), [regret endógeno](REGRET_PROBABILISTICO_ENDOGENO.md).
