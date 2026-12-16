# Regret probabilístico sob adversários endógenos

MOBS Core 1.6.31 — extensão de `ADVERSARIOS_ENDOGENOS.md`, `REGRET_ALTA_PROBABILIDADE.md` e `OTIMIZACAO_GERAL_CVAR.md`.

## 1. Objeto e contrato informacional

Fixe horizonte inteiro $H\ge1$, desconto $0<\beta\le1$, estados físicos $X$, ações $A$, observações $O$, distribuição inicial comum $\mu$ e catálogo de regimes $j\in J$. Cada regime fornece $M_{j,a}(x;o,y)$, uma linha estocástica conjunta, e perda racional $c_j(x,a)\in[0,1]$. O orçamento de ação é rígido por trajetória, incluindo histórias de probabilidade zero. O adversário conserva o orçamento de mudanças $S$ e o orçamento $V$ da semimétrica máxima de TV de linhas e deslocamento de perdas definida em `nonstationary_contract.metric`. A primeira escolha de regime não consome mudanças.

Uma política determinística é uma árvore de ações e ramificações por observação. O decisor não observa diretamente o regime, o estado físico, o custo acumulado ou a semente adversarial, salvo informação dedutível do histórico. Uma política aleatorizada escolhe privadamente uma árvore antes do episódio; a distribuição dessa árvore é conhecida pela natureza, sua realização não. Para um agente com memória perfeita, toda aleatorização comportamental finita pode ser implementada amostrando previamente as escolhas em todos os nós. Essa representação não concede à natureza acesso às escolhas não realizadas.

A natureza escolhe uma **regra causal determinística completa** $\sigma$ antes da realização da semente do agente. Ela pode reagir ao histórico de acordo com um de três contratos:

- `oblivious`: trajetória de regimes fixada antes da interação;
- `pre`: regime escolhido após conhecer o passado, antes de conhecer a ação atual realizada;
- `post`: regime escolhido após conhecer também a ação atual realizada.

Em `pre` e `post`, `state_information=True` permite à natureza observar os estados físicos correntes e passados (por sua árvore com memória perfeita). Sem isso, a natureza conhece apenas seu próprio histórico de escolhas, ações e observações públicas. O mesmo orçamento é imposto a **todos** os ramos admissíveis, inclusive aos contrafactuais. Uma escolha de regime não é automaticamente anunciada ao agente. As perdas não são observações adicionais.

## 2. Oráculo contrafactual e distribuições de regret

Seja $Z_p^\sigma=\sum_{t<H}\beta^t c_{j_t}(X_t,A_t)$ a perda aleatória de um plano puro $p$. Denote sua lei por $L_{\sigma,p}$ e seu valor esperado por $J(p,\sigma)$. Para cada regra causal, o custo ótimo é

$$C(\sigma)=\min_{p\in\mathcal P}J(p,\sigma).$$

A classe de comparação tem os mesmos recursos e informações do agente; o comparador conhece $\sigma$, não o estado oculto. O mínimo em planos puros basta pois o objetivo do comparador é a esperança. O oráculo **reexecuta a regra**, não a sequência de regimes realizada por outra política. As ações alternativas podem induzir regimes diferentes.

Há três referências:

1. `expected_oracle`: $R_p^\sigma=Z_p^\sigma-C(\sigma)$;
2. `independent_oracle`: $R_p^\sigma=Z_p^\sigma-\widetilde Z_{p^*(\sigma)}^\sigma$, com execuções independentes condicionadas à regra, e $p^*(\sigma)$ o primeiro plano esperadamente ótimo na ordem determinística gerada por `endogenous_contract.plans`;
3. `independent_worst_optimal`: o adversário também escolhe um plano puro $p^*$ entre todos os minimizadores de esperança para cada regra. Para funcionais lineares na lei, qualquer mistura dos minimizadores está coberta pelos extremos puros. Para CVaR, o contrato por cenário considera apenas pares puros (regra, comparador), enquanto `mixture` admite misturas desses pares. Isso não é a mesma classe que permitir misturas de comparadores dentro do critério por cenário.

A distribuição no segundo e terceiro casos é a convolução da lei da perda com a reflexão da lei do comparador. Em todos os casos a esperança é $J(p,\sigma)-C(\sigma)\ge0$. Se o agente usa mistura $w$, a lei final é a mistura das leis, não a distribuição da média das perdas. Pode haver regret negativo em trajetórias particulares.

**Escopo da aleatorização adversarial.** Para cauda, excesso e média, uma mistura de regras determinísticas não melhora o supremo quando o comparador é definido condicionalmente à regra sorteada. Isso decorre da linearidade na lei; não significa que um comparador que conheça apenas a distribuição sobre regras tenha o mesmo valor. O módulo não presume acoplamento por ruído compartilhado, independência incondicional entre políticas diante de regra sorteada, ou conhecimento da semente privada do agente pelo adversário.

## 3. Teorema da redução a jogo finito de leis

Para cada regra (ou par regra/oráculo no terceiro contrato) $i$, seja $P_{ip}$ a lei racional do regret do plano puro $p$. Para $u\in\mathbb R$, use

$$g_u(r)=\mathbf1\{r>u\},\qquad h_u(r)=(r-u)_+.$$

Para `objective=mean` use $g(r)=r$. O custo matricial é $G_{ip}=\sum_r P_{ip}(r)g(r)$. Com $\pi$ representada pela mistura $w$,

$$V=\min_{w\in\Delta(\mathcal P)}\max_i\sum_p w_pG_{ip}.
$$

**Demonstração.** A regra é fixada independentemente da semente privada. Condicionando nessa semente, cada execução corresponde a um plano puro. Por esperança iterada, a lei de regret é $\sum_pw_pP_{ip}$. Os três funcionais são lineares nessa lei. A classe de regras puras é finita, logo a dualidade do jogo matricial fornece

$$V=\max_{\lambda\in\Delta}\min_p\sum_i\lambda_iG_{ip}.$$

Assim, a prior racional sobre quaisquer regras admissíveis fornece $D$, e uma mistura racional de planos fornece $U$ quando avaliada sobre toda a classe. O verificador não utiliza a declaração de optimalidade do LP. Ele calcula

$$D=\min_p\sum_i\lambda_iG_{ip},\qquad U=\max_i\sum_pw_pG_{ip}.$$

Se $D=U$, a optimalidade está certificada. Para `mean`, o problema coincide com a versão de regret contrafactual esperado de 1.6.27. A igualdade foi verificada para os três contratos temporais.

## 4. Teorema do quociente por alcance comum

A enumeração ingênua de regras causais cresce mais rapidamente que a enumeração de trajetórias. Um nó adversarial pode ter um ramo para cada estado observado, ação e observação. É indispensável preservar todos os históricos possíveis para qualquer plano admissível, e não somente os alcançados pela política candidata.

Para uma escolha de regime $j$, ação $a$ e observação $o$, e conjunto de estados fisicamente possíveis $S_x$, defina

$$S'_x(j,a,o)=\{y:\exists x\in S_x, M_{j,a}(x;o,y)>0\}.$$

Se a natureza observa o estado, particione $S_x$ por estado corrente antes de aplicar a atualização. Para cada história, a lista de ações factíveis decorre do orçamento e da existência de uma extensão de menor custo. Todas as ações factíveis são escolhas possíveis de algum plano puro naquele histórico.

**Teorema.** Alterar uma regra somente em nós de alcance vazio para **todos** os planos admissíveis preserva simultaneamente o vetor $(L_{\sigma,p})_p$. É suficiente enumerar todas as escolhas em nós com suporte não vazio e completar os demais pela primeira escolha admissível, recursivamente.

**Prova.** Indução na profundidade. A distribuição inicial tem suporte conhecido. Para cada história e cada escolha do regime, toda massa que pode alcançar o próximo nó está contida em $S'_x$. Se esse conjunto é vazio, nenhuma extensão do plano pode produzir massa nesse nó. Uma alteração ali não contribui para nenhuma lei de perda. Nos outros nós todas as opções de regime permitidas são enumeradas e os orçamentos atualizados. Em folhas de horizonte, as perdas acumuladas determinam a lei. A indução mantém as leis de todos os planos e, portanto, também o oráculo esperado e os comparadores ótimos. Completar nós vazios com escolhas legais preserva a admissibilidade em ramos de probabilidade zero. $\square$

O código calcula produtos cartesianos truncados em `limite+1` para distinguir exaustão de interrupção. Cada operação de truncamento preserva um prefixo enumerativo; se a cardinalidade final não ultrapassa o limite, nenhum ramo efetivo foi omitido. A implementação também elimina duplicatas do **vetor completo de leis de regret**, não apenas das médias, e mantém uma regra representante e o índice de comparador correspondente.

A validação comparou 1.024 árvores não podadas com 64 representantes no controle binário reativo de duas etapas: os conjuntos de vetores de leis coincidiram exatamente. A deduplicação produziu 45 linhas distintas de regret. No controle ruidoso, os 1.024 representantes continuaram necessários à cobertura, gerando 945 linhas distintas.

Não se afirma complexidade polinomial geral. A poda depende de zeros reais do kernel. A árvore de natureza pode ser enorme mesmo quando o espaço físico é pequeno.

## 5. Teorema da certificação sob enumeração incompleta

Defina o piso e teto uniformes de perda por trajetória

$$l=\sum_{t<H}\beta^t\min_{j,a,x}c_j(x,a),\quad h=\sum_{t<H}\beta^t\max_{j,a,x}c_j(x,a),\quad B=h-l.$$

Tanto a perda do oráculo independente quanto o custo esperado ótimo são pelo menos $l$. Logo $R\le Z-l\le B$. Para qualquer função não decrescente $g$ das usadas acima,

$$\sup_\sigma\mathbb E[g(R)]\le\sup_\sigma\mathbb E[g(Z-l)]\le g(B).$$

A primeira desigualdade é pontual, inclusive quando a referência é independente. O lado intermediário é calculado exatamente sobre toda a classe causal para a política candidata. A recursão usa massas positivas sobre (subárvore de plano, estado físico, perda acumulada). As massas associadas à mesma informação da natureza permanecem agrupadas. Ao final aplica-se $g(z-l)$. Para uma natureza antecipada, a operação local é $\max_j\sum_aT_j(a)$; para a reativa, $\sum_a\max_jT_j(a)$. A distribuição da observação e os orçamentos são propagados em cada ramo. Quando a natureza observa estados, a recursão é separada por estado corrente, sem expor indevidamente a semente do agente ou a perda oculta. O caso exógeno usa todas as trajetórias admissíveis dentro do limite de trabalho.

Se a recursão atinge o limite de trabalho, usa-se a cota de faixa $g(B)$; não se confunde o maior valor observado na amostra de regras com um máximo global. Uma prior sobre as regras examinadas ainda certifica $D$. Portanto mesmo uma enumeração incompleta pode fechar um intervalo quando a relaxação superior e a testemunha inferior coincidem. Controle: dois regimes idênticos com perda persistente rara; uma regra examinada, probabilidade de excedência exata $1/10$, certificada pela relaxação integral da perda.

Limites de construção da matriz ou do suporte podem produzir rejeição explícita por recursos; isso não é um certificado de inviabilidade matemática. A implementação não garante busca eficiente de contraexemplos para uma família grande.

## 6. Teorema do quantil finito e certificação de perfis

Sejam os pontos ordenados $r_1<\cdots<r_m$ da união dos suportes de todas as leis. A probabilidade minimax de excedência estrita $T(u)$ é não crescente e constante em $[r_i,r_{i+1})$. Para $0\le\alpha<1$ o quantil minimax é atingido em um ponto do suporte:

$$Q(\alpha)=\min\{r_i:T(r_i)\le\alpha\}.$$

Um certificado $D_i>\alpha$ exclui $r_i$ e todos os pontos anteriores; $U_i\le\alpha$ garante uma política admissível naquele ponto. A busca binária verifica limites, não tolerâncias numéricas. Em enumeração parcial, o quantil do jogo restrito é uma cota inferior para o quantil integral. A próxima posição na malha restrita após uma exclusão continua sendo limite inferior (é o quantil do jogo restrito que precisa superar a posição). A faixa global $B$ é sempre uma cota superior. O algoritmo distingue uma política adequada apenas às regras examinadas de uma política globalmente certificada.

Para cardinalidade de regimes,

$$A_k(u)=\max_{1\le |J|\le k}\min_w\sup_{\sigma\in\Sigma(J)}\Pr(R>u).$$

A família $\Sigma(J)$ se incorpora a $\Sigma(J')$ se $J\subseteq J'$, pois a classe do comparador não depende dos regimes disponíveis à natureza e a mesma regra continua admissível. Assim o perfil é não decrescente. Perfis completos são reconstruídos com cobertura explícita de todas as subfamílias; ordens até quatro regimes são suportadas. Não transferimos as leis binomiais de decodificação terminal para essa classe estratégica, nem presumimos que a primeira ordem seja zero: ruído aleatório intrínseco pode gerar cauda positiva mesmo com um regime.

## 7. Teorema do lock-in causal de alta probabilidade

Classe particular: um estado, $m\ge2$ ações iniciais, dois regimes com perdas constantes zero e um, sem mudanças posteriores. A natureza reativa pode escolher o regime em função da primeira ação. Não há efeitos adicionais. Seja $C_H=\sum_{t<H}\beta^t$ e $q=1-1/m$.

Para qualquer política há uma ação inicial de probabilidade no máximo $1/m$. A natureza pode reservar o regime bom exclusivamente a essa ação; o comparador a escolhe e tem custo zero. O regret vale $C_H$ com probabilidade pelo menos $q$ e zero caso contrário. A distribuição uniforme inicial garante, para toda regra, que a perda de regret tenha distribuição estocasticamente dominada por $q\delta_{C_H}+(1-q)\delta_0$. As regras que não possuem ação boa geram regret zero, pois o próprio oráculo tem custo $C_H$. Conclui-se simultaneamente:

$$T(u)=\begin{cases}1,&u<0\\q,&0\le u<C_H\\0,&u\ge C_H,\end{cases}$$

$$Q(\alpha)=C_H\mathbf1_{\{\alpha<q\}},\quad E(u)=(1-q)(-u)_++q(C_H-u)_+,\quad \mathbb ER=qC_H,$$

$$\mathrm{CVaR}_{\alpha}=C_H\min(1,q/\alpha).$$

Com natureza antecipada ou exógena e zero mudanças, todas as ações induzem a mesma perda e o regret é zero. Os três contratos de oráculo coincidem nessa classe determinística. Em particular, nenhuma garantia $o(H)$ de alta probabilidade é possível nessa classe reativa para $\alpha<q$, mesmo com orçamento de mudanças zero. O resultado não é uma afirmação universal sobre todos os adversários de memória limitada. A escolha inicial pode ter efeito irreversível no estado adversarial (regime fixado).

**Erro de trajetória congelada.** Se a ação realizada foi ruim e o regime escolhido foi desfavorável, congelar a trajetória faria a perda de todas as ações alternativas ser $C_H$ e produziria regret zero; a regra causal, ao contrário, permitiria ao comparador escolher a ação que induz o regime bom. Os controles computacionais e o teste dedicado detectam exatamente essa diferença.

## 8. Separação de desempate entre oráculos

Um regime, dois estados equiprováveis, duas ações, uma decisão. A ação arriscada produz perdas 0 e 1; a segura produz perda $1/2$ sempre. Ambas têm esperança $1/2$. Para $u=0$ o oráculo esperado permite ao agente escolher a segura e eliminar excedência. O oráculo independente fixado na arriscada dá à ação arriscada probabilidade $1/4$, e à segura $1/2$; o ótimo é $1/4$. Se a natureza escolhe também a referência ótima, com $p$ a probabilidade da ação arriscada, os riscos são $1/2-p/4$ e $p/2$. O equilíbrio $p=2/3$ produz $1/3$. Os três valores foram fechados exatamente. Todos possuem o mesmo valor de regret esperado zero. O desempate precisa, portanto, integrar o contrato probabilístico.

## 9. CVaR estático de regret endógeno

Para massa superior $a\in(0,1]$ escreva $\phi_t(z)=t+(z-t)_+/a$. Implementamos

$$V_a=\min_w\max_i\min_{t_i}\sum_p w_p\mathbb E_{ip}\phi_{t_i}(R),$$

$$W_a=\min_w\min_t\max_i\sum_p w_p\mathbb E_{ip}\phi_t(R).$$

A segunda expressão corresponde ao pior CVaR de uma mistura de regras (ou pares regra/comparador). Para uma política fixa, o intercâmbio $\sup_\lambda\min_t=\min_t\sup_\lambda$ segue do minimax em um simplex compacto e intervalo compacto de limiares; a dependência em $\lambda$ é linear e em $t$ convexa. $V_a\le W_a$. A mistura das leis ocorre antes de calcular o CVaR. Não é correto usar a média dos CVaRs de planos puros como objetivo linear.

Os limiares separados podem ser escolhidos na união dos suportes de cada linha; o limiar comum pode estar fora dessa união. Para uma caixa de limiares $[l_i,h_i]$, a relaxação usa $\phi_{\operatorname{clamp}(z,l_i,h_i)}(z)$, que é o mínimo pontual de $\phi_t(z)$ na caixa. Um jogo matricial fornece a cota inferior em cada caixa. A árvore de partição cobre todo o domínio dos limiares, e o verificador calcula o máximo entre a cota do nó e o mínimo das cotas dos filhos. O valor superior é obtido das leis reais de uma política candidata. Para cobertura parcial, escolhe-se um limiar comum $t$ e usa-se $t+a^{-1}\sup_\sigma\mathbb E[(Z-l-t)_+]$, limitado por $B$.

Cota adicional no critério `mixture`: fixe uma prior sobre linhas, calcule o CVaR da lei mista de cada plano puro e tome o menor valor. O CVaR é côncavo na mistura de leis (ínfimo de funcionais afins); sua minimização sobre o simplex não é menor do que o mínimo nos vértices. A prior é proposta por jogos lineares de cauda/média ou pela avaliação da política candidata, e sua cota é recalculada exatamente. O módulo não estende essa cota ao critério por cenário.

Controle de duas leis de regret com média zero, mesma distribuição inicial e perdas trocadas: $(-3/4,1/4)$ com probabilidades $(1/4,3/4)$ e $(-1/4,3/4)$ com probabilidades $(3/4,1/4)$. A massa de cauda $1/2$ produz $V=1/4$ e $W=3/8$. No lock-in de três decisões, dois braços e massa $3/4$, ambos os critérios são 2. Interromper após um nó fornece $[3/2,2]$ por cenário.

## 10. Teorema da extensão infinita descontada

A extensão genérica é restrita ao **oráculo esperado**, $0<\beta<1$, ações de custo de recurso zero e orçamentos globais de natureza iguais aos do prefixo normalizado (não reinicializados no tempo $H$). Toda regra finita estende-se conservando o último regime em cada ramo; toda política finita estende-se por ações livres. Reciprocamente, qualquer prefixo admissível de uma regra infinita pertence à classe finita. O restante da perda é não negativo e não excede $b_H=\beta^H/(1-\beta)$, tanto para a política quanto para o oráculo. Assim $C_H\le C_\infty\le C_H+b_H$ e

$$|R_\infty-R_H|\le b_H.$$

Tomando supremos e ínfimos com as extensões/restrições válidas, obtemos

$$T_H(u+b_H)\le T_\infty(u)\le T_H(u-b_H),\quad Q_H(\alpha)-b_H\le Q_\infty(\alpha)\le Q_H(\alpha)+b_H.$$

O verificador confirma os deslocamentos e a igualdade dos contratos de prefixo. Não se transfere automaticamente a garantia ao comparador de execução independente, porque o comparador ótimo e sua lei podem mudar com o horizonte. Não se presume continuidade da cauda em seus átomos, nem convergência uniforme de quantis sem hipóteses. Horizonte infinito sem desconto está fora deste módulo.

## 11. Implementação e reprodução

`endogenous_tail_contract.py`: preparação e enumeração de regras, leis forward, banco de vetores, relaxação de perda, verificação de jogos, quantis, perfis, lock-in e extensão descontada. `endogenous_tail.py`: interfaces e propostas por programação linear. `endogenous_cvar_contract.py` e `endogenous_cvar.py`: verificação e busca de limiares. O verificador é Python padrão, usa `Fraction` e reconstrói o banco de leis e a cobertura a partir da entrada; não importa NumPy ou SciPy. Ele compartilha a enumeração estrutural com o solucionador; testes separados com enumeração não podada e avaliação forward do módulo esperado fornecem controle cruzado, não formalização independente em provador.

```python
from mobs.endogenous_tail import endogenous_tail_regret, endogenous_quantile_regret
from mobs.endogenous_benchmark import lockin_models
from mobs.verify import verify_job
j = endogenous_tail_regret(lockin_models(), 3, timing='post', max_switches=0)
print(verify_job(j)['bounds'])  # [Fraction(1, 2), Fraction(1, 2)]
q = endogenous_quantile_regret(lockin_models(), 3, timing='post', max_switches=0, alpha='1/4')
print(verify_job(q)['bounds'])  # [Fraction(3, 1), Fraction(3, 1)]
```

```bash
python -m mobs run examples/endogenous_tail.json --out causal_result.json
python -S -m mobs.verify causal_result.json
python -S -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

| Interface | Objetivo |
|---|---|
| `endogenous_tail_regret` | Excedência estrita, excesso esperado ou média |
| `endogenous_quantile_regret` | Quantil minimax, inclusive massa de fronteira |
| `endogenous_tail_profile` | Perfil completo por número de regimes |
| `endogenous_tail_lockin` | Família analítica, cauda, quantil, excesso, média e CVaR |
| `endogenous_discounted_tail` | Cauda infinita, oráculo esperado |
| `endogenous_discounted_quantile` | Quantil infinito, oráculo esperado |
| `endogenous_cvar` | CVaR estático por regra ou mistura |

### Limites operacionais

Os limites herdados são até oito regimes, quatro estados, quatro ações, quatro observações, seis etapas, 256 planos puros e 300 mil unidades conservadoras para a recursão causal (com condições adicionais). A enumeração admite até 4.096 representantes solicitados (1.024 padrão), reduzidos por limite conservador de trabalho. O banco de leis tem limite de 500 mil células e 3 milhões de produtos de convolução; suporte por lei e união de pontos de quantil até 4.096. A relaxação usa até um milhão de unidades de trabalho, senão usa a faixa. O CVaR admite até 64 linhas de leis distintas e 127 nós de partição; perfis completos até quatro regimes. O lock-in analítico admite até dez mil etapas e mil ações. Limites podem exigir reformulação ou retornar intervalos; não são afirmações de impossibilidade do problema matemático.

O escopo é catálogo finito e regra causal determinística; randomização de regra é interpretada condicionalmente como explicado acima. Não há solucionador geral de adversários contínuos, acoplamento contrafactual compartilhado, CVaR dinâmico aninhado, adversários que observam a semente privada ou alta probabilidade sem desconto em horizonte infinito. Não há garantia universal de regret sublinear. Todos os benchmarks são sintéticos. A investigação de originalidade bibliográfica, validação externa e formalização Lean estão pendentes.

### Referências e relação com literatura

- Arora, R.; Dekel, O.; Tewari, A. *Online Bandit Learning against an Adaptive Adversary: from Regret to Policy Regret*. ICML 2012. https://arxiv.org/abs/1206.6400. Fundamentação do contraste entre regret ordinário e de política sob adversários adaptativos.
- Nguyen-Tang, T.; Arora, R. *Learning in Markov Games with Adaptive Adversaries: Policy Regret, Fundamental Barriers, and Efficient Algorithms*. https://arxiv.org/abs/2411.00707. Barreiras de aprendizagem e adversários adaptativos em jogos de Markov.
- Rockafellar, R. T.; Uryasev, S. *Optimization of Conditional Value-at-Risk*. Journal of Risk 2(3), 2000. Formulação variacional de CVaR, utilizada na extensão anterior e aqui aplicada a leis contrafactuais.

Os teoremas aqui enunciados descrevem os contratos implementados e seus argumentos de correção. Não se reivindica prioridade científica sobre dualidade minimax, CVaR, programação dinâmica, alcance de árvores de jogos ou policy regret.
