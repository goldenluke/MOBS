# CVaR dinâmico aninhado: especificação, síntese e certificação

MOBS Core 1.6.35. Núcleo abstrato. Todas as perdas são custos a minimizar. `alpha` é a massa da cauda superior, não a confiança. O CVaR estático da versão anterior permanece disponível; não é substituído por esta medida.

## 1. Risco condicional e testemunhas duais

Para uma lei discreta p e valores z, a medida $\rho_\alpha(z)=\min_\eta[\eta+\sum_jp_j(z_j-\eta)_+/\alpha]$ coincide com $\max\{q\cdot z:0\le q_j\le p_j/\alpha,\sum q_j=1\}$. A prova segue da desigualdade $q\cdot z\le\eta+\sum p_j(z_j-\eta)_+/\alpha$ e do preenchimento da cauda dos maiores valores até massa alpha, fracionando o último átomo. O módulo `tail` calcula q e o limiar eta racionalmente e verifica a igualdade. Átomos de probabilidade zero não alteram o resultado. Monotonicidade, invariância por translação, homogeneidade positiva e subaditividade seguem da representação dual. Em particular, a medida é 1-Lipschitz na norma supremo.

## 2. Árvore, consistência temporal e envelope global

Em uma árvore estocástica com perdas locais c em [0,1], fator beta em (0,1] e níveis alpha_t, a recursão é V(h)=c(h)+beta rho_alpha_t(V(hj)); nas folhas V=c. Os filhos possuem probabilidades conhecidas. A composição é monotônica: se os valores futuros de duas políticas forem ordenados em todos os nós, a ordem se preserva nos ancestrais. Essa é a propriedade de consistência temporal da medida; ela não prova consistência de reotimização de todo jogo com modelos persistentes desconhecidos ou restrições de informação. A distribuição estática do total descontado é calculada independentemente.

**Teorema 1 (envelope de densidades).** Para uma árvore de profundidade d, com níveis determinísticos alpha_t, $E Z\le V\le CVaR_{\prod_{t=0}^{d-1}\alpha_t}(Z)$, sendo Z a perda descontada total. Prova: a representação dual permite selecionar independentemente uma linha distorcida em cada nó. A densidade de uma folha em relação à lei original é o produto das razões q/p no caminho (p=0 implica q=0). A densidade tem esperança 1 e não excede o inverso do produto das massas de cauda. Folhas precoces equivalem a completar o caminho com transições determinísticas. A lei nominal é admissível. A invariância por translação e homogeneidade justificam acumular as perdas descontadas na folha. Isso demonstra os limites. Não se afirma igualdade geral com o envelope.

**Contraexemplos.** Dois sorteios sucessivos de probabilidade 1/2, perda 1 apenas no ramo duplamente positivo: média 1/4, CVaR estático a alpha=1/2 igual a 1/2, aninhado igual a 1. No segundo exemplo, um ramo com probabilidade 1/2 tem perda 1/2 certa, o outro possui perda 1 com probabilidade condicional 1/10 e zero caso contrário. O aninhado é 1/2, o estático é 11/20. Logo não há ordem universal para o mesmo alpha.

## 3. POMDP: duas filtrações explicitamente distintas

Os modelos seguem o contrato anterior: `n_states`, `actions`, `observations`, `initial`, `rows` (ordem ação x estado; dentro da linha observação x estado seguinte), `losses` (ação x estado). A política observa apenas a história de ações e observações, com orçamento rígido em todos os ramos, inclusive de probabilidade zero. O modelo é escolhido antes da interação. O risco pode ser avaliado segundo dois contratos:

* `physical`: para um plano determinístico p=(a,p_o), o vetor de continuação no estado x é $v_t(x)=c_a(x)+\beta\rho_{\alpha_t}((v_{t+1}^{p_o}(y))_{o,y};M_a(x;o,y))$. Aplica-se `latent_alpha` à lei inicial de x. O avaliador utiliza a filtração física; isso **não** concede ao decisor acesso ao estado. O último mapa de transição atua sobre zero. A recursão é exata por indução para um plano fixo.
* `observable`: a distribuição não normalizada de (estado,perda acumulada descontada) é propagada para cada história observável. No fim, aplica-se `latent_alpha` à distribuição condicional do total ainda não revelado. A seguir, compõem-se os mapas condicionais sobre as observações, usando as probabilidades nominais das histórias. Não se usa artificialmente o estado nem a perda latente como observação. Essa é uma medida de risco do total (possivelmente não adaptado) na filtração pública, com mapa terminal explícito para a incerteza residual. Quando as perdas são adaptadas, as translações recuperam a forma aditiva usual. Se todas as massas são 1, ambos os contratos coincidem com a esperança do custo.

No controle de estado inicial oculto, Bernoulli simétrico e absorvente, perda 0 ou 1 por etapa, H=2, não há observações informativas. Com `latent_alpha=1/2`, risco físico 2; com avaliação observável e mapa terminal de esperança, 1; com mapa terminal de cauda 1/2, 2. A filtração e o mapa terminal fazem parte do estimando.

## 4. Otimização minimax, loterias iniciais e certificado

Enumera-se a classe finita P de todas as árvores determinísticas observáveis admissíveis (ou sequências pré-fixadas, se solicitado). A cada plano e modelo associa-se r_ip pela recursão escolhida. Em `objective=regret`, subtrai-se C_i=min_p r_ip, o melhor risco aninhado do oráculo que conhece o modelo e tem as mesmas restrições; não é CVaR da diferença aleatória com outro mundo. Na comparação pré-fixada mantém-se o mesmo oráculo adaptativo. A classe `mix=False` minimiza exatamente max_i r_ip por enumeração.

**Teorema 2 (loteria inicial).** Para `mix=True`, o plano é sorteado privadamente antes da interação, conhecido pelo agente, e avaliado por um mapa de risco adicional com massa `lottery_alpha` aplicado aos valores condicionais r_ip. O modelo adversarial persistente não observa a realização do sorteio antes de escolher o modelo. O valor é $\inf_{w\in\Delta}\max_i CVaR_{a}(r_{ip};w)$. Este não é CVaR estático da distribuição marginal final, nem equivale em geral a toda política com aleatorização renovada.

Cada limiar ótimo eta_i pode ser escolhido no suporte finito dos r_ip (para a=1, basta seu mínimo). Logo o valor é o mínimo, sobre o produto cartesiano de limiares, dos jogos lineares $\min_w\max_i\sum_p w_p[\eta_i+(r_{ip}-\eta_i)_+/a]$. A igualdade decorre de minimizar separadamente o limiar de cada modelo para uma política fixa, seguida de intercâmbio de duas minimizações. Cada jogo recebe um prior dual racional; seu mínimo sobre p é uma cota inferior. O mínimo de **todos** esses limites dá D. A avaliação exata da loteria proposta produz U. D<=V<=U. A igualdade certifica optimalidade na classe descrita. Os LPs numéricos não são confiados pelo verificador. A cobertura de limiares é reconstruída, não inferida a partir dos limiares examinados pelo solucionador.

A escolha de um mapa de esperança sobre o sorteio inicial pode diminuir o valor robusto; uma massa de cauda menor pode eliminar essa vantagem. No controle de dois regimes revelados, horizonte 2, risco puro 1, loteria com mapa de esperança 1/2, loteria com massa 1/2 novamente 1. A política sorteada não precisa ser conhecida pela natureza.

## 5. Perfis e não estacionariedade

**Teorema 3 (perfil cardinal).** Para uma classe comum de planos e risco por modelo fixo, $A_k=\max_{1\le |J|\le k}V(J)$ é não decrescente e o excesso coletivo é A_n-A_2. Com oráculos calculados individualmente (mesma classe), cada subproblema mantém as referências. A enumeração de todas as subfamílias até seis modelos fornece limites certificados para os níveis. Com três regimes de uma etapa, regret e loteria de esperança, o perfil é (0,1/2,2/3), excesso 1/6.

**Teorema 4 (relógio).** Trajetórias exógenas de regimes sob orçamentos de mudanças/variação podem ser levantadas ao espaço (x,t). A indução sobre transições preserva a lei conjunta de observações, perdas e estados, assim como as partições temporais de ambas as filtrações; os mapas condicionais, portanto, são preservados. O verificador reconstrói todas as trajetórias e o levantamento. Dois regimes, H=2, regret com loteria de esperança: 1/2 com zero mudanças, 1 com até uma mudança. Não é uma solução de adversários endógenos parcialmente observáveis.

## 6. MDP plenamente observável e ambiguidade retangular

`rows[x][a][k][y]` descreve alternativas k de linhas; `costs[x][a][k]` descreve perdas determinísticas associadas. Depois de conhecer estado e ação, a natureza escolhe uma alternativa k, podendo mudá-la a cada visita. As ações são escolhidas antes da linha; não há orçamento de mudanças. Para `row_aggregation=finite`, o operador é

$$(Tv)(x)=\min_a\max_k\{c_{xak}+\beta\rho_\alpha(v;P_{xak})\}.$$

Para `row_aggregation=mixture`, a natureza escolhe uma mistura de alternativas e o mapa de risco atua sobre a lei conjunta de custo e estado seguinte, sem separar artificialmente c da sua linha. O máximo sobre misturas é obtido pela identidade $\sup_\lambda\min_\eta\sum_k\lambda_k F_k(\eta)=\min_\eta\max_k F_k(\eta)$, onde F_k é o excesso escalonado. A convexidade em eta, linearidade em lambda e compacidade do intervalo de suportes justificam a troca. Interseções das retas de cada trecho e extremos fornecem solução racional; um prior de linhas ativo com subgradiente contendo zero certifica a igualdade. O código reaproveita `common_risk`, verificando também a lei distorcida conjunta. No controle de uma etapa, selecionar linhas dá 1/2 e permitir misturá-las dá 9/16. Não se aplica automaticamente o máximo nos vértices de um conjunto convexo de distribuições.

**Teorema 5 (Bellman).** Por monotonicidade dos mapas condicionais e retangularidade, a indução de trás para frente minimiza o pior risco aninhado sobre políticas não antecipativas, com informação plena, para horizonte finito. O controlador determinístico por estado e tempo atinge o ótimo. Para aleatorização com ação realizada antes da resposta adversarial e risco condicional coerente sobre o sorteio, nenhum sorteio reduz abaixo do mínimo das alternativas. A prova não se transfere a catálogos persistentes desconhecidos (seção 4). As testemunhas locais são calculadas e verificadas racionalmente.

## 7. Horizonte ilimitado descontado

**Teorema 6 (contração e certificado residual).** O operador T é monotônico e satisfaz $T(v+c\mathbf1)=T(v)+\beta c\mathbf1$. Isso implica contração de constante beta na norma supremo. O operador F da política estacionária proposta tem as mesmas propriedades. Para beta<1, os pontos fixos são únicos, e o limite da recursão finita é o risco ótimo descontado. Se T v-v >= d (d<=0) e F v-v <= u (u>=0) componente a componente, então $v+d/(1-\beta)\le V^*\le V^F\le v+u/(1-\beta)$. Prova: os vetores deslocados são subsolução de T e supersolução de F; iteração monótona e contração dão os limites. Intersecta-se com [0,1/(1-beta)]. O relatório também fornece valores normalizados por 1-beta. A política candidata é ótima quando o intervalo fecha. Limites não dependem de tolerância numérica ou de simular o futuro.

## 8. Horizonte médio sem desconto

**Teorema 7 (potencial escalar).** Para beta=1, tome h racional e política estacionária F, com $Th-h\ge g^-$ e $Fh-h\le g^+$ componente a componente. Por monotonicidade e invariância por translação, $T^H0\ge H g^-\mathbf1+h-\max h$ e $F^H0\le H g^+\mathbf1+h-\min h$. Assim o limite inferior e superior dos valores normalizados (liminf ótimo finito, limsup da política fornecida) são g^- e g^+, com erro de fronteira no máximo osc(h)/H. Quando coincidem, há ganho escalar uniforme certificado. Não se pressupõe existência de ganho comum em cadeias multiclasse, nem convergência da iteração relativa. Não é CVaR estático da média realizada ou uma garantia de alta probabilidade. A implementação usa iteração relativa para propor h, retendo o menor gap; pode retornar [0,1].

## 9. Implementação e uso

`mobs/nested_cvar_contract.py` contém as recursões e a verificação em aritmética racional. `mobs/nested_cvar.py` contém interfaces e propostas. `mobs/nested_cvar_benchmark.py` contém controles. `examples/nested_cvar.json` inclui nove exemplos. Use `python -m mobs run examples/nested_cvar.json --out resultado.json` e `python -S -m mobs.verify resultado.json`.

Limites: árvore até 4096 nós e profundidade 32; POMDP segue limites herdados de `regret_contract` (horizonte até 12, 64 modelos, 12 estados, 8 ações/observações, limites de trabalho) e acrescenta até 4096 planos/combinações de limiares, 2 milhões de células para loterias e limite de propagação de perdas ocultas por plano. MDP até 32 estados, 8 ações por estado, 16 alternativas por ação, 128 etapas finitas, até 256 iterações de ponto fixo/potencial. Limites de trabalho podem rejeitar problemas antes da busca. A enumeração é exponencial; não se afirma escalabilidade geral. O núcleo verificador reutiliza as recursões do contrato e os testes incluem controles independentes da função objetivo. Não há formalização Lean ou revisão científica externa.

Não implementado nesta versão: CVaR aninhado em POMDP infinito com síntese irrestrita de memória; CVaR aninhado de trajetórias contrafactuais acopladas; restrições de CVaR com objetivos distintos; adversário endógeno de informação imperfeita com risco aninhado; síntese geral de políticas comportamentais aleatorizadas em POMDP; demonstração de prioridade científica.

## Referências

- Rockafellar, R. T.; Uryasev, S. Optimization of conditional value-at-risk. *Journal of Risk*, 2(3), 21–41, 2000.
- Ruszczyński, A.; Shapiro, A. Conditional risk mappings. *Mathematics of Operations Research*, 31(3), 544–561, 2006.
- Ruszczyński, A. Risk-averse dynamic programming for Markov decision processes. *Mathematical Programming*, 125, 235–261, 2010. https://optimization-online.org/2009/12/2497/
- Köse, Ü.; Ruszczyński, A. The projected risk-averse dynamic programming equation. *Journal of Machine Learning Research*, 22, 2021. https://jmlr.csail.mit.edu/papers/v22/20-168.html
