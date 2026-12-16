# Otimização geral de CVaR

MOBS Core 1.6.30 — contrato matemático, demonstrações e implementação.

## 1. Problema e convenções

O objetivo é otimizar a gravidade das perdas na cauda, não apenas sua probabilidade. A extensão reutiliza o modelo finito do módulo `regret_contract`: catálogo de modelos persistentes, estados físicos ocultos, alfabeto comum de ações e observações, distribuições iniciais racionais, kernels conjuntos de observação/próximo estado, perdas por etapa em [0,1], desconto e orçamento rígido por trajetória. O controlador recebe somente o histórico observável. Admite-se mistura privada de árvores determinísticas de decisão, escolhida antes da interação; ações e observações posteriores podem revelar informação sobre a árvore escolhida.

Denote por $Z_i^H(\pi)=\sum_{t=0}^{H-1}\beta^t c_i(X_t,A_t)$ a perda acumulada; $C_i^H=\inf_{\pi'} E_i Z_i^H(\pi')$ é o comparador de custo esperado ótimo que conhece o modelo, respeitando as mesmas restrições informacionais e de recursos. Na comparação com políticas pré-fixadas, o comparador continua sendo o melhor controlador adaptativo. As variáveis de interesse são: `target='loss'`, a perda acumulada; `target='regret'`, $R_i=Z_i-C_i$ (`expected_oracle`); ou $R_i=Z_i-\widetilde Z_i^*$ (`independent_oracle`), com trajetória independente do comparador esperado ótimo, escolhido pelo Bellman com desempate determinístico. Não é um comparador ótimo em CVaR, nem um contrafactual com ruído compartilhado. A referência independente pode depender do desempate. Para `loss`, somente `expected_oracle` é aceito e não há subtração do comparador.

Usamos $\alpha\in(0,1]$ como **massa da cauda superior**, não como confiança (que vale $1-\alpha$). Todos os números certificados são frações. A expressão de Rockafellar e Uryasev é

$$\rho_\alpha(Y)=\min_{\eta\in\mathbb R}\big\{\eta+\alpha^{-1}E(Y-\eta)_+\big\}.$$

Para uma distribuição finita, há um minimizador pertencente ao suporte. O CVaR inclui frações de átomos na fronteira; não é, em geral, a esperança condicional ao evento estrito $Y>\operatorname{VaR}$. Em particular, $\rho_1(Y)=E[Y]$. A variável de regret pode ser negativa, mas sua média é não negativa neste contrato; portanto o seu CVaR também é não negativo. Para perda acumulada, ambas são não negativas. O limite universal superior em ambos os casos é $M_H=\sum_{t<H}\beta^t$.

### Teorema 1 — dualidade e cálculo racional de uma lei

Para lei finita $(z_j,p_j)$, $\rho_\alpha(Y)=\max\sum_j q_j z_j$ sujeito a $0\le q_j\le p_j/\alpha$, $\sum_j q_j=1$.

**Prova.** Para qualquer $\eta$, $\sum q_jz_j=\eta+\sum q_j(z_j-\eta)\le\eta+\alpha^{-1}\sum p_j(z_j-\eta)_+$. Alocar massa de cauda $\alpha$ em ordem decrescente de $z_j$, fracionando o último átomo, satura a desigualdade no limiar correspondente. Isso fornece simultaneamente solução primal variacional e dual. A função `cvar_law` implementa esse algoritmo e devolve valor, limiar, distribuição reponderada e média. O teste verifica 60 leis racionais, inclusive sinais negativos e átomos repetidos. Para $\alpha<1$, $\Pr(Y>\rho_\alpha(Y))\le\alpha$, pois o quantil inferior de ordem $1-\alpha$ não excede a média da cauda.

## 2. Dois regimes de ambiguidade

Para $J$ finito, sejam

$$V_\alpha(J)=\inf_\pi\max_{i\in J}\rho_\alpha(R_i^\pi),\quad W_\alpha(J)=\inf_\pi\sup_{\lambda\in\Delta(J)}\rho_\alpha(R_\lambda^\pi),$$

onde a lei de $R_\lambda^\pi$ é $\sum_i\lambda_i\mathcal L_i(R_i^\pi)$, amostrando o modelo antes da trajetória, independentemente da aleatorização da política. Para perda acumulada substitui-se $R$ por $Z$. `aggregation='scenario'` implementa V; `aggregation='mixture'` implementa W. Não há adversário causal nessa extensão.

A convexidade usual do CVaR em variáveis aleatórias sobre um mesmo espaço probabilístico não é convexidade em misturas de distribuições. Como ínfimo de funções afins da lei, o CVaR é **côncavo na lei**. Não é válido calcular o CVaR de cada árvore determinística e resolver um jogo matricial sobre esses números: a distribuição da política aleatorizada deve ser formada antes do cálculo do CVaR. Também não é válido trocar minimização da política e maximização do modelo automaticamente.

### Teorema 2 — limiar compartilhado

Para política fixa, defina $F_i(\eta)=E_i[\phi_\eta(R_i)]$, $\phi_\eta(z)=\eta+(z-\eta)_+/\alpha$. Então

$$\sup_{\lambda\in\Delta} \rho_\alpha(R_\lambda)=\min_{\eta}\max_iF_i(\eta).$$

**Prova.** Restrinja $\eta$ ao intervalo entre o mínimo e o máximo do suporte conjunto. Mover um limiar exterior para esse intervalo não aumenta nenhuma $F_i$. A função $\sum_i\lambda_iF_i(\eta)$ é contínua, afim em $\lambda$, convexa em $\eta$; ambos os domínios são compactos convexos. O teorema minimax de Sion fornece a troca de supremo e mínimo. O cálculo exato para política fixa usa a convexidade do envelope: sua derivada direita é o máximo das derivadas direitas das funções ativas. Busca binária nos pontos de quebra localiza o intervalo contendo o mínimo. Nesse intervalo as funções são afins; verifica-se os extremos e as interseções de pares. Uma combinação convexa de subgradientes ativos contendo zero fornece uma mistura adversarial ótima. Se um único intervalo de subgradientes contém zero, basta esse modelo. Caso contrário, basta combinar um subgradiente negativo e um positivo. O código reconstrói a distribuição mista e verifica a igualdade com `cvar_law`.

### Separação estrita

Uma ação, dois estados ocultos absorventes com perda 1 ou 0. Os dois modelos têm probabilidade inicial de perda 1 igual a 3/4 e 1/4. O regret relativo aos comparadores esperados tem leis $(-3/4,1/4;1/4,3/4)$ e $(-1/4,3/4;3/4,1/4)$, na notação (valor, probabilidade). Para $\alpha=1/2$, ambos os CVaRs são 1/4. Os limiares individuais são 1/4 e -1/4. O envelope tem mínimo 3/8 em zero; uma mistura 1/2,1/2 atinge-o. Assim $V=1/4<W=3/8$. O limiar comum zero não pertence ao suporte conjunto. A diferença também prova que CVaR de mistura não pode ser substituído pela média ponderada dos CVaRs individuais.

## 3. Redução a limiares e jogos lineares

Em horizonte finito, a classe de árvores determinísticas admissíveis é finita. Qualquer política aleatória com memória perfeita pode ser representada por uma distribuição $w$ sobre árvores, amostrando previamente todas as suas decisões contingentes. Cada modelo tem suporte finito de perdas, contido no conjunto $S_i$ obtido somando perdas por estágio, ignorando alcançabilidade e orçamento, e subtraindo os possíveis valores do comparador. O superconjunto é seguro e não remove ótimos. O módulo limita cada suporte e sua união a 4.096 pontos.

### Teorema 3 — decomposição por limiares

Para CVaR por cenário,

$$V_\alpha(J)=\min_{(\eta_i)\in\prod_i S_i}\ \min_{w\in\Delta}\max_i\sum_p w_p E_i^p[\phi_{\eta_i}(R_i)].$$

Para mistura adversarial, a mesma expressão vale com um único $\eta$ contínuo no intervalo do suporte conjunto, utilizado em todas as linhas.

**Prova.** Para qualquer $w$, os mínimos por cenário podem ser escolhidos independentemente; logo $\max_i\min_{\eta_i}F_i(w,\eta_i)=\min_{\boldsymbol\eta}\max_iF_i(w,\eta_i)$. Trocar dois mínimos é legítimo. Cada mínimo individual tem um representante em $S_i$. O caso de mistura segue do Teorema 2. Para limiares fixos, o problema em $w$ é um jogo linear finito. A representação não afirma convexidade conjunta em $(w,\eta)$.

A geração de colunas propõe pesos primais e priors duais usando `scipy.optimize.linprog`; esses números são reconstruídos como distribuições racionais e nunca aceitos como prova isolada. Para dado prior $\lambda$, o Bellman retorna exatamente $\min_p\sum_i\lambda_i E_i^p[\phi_{\eta_i}(R_i)]$. Isso é um limite inferior válido mesmo quando o LP numérico ou a geração de colunas não fecham o jogo. Uma mistura explícita de políticas fornece um limite superior mediante a avaliação completa da distribuição. A política em si não pode consultar o limiar dependente do modelo para obter informação privilegiada.

### Teorema 4 — Bellman com perda acumulada oculta

Sejam $v_i(x,z)=\lambda_i\Pr_i(h,X_t=x,Z_t=z)$ as massas não normalizadas, com $h$ o histórico disponível. Após ação $a$ e observação $o$,

$$v_i'(y,z+\beta^t c_i(x,a))\mathrel{+}=v_i(x,z)M_{i,a}(x;o,y).$$

Para função terminal qualquer $\psi_i(z)$, a recursão terminal é $F_H(v)=\sum_{i,x,z}v_i(x,z)\psi_i(z)$, e antes disso

$$F_t(v,b)=\min_{a\in A_b}\sum_o F_{t+1}(v',b-c_a^{\rm recurso}).$$

**Prova.** A escolha de ação é compartilhada entre todos os estados, perdas acumuladas e modelos compatíveis com o histórico. A ramificação ocorre exclusivamente por observação. A identidade segue por indução retroativa e linearidade da expectativa. Massas zero não exigem normalização; as restrições de orçamento são validadas inclusive nesses ramos. A mesma recursão suporta o caso pré-fixado somando sobre observações antes de escolher ações futuras. O custo de perda acumulada não é revelado artificialmente. A função terminal integra, quando necessário, a lei independente do oráculo. Perdas terminais negativas são permitidas; o LP tem variável de valor livre.

## 4. Branch-and-bound e certificado de cobertura

Se uma caixa de limiares possui intervalos $[l_i,h_i]$, defina

$$\underline\phi_i(z)=\min_{l_i\le\eta\le h_i}\phi_\eta(z)=\phi_{\operatorname{clamp}(z,l_i,h_i)}(z).$$

A igualdade decorre dos declives $1-1/\alpha\le0$ abaixo de $z$ e 1 acima dele. Essa relaxação pode escolher o limiar de acordo com cada realização; é usada **apenas para limites inferiores**, não como política factível.

### Teorema 5 — limite inferior por caixa

Para qualquer prior $\lambda$,

$$D_B=\max\{0,\min_p\sum_i\lambda_iE_i^p\underline\phi_i(R_i)\}$$

não excede o ótimo restrito à caixa B. Basta aplicar a desigualdade pontual, a média ponderada inferior ao máximo e a minimização sobre todas as árvores; o zero provém da média não negativa da perda/regret. O limite continua válido para qualquer prior racional admissível. Para cada nó do certificado, o verificador reconstrói B a partir da raiz e recomputa D_B. A partição de cenário divide índices discretos em duas partes disjuntas não vazias; a comum divide intervalos contínuos em duas metades cuja união cobre o intervalo. Um nó interno é certificado por $\max(D_B,\min(D_{B_l},D_{B_r}))$. Isso garante cobertura mesmo quando a busca é interrompida. O limite superior global U é a avaliação exata da melhor política mista guardada; não precisa pertencer à caixa que a gerou. O relatório verifica $0\le D\le U$ e classifica como exato somente D=U.

Para o critério comum, ou quando só existe um cenário, um certificado suplementar utiliza um prior fixo $\lambda$ e enumera todos os limiares no suporte conjunto (até 64 pontos):

$$D_\lambda=\min_{\eta\in\cup_i S_i}\min_p\sum_i\lambda_i E_i^p\phi_\eta(R_i).$$

É um limite inferior de W porque corresponde a permitir que o decisor conheça a mistura adversarial. A enumeração é exata para essa mistura fixa, embora o limiar comum robusto possa estar fora do suporte. Para mais de um cenário esse limite **não** é automaticamente inferior a V; o verificador rejeita seu uso no critério por cenário.

**Convergência e complexidade.** Sem limites de recursos, no caso discreto por cenário a enumeração completa de $\prod |S_i|$ escolhas, com jogos lineares exatamente resolvidos, fecha o problema. No caso comum, a função $\phi$ é Lipschitz em $\eta$ com constante $L=\max(1,1/\alpha-1)$. Em uma caixa comum de diâmetro $d$, a perda relaxada difere da perda de qualquer limiar nela por no máximo Ld, uniformemente em todas as políticas e modelos. Com solução exata dos jogos e refinamento da cobertura até diâmetro máximo tendendo a zero (ou poda por limite inferior rigoroso), o gap tende a zero. Não se garante fechamento racional finito para o problema comum nem para a reconstrução numérica dos LPs. O custo pode ser exponencial no número de cenários e no horizonte. A implementação usa até 255 nós, 128 iterações por mestre, 256 árvores em cache, 64 de profundidade, 8.000.000 operações por passagem de TailGame, 64 modelos, horizonte 12 e perfis completos de até oito cenários, além dos limites herdados. Atingir limites da árvore/iterações retorna intervalo; exceder limites rígidos de memória/suporte/trabalho gera erro explícito. Não há truncamento silencioso.

## 5. Perfis cardinais

Para cada uma das duas agregações, $A_k=\max_{1\le |J|\le k}V_\alpha(J)$ (ou $W_\alpha$). Os problemas por subfamília são certificados separadamente; o máximo dos limites inferiores e o máximo dos superiores dão a faixa de cada nível. Não se transfere automaticamente a lei aditiva de expectativa para CVaR, dada sua concavidade nas misturas de leis. O primeiro nível pode ser positivo, mesmo para regret: um modelo conhecido pode produzir perdas aleatórias não evitáveis.

### Teorema 6 — classificação sem observação antes da escolha

Para m regimes, uma escolha entre m ações, perda zero se a escolha coincide com o regime e 1 nos demais casos, o comparador tem perda zero. Se a política atribui probabilidade $w_i$ à escolha correta no regime i, o CVaR é $\min(1,(1-w_i)/\alpha)$. Como $\min_i w_i\le1/m$, a política uniforme atinge o ótimo $\min(1,(1-1/m)/\alpha)$. O mesmo argumento em subfamílias mostra $A_k=\min(1,(1-1/k)/\alpha)$. O critério de mistura também atinge esse valor pela uniformidade da lei da perda. Para três regimes e $\alpha=3/4$ o perfil exato é $(0,2/3,8/9)$; o excesso coletivo é 2/9. É uma família particular, não uma lei cardinal universal.

## 6. Ambiguidade contínua

A extensão admite uma família multiafim especificada por $2^d$ vértices em $[0,1]^d$, com espaço físico comum e restrições uniformes, interpolando distribuições iniciais, linhas condicionais e perdas. A malha G é interna ao domínio. O módulo `regret_continuous.cover` calcula B tal que, para qualquer política, existe acoplamento entre a trajetória de $\theta$ e a de seu representante $\eta\in G$ com $E|Z_\theta-Z_\eta|\le B$, e $|C_\theta-C_\eta|\le B$. O acoplamento utiliza as mesmas sementes privadas da política e acopla estados e observações por variação total; as perdas por etapa estão em [0,1].

### Teorema 7 — estabilidade do CVaR

Para qualquer acoplamento, $|\rho_\alpha(X)-\rho_\alpha(Y)|\le\alpha^{-1}E|X-Y|$. Além disso, se $|X-Y|\le b$ quase certamente, a diferença é no máximo b. A primeira desigualdade segue da representação variacional e da propriedade 1-Lipschitz de $(\cdot)_+$. A segunda decorre de monotonicidade e invariância por translação. Portanto, para perda total a margem é $B/\alpha$, e para regret centrado no comparador esperado é $B/\alpha+B$ (separando a perturbação determinística, ou uniformemente limitada, do comparador). Para misturas arbitrárias de modelos, mapeie cada parâmetro para seu representante na malha e realize o mesmo acoplamento condicional; a diferença dos comparadores é uniformemente limitada por B. Isso prova, nos dois critérios,

$$D_G\le V_\Theta\le\min(M_H,U_G+B/\alpha+B),$$

com o segundo B omitido em `target='loss'`. Em contraste com probabilidades de excedência, o CVaR não exige deslocar limiares devido a átomos. Não há garantia de convergência de algoritmos finitos com limites de recurso fixos. A referência com oráculo independente não é estendida ao contínuo, pois a lei da política esperada ótima pode mudar descontinuamente entre desempates.

## 7. Horizonte infinito descontado e não estacionariedade

### Teorema 8 — truncamento

Com desconto $0<\beta<1$, ações livres de restrições de recursos e perdas em [0,1], defina $T_H=\beta^H/(1-\beta)$. Para qualquer política infinita, $0\le Z_\infty-Z_H\le T_H$; o comparador esperado satisfaz $0\le C_\infty-C_H\le T_H$ pois toda política finita admite extensão. Então $|R_\infty-R_H|\le T_H$. Pela monotonicidade/translação, o mesmo vale para o CVaR, inclusive sobre misturas de modelos. Restringir políticas infinitas a prefixos e estender políticas finitas dá

$$\max(0,D_H-T_H)\le V_\infty\le\min(1/(1-\beta),U_H+T_H).$$

O módulo devolve também o intervalo normalizado por $1-\beta$. Esse resultado não se aplica ao CVaR aninhado, nem ao horizonte infinito sem desconto. Para perdas totais, a cota inferior poderia ser melhorada para $D_H$; a implementação utiliza a cota conservadora comum.

### Não estacionariedade

`nonstationary_cvar` enumera as trajetórias exógenas de regimes admissíveis segundo `path_contract`, com orçamentos de mudanças e variação. A redução por relógio preserva a distribuição inteira de perdas, e não somente a expectativa. Logo preserva também VaR, CVaR, e a distribuição de regret em relação ao comparador que conhece a trajetória. O verificador regenera o conjunto de caminhos e valida o modelo aumentado. Não se considera adversário endógeno ou CVaR de um comparador contrafactual correlacionado.

## 8. Interfaces e reprodutibilidade

```python
from mobs.cvar import minimax_cvar, continuous_cvar, discounted_cvar, nonstationary_cvar
from mobs.cvar_contract import cvar_law
from mobs.cvar_benchmark import mixture_gap_models
from mobs.verify import verify_job

models = mixture_gap_models()
job = minimax_cvar(models, 1, alpha='1/2', aggregation='mixture', profile=True)
r = verify_job(job)
print(r['bounds'])  # [Fraction(3, 8), Fraction(3, 8)]
print(r['thresholds'])  # [Fraction(0, 1)]
print(r['worst_model_mixture'])  # [Fraction(1, 2), Fraction(1, 2)]
print(cvar_law([[0, '9/10'], [1, '1/10']], '1/5')['value'])  # 1/2
```

CLI: `python -m mobs run examples/cvar.json --out resultado.json`; verificação: `python -S -m mobs.verify resultado.json`. O verificador usa somente biblioteca padrão, inclusive `fractions.Fraction` e o Bellman de massas conjuntas herdado. O módulo não depende de um otimizador para validar o certificado. O JSON registra a partição completa, priors, políticas e pesos; o relatório reconstrói leis, médias, CVaRs individuais, limiares, distribuições da cauda, mistura adversarial quando aplicável, limites e número de nós. Uma contagem de certificado representa um subproblema com primal/dual, não cada nó da partição.

### Controles e limites

- Bandit simétrico com quatro etapas e massa 1/2: CVaR de regret adaptativo 29/32; pré-fixado 1. Para massa 1, recupera 37/64.
- Controle raro: custo esperado ótimo 1/10; perda CVaR ótima 1/5 e regret CVaR ótimo 1/10 para massa 1/20. A política de menor média não é ótima em CVaR.
- Perda persistente 1 com probabilidade 1/10 em oito etapas: média de regret zero, CVaR a 1/20 igual a 36/5.
- Duas formulações robustas: 1/4 por cenário contra 3/8 por mistura adversarial.
- Regret não estacionário com uma mudança, três decisões e massa 1/2: 7/4.
- Interrupção deliberada em um nó: [0,43/32] para o bandit de quatro etapas. O caso de mistura do bandit de três etapas é intervalar, [12582911/16777216,3/4].
- A referência inclui casos contínuos com gap e horizonte descontado infinito, não rotulados como ótimos quando o gap é positivo.

A extensão é CVaR estático ou de pré-compromisso, sobre distribuição total de perdas. Não implementa risco dinâmico aninhado, consistência temporal geral, restrições de CVaR combinadas com objetivos distintos, oráculos ótimos em CVaR subtraídos como referência, limites gerais de regret de alta probabilidade sem desconto, ambiguidade causal endógena ou garantias de escalabilidade. A investigação de originalidade e revisão científica externa permanecem pendentes. Os exemplos são sintéticos; os teoremas são apresentados com suas hipóteses, sem reivindicar prioridade científica.

## Referências

1. Rockafellar, R. T.; Uryasev, S. Optimization of Conditional Value-at-Risk. *Journal of Risk*, 2(3), 21–41, 2000. DOI: [10.21314/JOR.2000.038](https://doi.org/10.21314/JOR.2000.038).
2. Rockafellar, R. T.; Uryasev, S. Conditional value-at-risk for general loss distributions. *Journal of Banking & Finance*, 26(7), 1443–1471, 2002. DOI: [10.1016/S0378-4266(02)00271-6](https://doi.org/10.1016/S0378-4266(02)00271-6).
3. Sion, M. On general minimax theorems. *Pacific Journal of Mathematics*, 8(1), 171–176, 1958. DOI: [10.2140/pjm.1958.8.171](https://doi.org/10.2140/pjm.1958.8.171).
4. MOBS: [Regret de alta probabilidade](REGRET_ALTA_PROBABILIDADE.md), [Minimização ótima de regret](MINIMIZACAO_OTIMA_REGRET.md), [Aprendizagem não estacionária](APRENDIZAGEM_NAO_ESTACIONARIA.md).
