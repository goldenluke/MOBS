# Acoplamentos contrafactuais gerais

## 1. Contrato e interpretação

Sejam duas políticas determinísticas $p,p'$ confrontadas com a mesma regra causal adversarial $\sigma$. Cada execução observa somente seu próprio histórico; a regra é avaliada separadamente em cada mundo, respeitando sua informação, orçamento e histórico de escolhas. Não se congela o caminho de kernels realizado no primeiro mundo. As perdas acumuladas descontadas $X=Z_H(p,\sigma)$ e $Y=Z_H(p',\sigma)$ têm marginais determinadas. A lei conjunta não é determinada em geral. O regret é $R=X-Y$. A esperança $\mathbb E R=\mathbb E X-\mathbb E Y$ não depende da lei conjunta, mas a cauda e o CVaR dependem dela.

Este capítulo estende o núcleo finito de `REGRET_PROBABILISTICO_ENDOGENO.md`. As escolhas são exógenas, antecipadas ou reativas, com informação física opcional; o oráculo é uma política determinística que minimiza a perda esperada, conhecendo a regra, não o estado físico. `reference=first_optimal` desempata pela ordem determinística dos planos; `worst_optimal` maximiza também sobre todos os oráculos determinísticos ótimos em esperança. O oráculo não minimiza a cauda. Não se inclui aqui aleatorização do oráculo entre planos empatados.

Quatro contratos são distintos:

- `terminal`: qualquer transporte entre as marginais das perdas finais; não exige causalidade. Se a condição inicial é compartilhada, o transporte é feito condicionalmente a cada estado inicial comum. O transporte de perdas pode ser levantado a um transporte de caminhos, amostrando caminhos condicionais às perdas; esse levantamento pode antecipar informação futura.
- `causal`: em cada par de históricos físicos completos, é permitido qualquer transporte entre as distribuições condicionais de próximo resultado de cada mundo. A marginal de cada próximo resultado, condicional ao histórico **conjunto**, deve ser sua linha local. Esse é um contrato bicausal em relação às filtrações completas dos dois processos (não apenas às observações do agente). A escolha do transporte pode depender do par de planos e dos dois históricos, sem revelar essas informações aos agentes ou à regra adversarial.
- `shared_uniform`: uma variável uniforme nova e independente a cada etapa, compartilhada entre os mundos, seleciona o resultado via inversão da CDF categórica na ordem declarada. No jogo, a ordem é observação e depois estado de destino. A ordem importa. Isso define um mecanismo estrutural simultâneo específico, não identificado pelos dados. Políticas e condições iniciais iguais produzem a mesma trajetória. Em processos em camadas, utiliza-se a ordem dos estados fornecida na entrada.
- `independent`: produto das marginais em cada etapa. Com condição inicial livre, inclui sorteios independentes do estado inicial; com condição inicial compartilhada, a independência é condicional ao estado inicial comum.

`initial_coupling=shared` exige o mesmo índice inicial e a mesma lei inicial (já exigida pelo contrato de jogos herdado). `free` permite transporte livre no estado inicial nos contratos otimizados; nos contratos fixos aplica a regra de acoplamento indicada também ao estado inicial. Para `shared_uniform` com lei inicial comum, isto implica igualdade inicial. Em cadeias genéricas, `initial=shared/free` tem a mesma interpretação. O parâmetro `free` não obriga os mundos a serem diferentes.

**Ordem dos quantificadores.** Para a família de transportes livres, a ambiguidade é retangular no par de políticas e nos pares de históricos. Em particular, pode-se escolher o transporte condicionalmente à realização do plano privado. A regra causal adversarial $\sigma$ continua fixada antes dessa realização, sem observar o plano privado. O transporte não é uma única função estrutural desconhecida comum a todos os contrafactuais; a construção pairwise pode não ser compatível com uma única lei multi-mundo ou com igualdade contrafactual entre políticas idênticas. `shared_uniform` fornece uma escolha coerente específica em todos os mundos, mas não otimiza sobre todas as funções estruturais coerentes. Não se identifica o contrafactual verdadeiro de um indivíduo a partir de marginais.

## 2. Transporte terminal e certificados exatos

Para suportes finitos $x_i,y_j$, massas $p_i,q_j$ e função objetivo $\phi$, considere

$$
L=\min_{\gamma\ge0}\sum_{ij}\gamma_{ij}\phi(x_i-y_j),\qquad
U=\max_{\gamma\ge0}\sum_{ij}\gamma_{ij}\phi(x_i-y_j),
$$

com $\sum_j\gamma_{ij}=p_i$, $\sum_i\gamma_{ij}=q_j$. São programas lineares de transporte. O conjunto é não vazio (contém o produto) e compacto. Os extremos são atingidos; por convexidade e linearidade, todos os valores intermediários são atingidos. Para a média use $\phi(z)=z$; para cauda estrita, $\phi(z)=1_{z>u}$; para excesso, $\phi(z)=(z-u)_+$.

### Teorema 1 — dualidade racional verificável

Para minimização com custo $c$, qualquer $a_i+b_j\le c_{ij}$ produz a cota inferior $\sum_i p_i a_i+\sum_j q_j b_j$. Para maximização aplica-se a minimização de $-c$. Se uma solução primal admissível atinge o valor dual, ela é ótima. A demonstração é a soma ponderada das desigualdades pelos coeficientes do transporte. A existência de ótimos racionais decorre da programação linear finita com dados racionais. `counterfactual_transport` retorna os dois planos de transporte, os dois pares de potenciais duais (para o custo assinado) e seus valores. O verificador só precisa checar as identidades e desigualdades; não usa NumPy ou SciPy.

O gerador usa caminhos aumentantes de custo mínimo na rede residual bipartida. A cada passo transfere uma massa racional do saldo de uma origem ao saldo de um destino, revertendo fluxos quando necessário. Os potenciais do residual final produzem o dual. Toda solução passa pela checagem primal-dual antes de ser usada; se os recursos se esgotam ou a checagem falha, o programa rejeita a execução, não inventa um ótimo. O limite de 4096 aumentos não é um teorema de complexidade polinomial. Com $n,m$ suportes, cada busca Bellman-Ford custa $O((n+m)nm)$ operações aritméticas; a complexidade total depende do número de aumentos e do tamanho dos racionais.

### Teorema 2 — cortes exatos para cauda estrita

Para $u\in\mathbb R$, escreva $F_X(x)=P(X\le x)$ e $F_Y(y^-)=P(Y<y)$. Os extremos são

$$
L(u)=\max\{0,\max_{x\in\operatorname{supp}P}[P(X\ge x)-P(Y\ge x-u)]\},
$$
$$
U(u)=1-\max\{0,\max_{x\in\operatorname{supp}P}[F_X(x)-F_Y((x-u)^-)]\}.
$$

Prova: a máxima massa transportável por um conjunto de arestas $E$ é o máximo fluxo numa rede de capacidades marginais, igual a $1-\max_S[p(S)-q(N_E(S))]_+$. Para arestas $x-y>u$, os conjuntos de vizinhos são prefixos aninhados de $Y$; para qualquer $S$ com maior $x$, o déficit só aumenta quando se acrescentam todos os $X\le x$. Para arestas complementares $x-y\le u$, os vizinhos são sufixos aninhados, e basta considerar todos os $X\ge x$ para o menor $x$ em $S$. O fluxo restante pode ser completado com qualquer transporte de marginais residuais; uma aresta admissível adicional contradiz a maximalidade. Aplicando o argumento aos dois grafos obtemos as expressões. A convenção estrita é essencial em átomos. O verificador compara ambos os extremos com estes cortes independentes da busca residual.

## 3. CVaR e ordem convexa

### Teorema 3 — extremos universais para perdas finais acopladas livremente

Se $U\sim\mathrm{Unif}[0,1]$, defina $X=F_P^{-1}(U)$, $Y_+=F_Q^{-1}(U)$ e $Y_-=F_Q^{-1}(1-U)$. Para toda função convexa finita $f$ no suporte das diferenças,

$$
\mathbb E f(X-Y_+)\le\mathbb E_\gamma f(X-Y)\le\mathbb E f(X-Y_-).
$$

Prova: para $x\le x'$ e $y\le y'$, a convexidade implica
$f(x-y)+f(x'-y')\le f(x-y')+f(x'-y)$. Trocas de massa de pares cruzados para pares ordenados diminuem o custo; trocas no sentido inverso aumentam. Entre os ótimos de um LP finito, escolha o que maximiza (respectivamente minimiza) $\sum ij\gamma_{ij}$ para desempatar as trocas de custo nulo. Não restam cruzamentos (respectivamente pares concordantes), resultando nos acoplamentos quantílicos indicados, inclusive átomos. Como a média é fixa, trata-se de extremos na ordem convexa.

Aplicando a $f(z)=(z-\eta)_+$ para todo $\eta$ e tomando o mínimo de $\eta+\alpha^{-1}\mathbb E f(R)$, os mesmos acoplamentos minimizam e maximizam o CVaR para toda massa de cauda $0<\alpha\le1$. O algoritmo `counterfactual_cvar_transport` calcula essas leis e integra exatamente a massa superior, inclusive a fração de um átomo de fronteira. Por exemplo, marginais Bernoulli simétricas, $\alpha=3/4$: o acoplamento antimonótono dá $+1$ e $-1$ com massa $1/2$ cada; o CVaR é $(1/2-1/4)/(3/4)=1/3$. Não se deve confundir CVaR com probabilidade de excedência, cuja função indicadora não é convexa. O mesmo resultado **não** implica que a escolha de transportes comonótonos locais seja ótima em processos causais: o custo de continuação pode não ter estrutura de Monge.

## 4. Transporte bicausal dinâmico

Compile cada execução numa árvore finita de recompensas, com perda imediata $c(h)$ e distribuição condicional $p(\cdot\mid h)$ sobre filhos; o histórico completo inclui o estado físico, o plano residual, a regra adversarial residual e o relógio. As duas políticas continuam a observar exclusivamente seus próprios históricos observáveis. As árvores são produzidas separadamente a partir da mesma regra causal validada. O custo acumulado é propagado sem dar informação adicional ao agente. Um nó artificial contém a lei inicial, sem custo.

### Teorema 4 — Bellman de transporte

Para um par de nós $h,k$ e diferença de perda acumulada $z$, defina $z'=z+c(h)-c(k)$. Nas folhas, $F(h,k,z)=\phi(z')$. Caso contrário,

$$
F^\pm(h,k,z)=\operatorname{ext}_{\gamma\in\Gamma(p_h,q_k)}
\sum_{i,j}\gamma_{ij}F^\pm(h_i,k_j,z'),
$$

onde $\operatorname{ext}$ é min ou max. Com estado inicial compartilhado, soma-se sobre pares diagonais iniciais ponderados pela lei inicial. Com estado inicial livre, aplica-se a mesma recursão ao nó artificial. Prova por indução: toda lei admissível de trajetórias admite uma desintegração por par de históricos cujas marginais condicionais são as linhas locais; isso limita a expectativa pela recursão. Reciprocamente, selecionando um transporte ótimo em cada par de históricos e compondo suas probabilidades, obtém-se uma lei admissível que atinge o valor. A escolha pode depender de toda a história conjunta, mas nunca de realizações futuras. Para os dois contratos fixos, substitui-se o extremo pelo produto ou pela matriz de interseção de intervalos da CDF. Memoização é válida pois nós com as mesmas continuações de recompensa e mesma diferença acumulada têm o mesmo problema de transporte; não muda a informação da política ou da regra.

O custo de trabalho é proporcional à quantidade de pares de nós e valores acumulados distintos multiplicada pelo custo dos LPs locais. A quantidade de pares e suportes pode ser exponencial. Há limites determinísticos de células de transporte (500000 por objetivo e matriz), pares (100000 por jogo), recursões (1000000 por avaliador), tamanho de árvore genérica (100000 nós expandidos por camada) e suporte terminal (64 átomos). Exceder limites internos causa rejeição explícita. Cada transporte local é resolvido em racionais e checado primal-dual; o verificador de processo reconstrói o Bellman e compartilha esse núcleo exato, não é uma implementação separada de transporte causal. Os testes incluem enumeração independente das extremidades de transportes binários e comparações com LPs SciPy.

### Teorema 5 — hierarquia e separação estrita

Sob a mesma condição inicial, toda lei causal é um transporte terminal admissível, e os dois contratos fixos são causais. Logo

$$
L_{term}\le L_{causal}\le U_{causal}\le U_{term}.
$$

Os custos dos contratos fixos pertencem ao intervalo causal. A inclusão é estrita em geral. Considere três etapas, ambas as perdas iniciais e intermediárias zero, e perda final Bernoulli simétrica. No primeiro processo sorteia-se o resultado na primeira transição e conserva-se; no segundo, sorteia-se na segunda transição. Qualquer transporte retrospectivo das perdas permite $P(X>Y)$ entre 0 e 1/2. No contrato causal, no momento do segundo sorteio, a realização do primeiro já pertence ao passado conjunto; a linha do segundo continua Bernoulli 1/2. Logo os resultados são independentes e $P(X>Y)=1/4$. Com os dois processos sorteando na primeira transição, o intervalo causal volta a [0,1/2], o ruído compartilhado dá zero e a independência dá 1/4. Com excesso no limiar 1/4 no caso retardado: intervalo terminal [0,3/8] e causal [3/16,3/16]. O exemplo demonstra que uma associação entre perdas finais não determina uma intervenção causal temporal.

## 5. Regret minimax com ambiguidade de acoplamento

### Teorema 6 — redução a jogo matricial de transportes

Fixe o conjunto finito de planos determinísticos $\mathcal P$ e as regras causais $\Sigma$. Para cada $\sigma$, seja $\mathcal O(\sigma)=\arg\min_{p\in\mathcal P}\mathbb E Z_H(p,\sigma)$. Para uma escolha permitida $o\in\mathcal O(\sigma)$, defina

$$
M_{(\sigma,o),p}=\sup_{\gamma\in\Gamma_{p,o,\sigma}}\mathbb E_\gamma\phi(Z_H(p,\sigma)-Z_H(o,\sigma)).
$$

Nos contratos fixos substitui-se o supremo pelo valor fixo. O valor robusto é

$$
V=\min_{w\in\Delta(\mathcal P)}\max_{\sigma,o}\sum_p w_p M_{(\sigma,o),p}.
$$

A separação por plano é exata **somente** pelo contrato de ambiguidade retangular declarado: a regra e o oráculo são comuns à mistura, mas o transporte pode ser escolhido condicionalmente ao plano. A política aleatorizada é representada por sorteio privado do plano no início (recordação perfeita). Para uma família causal comum de mecanismos estruturais não retangular, a mesma construção é uma relaxação superior quando seus transportes pertencem à classe pairwise, não uma solução exata dessa outra classe.

Para pesos da política $w$ e prior adversarial $\lambda$ sobre linhas verificadas, temos

$$
D=\min_p\sum_r\lambda_r M_{rp},\qquad U=\max_r\sum_p w_pM_{rp}.
$$

O mestre numérico só propõe pesos; o verificador reavalia os transportes e os valores em racionais. A enumeração causal por alcance comum usa a implementação anterior: ramos impossíveis para todos os planos podem ser completados arbitrariamente sem alterar nenhuma lei. Os ramos restantes são verificados contra os orçamentos de mudanças e variação, inclusive contrafactuais. Como a equivalência preserva a lei da história física alcançável, ela também preserva as árvores utilizadas nos transportes causais. Se a enumeração fica incompleta, o maior valor encontrado é apenas o risco observado nas linhas enumeradas. O limite superior global é a faixa de regret $[-B,B]$, com $B$ diferença entre o teto e o piso universais de perda acumulada. Para cauda usa-se $1_{B>u}$, para excesso $(B-u)_+$ e para média $B$. Não se confunde cota de truncamento com igualdade global. A esperança é não negativa por definição do oráculo esperado; um regret realizado pode ser negativo.

### Teorema 7 — quantis, perfis e estabilidade da esperança

Para $T(u)$ o valor minimax de cauda estrita, o quantil é $Q(\alpha)=\inf\{u:T(u)\le\alpha\}$, com $0\le\alpha<1$. No caso completo, todos os possíveis valores de regret pertencem ao conjunto de diferenças de suportes marginais (talvez superconjunto dos realizáveis); logo $T$ é constante entre valores consecutivos. Uma cota inferior $D(u)>\alpha$ implica $Q\ge$ próximo ponto do suporte ampliado. Uma cota superior $U(u)\le\alpha$ implica $Q\le u$. Na enumeração incompleta usa-se somente $Q\ge u$, sem saltar sobre possíveis pontos não enumerados. Extremos universais $[-B,B]$ garantem um intervalo inicial. A política ótima pode depender do limiar.

Para uma subfamília não vazia $J$ de regimes, definem-se os problemas com o adversário restrito a $J$ e o perfil $A_k=\max_{1\le|J|\le k}V(J)$. Uma regra admissível na subfamília é também admissível na família maior, mantendo suas leis e seu oráculo. Logo há monotonicidade em $k$. Os limites são obtidos maximizando separadamente os inferiores e superiores certificados. O excesso coletivo pertence a $[\max(0,D_n-U_2),U_n-D_2]$ (ordem 1 se $n=1$). Com esperança, a matriz é independente da classe de acoplamento, recuperando o regret contrafactual esperado. Para cauda, mesmo com um só regime, o ótimo pode ser positivo por incerteza residual entre mundos. Não há transferência automática de leis multiplicativas de recuperação terminal.

## 6. Interfaces

```python
from mobs.counterfactual import (
    counterfactual_transport, counterfactual_cvar_transport,
    counterfactual_process, counterfactual_regret,
    counterfactual_quantile, counterfactual_profile,
)
from mobs.counterfactual_benchmark import delayed_randomness
from mobs.endogenous_benchmark import lockin_models
from mobs.verify import verify_job

B = [[0, '1/2'], [1, '1/2']]
assert verify_job(counterfactual_transport(B, B))['bounds'] == [0, __import__('fractions').Fraction(1, 2)]
left, right = delayed_randomness()
report = verify_job(counterfactual_process(left, right, initial='shared'))
print(report['couplings'])
job = counterfactual_regret(lockin_models(), 3, timing='post', max_switches=0,
                             coupling='causal', initial_coupling='shared')
print(verify_job(job)['bounds'])
```

As cadeias genéricas possuem `initial`, `losses` (uma lista de perdas por estado de cada camada) e `transitions` (matriz estocástica de cada camada até a próxima). `losses` contém perdas já descontadas, se desejado. Até 12 camadas e 16 estados por camada, sujeitos aos limites de expansão. Os jogos usam os formatos de `endogenous_game`: até oito regimes, quatro estados, quatro ações, quatro observações, seis etapas, 256 planos, 4096 representantes no máximo, limitados ainda pela estimativa de trabalho de alcance. Perfis completos até quatro regimes. Os contratos `mean`, `tail`, `excess` estão disponíveis nos transportes, processos e jogos. CVaR livre terminal é um problema de extremos entre marginais fixas, não CVaR minimax causal de políticas. Nenhuma conclusão sobre CVaR de uma mistura de políticas decorre automaticamente dos extremos por par.

Para executar: `python -m mobs run examples/counterfactual.json --out resultado.json`; para verificar: `python -S -m mobs.verify resultado.json`. O verificador usa a biblioteca padrão. A proposta do mestre requer SciPy e NumPy. A contagem de certificados refere-se a extremos, problemas auxiliares e jogos, não ao número de LPs internos nem a experimentos independentes. Em `counterfactual_transport` e `counterfactual_cvar_transport`, `bounds` é o intervalo **de valores atingíveis**, com dois extremos exatos; não é um intervalo de incerteza numérica. Em `counterfactual_regret` e `counterfactual_quantile`, `bounds` é o intervalo que contém o ótimo de minimização.

## 7. Controles e limites científicos

Os controles incluem Bernoulli simétrica e rara, marginais heterogêneas, limiares em átomos, transporte de perdas assinadas, CVaR com massa fracionária, aleatoriedade retardada, estado inicial comum ou livre, oráculos empatados, lock-in causal, perfis, orçamento rígido e interrupção. O caso raro de perda persistente por três etapas tem probabilidade de regret positivo zero com estado inicial comum, 9/100 com sorteios independentes e 1/10 no pior acoplamento inicial livre. O lock-in com duas ações e três decisões permanece com probabilidade ótima 1/2 e quantil 3 a 95%. Nenhuma destas garantias é uma estimativa de efeito causal individual verdadeiro.

Fora do contrato atual: busca sobre leis multi-mundo coerentes arbitrárias ou funções estruturais comuns desconhecidas; acoplamentos causais contínuos, condicionamento contrafactual a posteriori em evidência factual; acoplamento bicausal restrito somente às filtrações observáveis; adversários contínuos, CVaR minimax sob transportes causais gerais, CVaR dinâmico aninhado e horizonte infinito sem desconto. A expansão temporal e dos planos não é polinomial em geral. Não há prova Lean nem revisão científica externa; não se reivindica prioridade dos teoremas de transporte ou ordem convexa clássicos.

## Referências de contexto

- Moulos, V. *Bicausal Optimal Transport for Markov Chains via Dynamic Programming*. IEEE ISIT, 2021. https://arxiv.org/abs/2010.06831 — fundamentação da programação dinâmica para transporte bicausal.
- De Lara, L.; González-Sanz, A.; Asher, N.; Risser, L.; Loubes, J.-M. *Transport-Based Counterfactual Models*. JMLR, 25, 2024. https://www.jmlr.org/papers/v25/21-1440.html — distinção entre transporte e interpretação contrafactual estrutural.
- Rockafellar, R. T.; Uryasev, S. *Optimization of Conditional Value-at-Risk*. Journal of Risk, 2(3), 2000, 21–41 — representação variacional do CVaR.
- Documentação herdada: [Adversários endógenos](ADVERSARIOS_ENDOGENOS.md), [Regret probabilístico endógeno](REGRET_PROBABILISTICO_ENDOGENO.md), [Otimização geral de CVaR](OTIMIZACAO_GERAL_CVAR.md).
