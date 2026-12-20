# Comparadores endógenos em horizonte infinito

MOBS Core 1.6.37 — extensão matemática e computacional. Escopo abstrato, sem aplicação setorial. Esta nota não reivindica prioridade bibliográfica; reúne resultados de cadeias de Markov, policy regret, transporte bicausal e perfis minimax sob contratos explícitos.

## 1. Contrato e ordem de informação

Sejam X o conjunto de estados físicos, A de ações, O de observações e I de regimes. Cada regime i tem kernel conjunto M_i(x,a;o,y) e perda c_i(x,a) em [0,1]. Todos os regimes compartilham X,A,O e distribuição inicial μ. O controlador p tem memória j, distribuição U_j(a), atualização V_{j,a,o}(l), memória inicial determinística. O adversário σ tem memória k, distribuição inicial w independente de μ e do sorteio privado do controlador. Seleciona i com distribuição S(k,x*,a*) e atualiza a memória mediante W(k,x*,a,i,o,y*). x*,y* são iguais aos estados se `state_information=True`, e 0 caso contrário. a*=a no regime `post` e 0 em `pre`. A atualização ocorre depois de observar a ação e a observação; não recebe a memória privada j nem a identidade do controlador escolhido na loteria. Em `pre`, os sorteios de ação e regime são condicionalmente independentes dados x,j,k; a ordem não revela a ação corrente ao adversário. Em `post`, o sorteio do regime condiciona-se à ação realizada. As atualizações das duas memórias são independentes condicionalmente aos argumentos declarados em cada mundo.

Cada regra completa é selecionada antes da escolha aleatória privada inicial entre controladores. Ela é executada separadamente no mundo factual e no contrafactual. A mesma tabela não implica o mesmo caminho de regimes. A classe implementada é homogênea de memória finita, com tabelas racionais; não abrange toda regra causal dependente de um histórico infinito. Memória finita interna não equivale a depender somente das últimas m observações: um autômato pode conservar um evento inicial para sempre.

### Formato das tabelas

`models`: lista dos modelos de `regret_contract.prepare` (`n_states`, `actions`, `observations`, `initial`, `rows`, `losses`). `rows[a*n+x][o*n+y] = M_i(x,a;o,y)`.

`controller`: `{'initial': j0, 'nodes': [{'action': [probabilidades], 'update': [[[probabilidades de memória seguinte] para o] para a]}, ...]}`.

`rule`: `{'initial': [probabilidades da memória adversarial], 'timing': 'pre' ou 'post', 'state_information': bool, 'mode_rows': ..., 'update_rows': ...}`. `mode_rows` contém as distribuições sobre I em ordem lexicográfica de `(k,x*,a*)`; `update_rows` contém as distribuições sobre K em ordem lexicográfica de `(k,x*,a,i,o,y*)`. Todos os índices começam em zero. No caso sem informação física, as dimensões x*, y* são unitárias. No caso pre, a dimensão a* da seleção é unitária, mas a atualização ainda recebe a ação realizada. Todas as linhas, inclusive impossíveis, são validadas.

`deterministic_rule` gera as tabelas a partir de funções Python que retornam índices. `enumerate_rules` enumera uma classe inteira de transdutores determinísticos. Para regras estocásticas, forneça diretamente as probabilidades racionais, não apenas um conjunto de regras determinísticas extremas.

## 2. Teorema da cadeia induzida

Defina Y=(x,j,k,a,i). Sua distribuição inicial é μ(x) 1_{j=j0} w(k) U_j(a) S(k,x*,a*). A transição para Y'=(y,l,b,a',i') vale

$$
P(Y,Y')=\sum_o M_i(x,a;o,y)V_{j,a,o}(l) W(k,x^*,a,i,o,y^*)(b) U_l(a') S(b,y^*,a'^*)(i').
$$

A perda por etapa é r(Y)=c_i(x,a), não a média condicionada à memória. A soma sobre Y' é 1 por normalização sucessiva. Por indução, a distribuição dos históricos de estados, ações, regimes e perdas é a da interação original após marginalizar observações. Logo a cadeia preserva toda a lei do processo de recompensa. A enumeração de alcance inicia nas massas iniciais positivas e fecha sob transições positivas; eliminar outros estados não modifica a lei. Para cada regra e controlador, a rotina `induced_endogenous_chain` calcula essa cadeia exatamente. A implementação retém até 16 estados alcançáveis.

## 3. Teorema do regret limite

Uma cadeia finita homogênea atinge uma classe fechada recorrente quase certamente. O teorema ergódico para cadeias finitas dá, inclusive para classes periódicas, a convergência quase certa de T^{-1} sum_{t<T} r(Y_t) ao ganho estacionário da classe atingida. A parcela transiente desaparece. Aplicando a cada marginal de qualquer acoplamento admissível e intersectando os eventos de probabilidade um, temos

$$G_R=\lim_{T\to\infty}(Z_T^p-Z_T^o)/T=g_p(C_p)-g_o(C_o).$$

A lei marginal do ganho é obtida pelas probabilidades de entrada nas classes e seus ganhos racionais. Não se presume que a classe conjunta seja única, nem que a cadeia conjunta seja estacionária. A esperança da diferença independe do acoplamento. O limite de probabilidades de eventos estritos em átomos não decorre da convergência quase certa: o alvo `tail` é a probabilidade do limite exceder u, não necessariamente o limite das probabilidades de excedência dos prefixos.

## 4. Acoplamentos e teorema de transporte causal

Para as cadeias induzidas P e Q, um acoplamento bicausal no histórico expandido preserva, condicionalmente ao passado conjunto, as linhas P_x e Q_y. Em cada estado par, pode escolher γ ∈ Γ(P_x,Q_y), e a escolha pode depender de todo o passado conjunto. `independent` e `shared_uniform` utilizam respectivamente produto das linhas e a mesma variável uniforme inversa na ordem dos estados da cadeia. A segunda construção depende da ordenação e não é uma identificação de ruído estrutural. `terminal` permite transporte livre dos ganhos finais e exige `initial='free'` no jogo. O par auditado sempre relata o envelope terminal irrestrito, mesmo se o transporte causal usa uma inicialização fixada. `initial='shared_physical'` fixa a mesma realização de x e utiliza o produto condicional das demais coordenadas iniciais dadas x; não compartilha automaticamente as memórias ou sementes do controlador e adversário. `free` libera o acoplamento inicial no contrato escolhido; `independent` fixa o produto inicial. O transporte é sobre estados expandidos, não sobre uma filtração física mais fina contendo sorteios latentes não representados na cadeia. Não constitui uma única função causal estrutural coerente para todos os pares de mundos.

Para φ(z)=z, 1_{z>u} ou (z-u)_+, a recompensa terminal quando ambas as marginais chegaram a classes fechadas é φ(g_p-g_o). Em estados transientes conjuntos, o operador é

$$F^+(x,y)=\max_{\gamma\in\Gamma(P_x,Q_y)} \sum_{x',y'}\gamma(x',y')F^+(x',y').$$

O mínimo usa min. O tempo de chegada simultânea é o máximo dos tempos marginais de chegada. A probabilidade de não chegar até T é limitada pela soma das probabilidades marginais de não chegada, que converge a zero uniformemente nos acoplamentos. Logo a equação terminal e desigualdades de Bellman certificam limites contra políticas dependentes do histórico. Para uma política de transporte candidata, a avaliação racional resolve o sistema de equações de chegada. A melhoria de política busca igualdade de Bellman; se não a atingir, o envelope terminal fornece um limite externo. O módulo herdado `random_comparator_contract.Pair` reconstrói estas verificações. O transporte terminal pode ser estritamente mais poderoso: no controle endógeno de sorteio antecipado versus retardado, os ganhos são Bernoulli(1/2), o envelope terminal é [0,1/2], mas o risco causal é 1/4: o segundo sorteio deve ter distribuição condicional Bernoulli(1/2) mesmo após a realização do primeiro.

## 5. Teorema minimax de regras causais fixadas antes da loteria

Dado um menu finito de controladores P e outro de comparadores O (por padrão P), o custo ótimo esperado de referência para σ é C(σ)=min_{o∈O} E[g_o]. O comparador conhece σ e não observa o estado físico além da própria regra de aquisição. `expected_oracle` subtrai a constante C; `first_optimal` usa o primeiro minimizador; `worst_optimal` inclui todos os minimizadores como escolhas adversariais; `random_optimal` escolhe uniformemente entre eles; `specified` permite pesos racionais arbitrários por regra (não exige optimalidade). Os dois menus podem ser distintos, caso em que até o regret esperado pode ser negativo. Para desconto, usa-se C_β(σ)=min_o E[sum β^t c_t^o], e o comparador esperado é uma cadeia constante com perda (1-β)C_β. Não se seleciona um oráculo de ganho médio para um problema descontado.

Para cada par de planos e regra fixa, obtenha intervalos [L_{σ,o,p},U_{σ,o,p}] para o maior risco nos acoplamentos. Para loterias de referência, faça a média ponderada dos intervalos. A natureza pode escolher o acoplamento separadamente para cada par de planos realizados, mas a regra σ e a escolha da distribuição de referência são fixadas antes da loteria privada do agente. Essa retangularidade por pares é necessária à redução matricial; não se supõe uma lei conjunta multi-mundo. Com linhas i indexadas por regras e referências, o valor é min_w max_i sum_p w_p M_ip. Para qualquer prior λ e loteria w:

$$\min_p\sum_i\lambda_i L_{ip}\ \le V\le\ \max_i\sum_p w_p U_{ip}.$$

A cota inferior usa a pior linha ≥ média pelas λ, seguida da minimização linear no simplex. A superior avalia a loteria candidata contra todas as linhas. Igualdade certifica o ótimo no menu declarado. Os pesos numéricos são somente propostas; o verificador racional recalcula todas as entradas necessárias. Em expectativa não há transporte a resolver. `infinite_endogenous_game` aceita `objective='mean'|'tail'|'excess'`, `threshold`, `coupling`, `initial`, `reference`, `comparators`, `reference_weights`. Para média assintótica, deixe `discount=None,prefix=None`; para desconto use `discount` em (0,1) e `prefix` de 1 a 12. O resultado descontado não é normalizado. O CVaR é avaliado para pares por `infinite_endogenous_pair(analysis='cvar')`, não otimizado conjuntamente sobre todo o menu de controladores.

### Enumeração de classe completa

Com K estados de memória, X* estados disponíveis ao adversário, A* ações disponíveis no instante da seleção, R regimes, A ações e O observações, há exatamente R^(K X* A*) K^(K X* A R O X*) tabelas determinísticas rotuladas com memória inicial zero. Cada linha admite R ou K escolhas independentes. Fixar a memória inicial zero é sem perda por renomeação dos estados. A classe de até K estados pode ser imersa em K estados por estados inalcançáveis. `infinite_endogenous_enumerated` reconstrói a enumeração completa, rejeitando classes que excedem a cota (64), sem declarar completude para classes estocásticas contínuas. A síntese é sobre o menu de controladores fornecido, não sobre todos os controladores de memória arbitrária. O usuário pode construir menus pelo `controller_synthesis_contract.menu`, conferindo a marca de completude. Uma regra estocástica renovada a cada etapa não é equivalente à loteria inicial de regras determinísticas; classes recorrentes e ganhos podem mudar.

## 6. Quantis, perfis e CVaR de pares

Para cada par, o suporte de G_R é finito, formado por diferenças de ganhos recorrentes. A união S desses suportes ao longo das regras e menus contém todo ponto de salto possível. Para 0≤α<1, o quantil minimax é o menor u∈S tal que V_tail(u)≤α. Uma cota inferior de V_tail(u)>α exclui u e pontos inferiores; uma cota superior ≤α certifica u como admissível. O máximo do suporte é sempre admissível. `infinite_endogenous_quantile` verifica todos os pontos da união (até 64). Não se aplica ao desconto infinito, cujo suporte pode ser infinito.

Perfil cardinal de regras: A_k=max_{1≤|J|≤k} V(J), mantendo modelos, menus, regra de referência e acoplamento. A monotonicidade decorre de expansão da classe adversarial; o código calcula subfamílias de k regras (equivalente a até k por monotonicidade). O singleton pode ser positivo, por incerteza contrafactual ou restrição do menu. O contrato `specified` é excluído do perfil porque seus pesos estão indexados pelo catálogo completo. O programa verifica cobertura de todas as subfamílias.

Para um par fixo, CVaR_α(G_R)=min_u [u+E(G_R-u)_+/α], α é massa da cauda superior. A minimização sobre acoplamentos troca de ordem com a minimização sobre limiares no suporte. A maximização admite cota superior por qualquer limiar e cota inferior por misturas de leis atingíveis (a mistura continua admissível no contrato bicausal), com avaliação racional do CVaR. A implementação reutiliza `random_comparator_cvar`. Não se confunde CVaR de uma mistura com média dos CVaRs, nem CVaR estático do ganho limite com CVaR dinâmico aninhado. O limite de iterações pode manter um intervalo.

## 7. Teorema de truncamento descontado

Para cada par de políticas e cada acoplamento, |R_∞−R_H|≤β^H/(1−β)=B_H porque a diferença de perdas por etapa está em [-1,1]. Logo, evento {R_H>u+B_H} implica {R_∞>u}, que implica {R_H>u−B_H}; a mesma desigualdade de deslocamento vale para a função excesso. Todo acoplamento de prefixo admite extensão por produto das marginais futuras, e restrições de prefixo das leis infinitas são admissíveis. Portanto os extremos prefixais nos dois limiares limitam os respectivos extremos infinitos. A síntese usa estes intervalos como entradas do jogo. O gap pode não desaparecer em um átomo, mesmo com H crescente. A expectativa descontada é exata por μ(I−βP)^(-1)r. O termo de truncamento não é usado para a média assintótica sem desconto.

## 8. Teorema de garantias uniformes para pares fixos

Quando as duas cadeias induzidas têm ganhos constantes g e k em todos os estados alcançáveis, resolva r−g=h−Ph e s−k=v−Qv. A diferença acumulada de perdas é t(g−k)+h(X_0)−h(X_t)−v(Y_0)+v(Y_t)+M_t, com M martingal sob qualquer acoplamento bicausal. A amplitude dos incrementos centrados é limitada pela soma das amplitudes condicionais de h e v; B=osc(h)+osc(v). A fronteira diádica de Hoeffding do módulo 1.6.33 garante simultaneamente R_t≤t(g−k)+B+radius(t,α) com probabilidade ≥1−α. Se g=k, a cota superior é sublinear O(sqrt(t log log(et))) para α fixado; se não, permanece o termo de deriva. O certificado funciona sem mistura rápida e sem ergodicidade, desde que o ganho seja constante e os potenciais existam. `analysis='uniform'` usa `horizons` e `alpha`, não exige um acoplamento inicial específico. Para fronteiras afins, `analysis='crossing'` usa a avaliação de prefixo e o envelope martingal posterior da versão 1.6.36; sem condições adequadas, retorna um intervalo (possivelmente trivial). A síntese geral da probabilidade de cruzamento infinito não é implementada nesta versão: somente avaliação de pares fixos.

## 9. Teorema de lock-in causal em horizonte ilimitado

Com m≥2 ações iniciais e dois regimes de perdas constantes 0 e 1, o adversário reativo escolhe o regime pela primeira ação e conserva-o para sempre. Inclua todas as regras que mapeiam a ação inicial em um dos dois regimes; para cada j há uma regra com regime favorável somente na ação j. O comparador conhece a regra, logo sua perda ótima é 0 para qualquer regra que permita o regime favorável. Para qualquer distribuição p das primeiras ações, escolha j de menor massa, p_j≤1/m. A diferença de ganhos vale 1 com probabilidade ≥1−1/m; o comparador é determinístico na perda, de modo que o acoplamento não modifica esse fato. A distribuição uniforme garante que, para qualquer regra não constante, a probabilidade de perda relativa 1 é ≤1−1/m; regras constantes dão regret 0. Daí q=1−1/m, valor ótimo esperado q, excedência ótima q para 0≤u<1, 0 para u≥1 e 1 para u<0. Quantil ótimo é 1 se α<q e 0 caso contrário. CVaR minimax da família vale min(1,q/α) para 0<α<1. Para qualquer fronteira não negativa o(t), um regime desfavorável permanente cruza eventualmente a fronteira: a probabilidade minimax de cruzamento é q. Esta prova vale mesmo para agentes com memória arbitrária e regras que não mudam de regime após a primeira decisão. Ela não constitui uma caracterização de todos os adversários adaptativos. O núcleo do adversário pode ser implementado com três estados internos (inicial, favorável, desfavorável), independentemente de m. Um adversário antecipado constante neste controle não causa policy regret. Congelar o regime desfavorável realizado ao avaliar o comparador daria incorretamente regret zero em vez de um.

## 10. Interfaces, reprodução e limites

```python
from mobs.infinite_endogenous import infinite_endogenous_game, infinite_endogenous_pair
from mobs.infinite_endogenous_benchmark import constant_modes, lockin_rules, constant_controller, delayed_endogenous
from mobs.verify import verify_job
M = constant_modes(); R = lockin_rules(); C = [constant_controller(2,i) for i in range(2)]
assert verify_job(infinite_endogenous_game(M,R,C))['bounds'] == [0.5,0.5]
# Mesmo mecanismo, comparador com outro histórico; envelope de risco causal.
result = verify_job(infinite_endogenous_pair(*delayed_endogenous()))['result']
assert result['causal_maximum']['bounds'] == [0.25,0.25]
```

```sh
python -m mobs run examples/infinite_endogenous.json --out resultado.json
python -S -m mobs.verify resultado.json
python -m unittest discover -s tests -p test_infinite_endogenous.py -v
python -S -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

30 trabalhos sintéticos; 758 registros novos, dos quais 755 classificados como exatos. Os três registros não exatos são cotas uniformes, não ótimos. 52 testes específicos, inclusive adulteração de cobertura, tabelas inválidas, contratos de desempate, serialização JSON, cadeia de perdas realizadas, estados ocultos e oráculos descontados. Os 843 trabalhos anteriores foram preservados. Limites: até 8 regimes, 8 estados físicos, 4 ações e observações, 4 estados de memória de cada decisor; 16 estados alcançáveis por cadeia e produto até 64 para transportes; 64 regras e controladores, 512 pares, 5 regras no perfil, 64 pontos de suporte, prefixo descontado até 12, limites herdados adicionais. A enumeração exata rejeita classes maiores; propostas numéricas podem produzir intervalos. Não há garantia de decidibilidade, consistência de aprendizagem, síntese irrestrita, ambiguidades contínuas de transdutores, coerência estrutural multi-mundo, ou optimalidade dinâmica de CVaR no problema geral. A verificação compartilha as construções racionais de cadeias e transporte com o solucionador; não é prova formal em Lean nem revisão por pares.

## Referências

- Arora, R.; Dekel, O.; Tewari, A. (2012). Online Bandit Learning against an Adaptive Adversary: from Regret to Policy Regret. ICML. https://arxiv.org/abs/1206.6400
- Moulos, V. (2021). Bicausal Optimal Transport for Markov Chains via Dynamic Programming. ISIT. https://arxiv.org/abs/2010.06831
- Nguyen-Tang, T.; Arora, R. (2024). Learning in Markov Games with Adaptive Adversaries: Policy Regret, Fundamental Barriers, and Efficient Algorithms. NeurIPS. https://arxiv.org/abs/2411.00707
- Referências de cadeias finitas, CVaR e concentração: ver as notas anteriores `COMPARADORES_ALEATORIOS_HORIZONTE_ILIMITADO.md`, `ADVERSARIOS_ENDOGENOS.md`, `REGRET_SEM_DESCONTO.md` e `OTIMIZACAO_GERAL_CVAR.md`.
