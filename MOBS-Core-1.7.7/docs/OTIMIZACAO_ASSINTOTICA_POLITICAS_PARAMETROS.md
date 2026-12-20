# Otimização assintótica conjunta de políticas e parâmetros (Core 1.6.52)

## 1. Contrato e distinções

Esta extensão resolve, dentro dos orçamentos da CAD, problemas de síntese sobre uma família semialgébrica de políticas estacionárias parametrizadas ou controladores estocásticos de memória finita (FSC), simultaneamente com uma família semialgébrica de mecanismos polinomiais. A natureza escolhe **um único** parâmetro antes da trajetória, que permanece fixo. O controlador não conhece o parâmetro, exceto no contrato informado; suas observações são os rótulos físicos declarados. A classe de políticas não inclui misturas iniciais sobre FSCs inteiros a menos que representadas na própria família. Não se confunde com ambiguidade retangular, adversário endógeno reativo, CVaR aninhado ou síntese irrestrita universal de POMDPs.

Sejam $p\in A\subseteq\mathbb R^a$ (política) e $\theta\in B\subseteq\mathbb R^b$ (natureza), dois conjuntos semialgébricos **independentes** descritos sobre Q. O produto deve ser não vazio e a matriz $P(p,\theta)$ e a distribuição inicial $\mu(p,\theta)$ devem ser estocásticas em todo o produto. Um parâmetro de política não é uma variável observada pela natureza ao longo da trajetória, mas o mecanismo de decisão que o problema minimax escolhe primeiro. O código aceita recompensas polinomiais assinadas, inclusive ilimitadas sobre o domínio. Em cada ponto elas são finitas. As restrições booleanas sobre os dois blocos são distintas; uma restrição acoplando o domínio do agente ao parâmetro adversarial exigiria outro contrato.

O funcional $J(p,\theta)$ é um dos critérios da extensão polynomial_average: média esperada de custo por etapa, esperança de comparação de ganhos recorrentes, cauda estrita do ganho, excesso acima de limiar, ou CVaR estático do ganho. Para o modelo genérico aceita-se também spread, diferença e max-regret de componentes de recompensa, no sentido definido nessa extensão, não regret perante um oráculo reotimizado. Os três valores de minimização de custo são

- C = inf_p inf_theta J(p,theta), síntese cooperativa;
- R = inf_p sup_theta J(p,theta), síntese robusta;
- I = sup_theta inf_p J(p,theta), síntese informada.

Sempre C <= I <= R, incluindo valores estendidos. Não se invoca igualdade minimax para uma classe não convexa de ganhos. Mesmo que P seja afim nas linhas da política, as distribuições estacionárias geralmente não o são.

## 2. Compilação de FSC

Estados físicos x, ações a, memória m e observação determinística o(x). A ação é amostrada de $w_{m,o(x)}(a)$. Depois de y ser sorteado segundo $K_\theta(y\mid x,a)$, a memória é amostrada de $u_{m,a,o(y)}(n)$. O produto Markoviano possui kernel

$$P_{(x,m),(y,n)}=\sum_a w_{m,o(x)}(a)K_\theta(y\mid x,a)u_{m,a,o(y)}(n).$$

Cada linha desconhecida de tamanho k usa k-1 coordenadas livres, completadas pela última componente $1-\sum_{i<k}p_i$. Restrições não negativas garantem o simplex. Linhas fixas são verificadas racionalmente. A memória inicial é um índice fixo. A distribuição inicial do produto é $\mu_\theta(x)1_{m=m_0}$. A recompensa escalar é $r(x,m)=\sum_a w_{m,o(x)}(a)c_\theta(x,a)$. A média de custos realizados menos a média dessas recompensas condicionais converge a zero quase certamente pela lei forte de martingais de diferenças limitadas, para cada par fixo (p,theta); portanto os ganhos limites, inclusive seu CVaR, coincidem. Não se aplica esse argumento à soma de uma função não linear do custo realizado por etapa; o compilador FSC limita-se a custo escalar. O modelo genérico permite representar custos vetoriais em estados que incluam as ações realizadas.

Ações passadas e observações são as únicas entradas informacionais externas. Custos não são observados separadamente. Para permitir feedback de custos é preciso codificá-lo nas observações/estado. O validador verifica **todas** as linhas de K, mesmo ações fixadas com probabilidade zero; não redefine o domínio para esconder kernels inválidos. Parâmetros compartilhados nas transições e custos são preservados.

## 3. Estratificação e racionalidade

A CAD de suporte cobre A x B, verifica estocasticidade e identifica todos os padrões das arestas fora da diagonal. A diagonal é determinada pela soma da linha. Em cada estrato E, as classes recorrentes C e o conjunto transiente T são constantes. A distribuição estacionária de cada classe é solução única de $\pi P_C=\pi$, $\sum\pi=1$. As probabilidades de absorção resolvem $(I-P_{TT})H=P_{TC}$. Os sistemas têm determinantes não nulos sobre o estrato: por irreducibilidade da classe e transiência de T, respectivamente. Cramer fornece funções racionais. O código usa inversão simbólica exata e verifica os resíduos. Os ganhos $g_C=\sum_{x\in C}\pi_C(x)r(x)$ e os pesos de absorção geram a lei do limite quase certo do custo médio. O valor esperado por etapa pode diferir da esperança de uma função não linear dos ganhos.

Comparações entre ganhos e limiares refinam os estratos. Para CVaR, em cada ordenação descendente das perdas, preenche-se a cauda de massa alpha com átomos inteiros e o átomo final fracionário; as comparações entre massas e alpha são racionais semialgébricas. Assim, em cada peça $D_i$, $J=N_i/D_i'$ com $D_i'\ne0$. Não se presume continuidade entre estratos. Uma desigualdade $J\le z$ equivale, nessa peça, a $(N_i-zD_i')D_i'\le0$, válida mesmo se o denominador for negativo. A disjunção das peças fornece a relação de limiar, incluindo pontos de fronteira e igualdade em átomos. A desigualdade reversa é análoga.

## 4. Eliminação de quantificadores e atingimento

Sejam L(p,theta,z) a relação $J\le z$ e H(p,theta,z) a relação $J\ge z$. Os conjuntos de limiares são:

$$E_C=\{z: \exists p\in A\ \exists\theta\in B: L\};$$
$$E_R=\{z: \exists p\in A\ \forall\theta\in B: L\};$$
$$E_I=\{z: \exists\theta\in B\ \forall p\in A: H\}.$$

Os valores são inf E_C, inf E_R e sup E_I. A CAD própria do Core 1.6.49 elimina os quantificadores, fornecendo a união exata de células verdadeiras na reta de z. O resultado é algébrico se finito. A inclusão do extremo no conjunto indica o atingimento **externo**: no robusto, existe uma política que alcança o valor de seu supremo, mesmo se o parâmetro adversarial não o realiza; no informado, existe um parâmetro que realiza seu ínfimo de políticas, mesmo se nenhuma política atinge esse ínfimo. Cooperativo: existência de um par. Se E_R é vazio com domínio não vazio, R=+infinito; se E_I é vazio, I=-infinito. Um conjunto ilimitado na direção do extremo também é classificado. Uma região de domínio vazio é distinguida da vacuidade lógica de uma quantificação universal.

A extensão `policy_parameter_guarantee` calcula a fórmula livre em p para $\forall\theta\in B:J(p,\theta)\le z_0$. Um limiar algébrico é codificado por seu polinômio e um intervalo isolante de Sturm, selecionando uma única raiz; a eliminação usa a igualdade e o intervalo, não aproxima o limiar. O resultado pode ser falso (nenhuma política) ou descrever uma região desconexa. Não extrai uma estratégia funcional arbitrária nem representa uma política infinita por um número algébrico.

## 5. Reduções rigorosas

O verificador reconstrói as reduções antes de aceitar o certificado. Se a relação de custo não depende de um bloco e o domínio daquele bloco não é vazio, pode-se eliminá-lo sem otimização adicional, preservando a interpretação de atingimento. Domínios unidimensionais finitos com pontos racionais são detectados por CAD e substituídos por suas listas completas: disjunção para existencial, conjunção para universal. No informado com natureza finita, avalia-se separadamente cada hipógrafo e toma-se o maior extremo.

Para um único polinômio sobre caixas unitárias, se a função é separadamente convexa nas coordenadas adversariais, seu máximo na caixa ocorre em um vértice. De fato, fixadas as demais coordenadas, uma função convexa num intervalo é limitada superiormente pelo maior valor nas pontas. Iteração em cada coordenada produz a prova. A concavidade separada fornece a versão para mínimos de política. A condição suficiente implementada é o sinal coeficiente a coeficiente da segunda derivada, em caixas não negativas (derivada zero vale independentemente da outra caixa). O teste é conservador. Não se usa essa redução para um quociente racional geral nem para peças condicionais não triviais. A validade não depende de uma conjectura numérica de convexidade.

## 6. Políticas de história arbitrária: o que se prova

Para custo médio escalar com natureza fixa, observação plena do estado e todas as linhas de ação livres, o ótimo informado de um MDP finito é realizado por uma política estacionária determinística (teoria clássica de ganho ótimo/Blackwell, inclusive multiclasse). Ela está contida no FSC: repetir a mesma ação de estado em cada memória. Seja $R_\infty=\inf_\pi\sup_\theta\limsup_T E[(1/T)\sum_{t<T}c_t]$, onde pi usa histórico arbitrário, sem conhecer theta. Então $I\le R_\infty\le R_{FSC}$. A primeira desigualdade segue por troca da ordem e optimalidade informada; a segunda por inclusão. Se fecharem, há uma certificação sobre história arbitrária. Se a observação é parcial ou há restrições nas linhas de ação, esse lower bound informado não é automaticamente válido para a classe ampliada; o código não o emite. Para critérios não lineares de ganhos, a mesma conclusão não é inferida.

Caso especial: um estado, sem observação de custos nem outro feedback de theta, todas as linhas de ação livres. A distribuição de ações esperadas $w_T$ ao longo de T é independente de theta. Por compacidade do simplex, uma subsequência converge a w. Para cada theta, limsup de custo esperado >= w·c(theta). Logo $\sup_\theta\limsup_T\ge\sup_\theta w\cdot c(\theta)\ge\min_{w'}\sup_\theta w'\cdot c(\theta)$. Uma política estacionária de mistura constante aproxima o último ínfimo; ela pertence à classe FSC. O valor robusto FSC e o irrestrito coincidem. Não se usa permutação entre sup e limite, nem se pressupõe que o custo observado seja oculto fora desse contrato.

## 7. Controles analíticos

**Separação não convexa.** Um estado, duas ações, $c_0(t)=t^2$, $c_1(t)=(1-t)^2$, p é probabilidade da ação 0, $p,t\in[0,1]$. C=0. Para o informado, $\min(t^2,(1-t)^2)$ tem máximo 1/4 em t=1/2. Para o robusto, a convexidade em t dá $\sup_t J=\max(p,1-p)$; R=1/2 com p=1/2. O mesmo valor vale para todas as políticas sem feedback pelo teorema anterior. O limiar 49/100 é impossível; o limiar 1/2 seleciona exatamente p=1/2. Para os custos lineares t,1-t, I=R=1/2.

**Aprendizagem por observação.** t em {0,1}, após a primeira transição o estado físico é t independentemente da ação. Custos t e 1-t. Se ambos os estados emitem a mesma observação, um FSC estacionário sem memória tem R=1/2; se revelam t, R=0, também ótimo irrestrito por I=0. O custo transitório desaparece na média. Nenhuma conclusão geral é inferida sobre aprendizagem de parâmetros contínuos.

**Não atingimento.** Kernel com P01=p², P10=p, inicial no estado 1, custos (0,1), p em [0,1]. J(0)=1, J(p)=p/(1+p) quando p>0. C=R=0, não atingidos. I=0, atingido externamente por todo theta, embora o ínfimo interno não seja atingido. Mostra por que um domínio compacto de políticas não basta.

**Ótimo irracional.** P01=p, P10=p²+1/8, p em [0,3/4], custos (1,0). J=(p²+1/8)/(p+p²+1/8). O mínimo é sqrt(2)-1, atingido em p=sqrt(2)/4, descoberto por CAD sem fornecer o polinômio candidato. O polinômio da perda é z²+2z-1.

**Risco multiclasse.** A transição inicial absorve numa classe de custo 1 com probabilidade p t e na de custo 0 com probabilidade 1-p t. CVaR_alpha=min(1,p t/alpha); cauda estrita acima de 1/2=p t. Os resultados não são os CVaRs da média de custos condicionais por trajetória antes da absorção.

**Memória sintetizada.** Um estado físico; duas memórias que escolhem ações fixas de custo 1 e 0. A segunda memória volta deterministicamente à primeira; a linha de atualização da primeira é desconhecida. Se p é chance de ficar na primeira, J=1/(2-p); robusto e cooperativo=1/2 em p=0. O teste sintetiza transições internas e não somente pesos de ações.

**Perfil cardinal.** Três cenários discretos codificados por interpolação polinomial. No cenário i a perda é 1-w_i, com w no simplex de três ações. Para J de tamanho k, o minimax é 1-1/k (uniformizar as ações de J; o menor peso em J não pode superar 1/k). Logo O=(0,1/2,2/3), ordem crítica de saturação 3, excesso coletivo 1/6. `policy_parameter_profile` usa união das subfamílias de parâmetros, não interseção, pois a natureza pode escolher qualquer cenário. Subfamílias vazias/inconclusivas não são convertidas em zero.

## 8. Interfaces e exemplos

`policy_parameter_average(policy_dimension, parameter_dimension, policy_domain, parameter_domain, transitions, initial, rewards, objective='stage', criterion='average_stage', alpha='1/2', threshold=0, orders=None, limits=None, max_strata=64, max_pieces=256)`

Os polinômios de transição, inicial e recompensas usam coordenadas concatenadas [política..., natureza...]. Os dois domínios usam somente coordenadas locais. Formato polinomial esparso: `[{'powers':[...], 'coefficient':'1/2'}, ...]`; constantes podem ser números inteiros ou frações textuais. As fórmulas usam o contrato exact_real (atom, and, or, not, implies). `orders` permite escolher somente os problemas necessários. Retorna um job consumível por `verify_job`, com valores e provas.

`fsc_parameter_average(parameter_dimension, parameter_domain, transitions, initial, costs, observations, memory=1, initial_memory=0, action_rows=None, update_rows=None, policy_domain=None, ...)`: transitions[x][action][next_state], costs[x][action], action_rows[m][observation], update_rows[m][action][next_observation]. Linha `None` significa simplex desconhecido. A ordem das coordenadas é ações, depois atualizações, em ordem lexicográfica; `layout` registra a correspondência. Usa coordenada artificial fixada em zero se todas as linhas estiverem fixas. O domínio opcional de política restringe somente essas coordenadas, não as da natureza.

`policy_parameter_fixed(base,policy,parameter)` avalia exatamente o par racional com a biblioteca padrão, sem CAD. `policy_parameter_guarantee(base,threshold)` produz fórmula livre nas coordenadas da política. `policy_parameter_profile(base,parameter_sets)` enumera subfamílias de até cinco domínios de cenário; intersecta a união com o domínio-base da natureza. `base` é o modelo retornado por `policy_parameter_contract.model`, ou o campo `model` de um job genérico, ou `certificate.compiled_model` do FSC. O perfil emite excesso exato racional quando disponível; para diferenças irracionais distintas não constrói ainda um novo número algébrico.

Exemplo:
```python
from mobs.policy_parameter import fsc_parameter_average, policy_parameter_guarantee
from mobs.policy_parameter_benchmark import fsc_gap
from mobs.verify import verify_job
j = fsc_parameter_average(**fsc_gap())
r = verify_job(j)
assert str(r['values']['robust']['value']['rational']) == '1/2'
g = policy_parameter_guarantee(j['certificate']['compiled_model'], '1/2')
print(verify_job(g)['formula'])
```

## 9. Certificação, escopo e limites

O verificador recompila os modelos, reconstrói a CAD de suporte, os sistemas estacionários e de absorção, as expressões racionais, as reduções e as CADs de limiar; compara integralmente a saída e a prova. É independente do Z3 na nova rota, mas depende da aritmética simbólica SymPy e da correção do motor CAD próprio herdado. Trata-se de reprodução determinística de certificados, não uma prova formal em Lean. `unknown` preserva as conclusões parciais já verificadas, sem converter orçamento insuficiente em inviabilidade. Cada certificado contado corresponde a uma validação agregada de suporte/ordem, não a um teorema independente; uma ordem pode incluir várias CADs. Limites: até seis coordenadas totais (pelo menos uma em cada bloco), 12 estados aumentados, quatro ações e quatro memórias; os limites herdados de CAD, estratos, expressões e peças são configuráveis. Domínios não compactos são permitidos na rota genérica. Na rota FSC todas as probabilidades são parametrizadas por simplexes.

Ainda não há solução geral para síntese robusta de políticas de memória ilimitada sob observabilidade parcial; estratégias de aprendizagem de parâmetros, mistura de controladores inteiros não explicitada, adversários reativos, kernels racionais como entrada e otimização com dependência entre os domínios estão fora deste contrato. Não se pressupõe intercambiabilidade entre limite temporal e otimização. Os resultados são sintéticos. A revisão externa e prioridade científica não foram estabelecidas.

## Referências

- Puterman, M. L. *Markov Decision Processes: Discrete Stochastic Dynamic Programming*. Wiley, 1994, cap. 9 (MDPs de ganho médio).
- Blackwell, D. Discrete dynamic programming. *Annals of Mathematical Statistics* 33, 719–726, 1962.
- Junges, S.; Katoen, J.-P.; Pérez, G. A.; Winkler, T. The complexity of reachability in parametric Markov decision processes. *JCSS* 119, 183–210, 2021. DOI:10.1016/j.jcss.2021.02.006. (Resultado de alcance; não prova o contrato assintótico desta extensão.)
- Collins, G. E. Quantifier elimination for real closed fields by cylindrical algebraic decomposition, 1975.
- Rockafellar, R. T.; Uryasev, S. Optimization of conditional value-at-risk. *Journal of Risk* 2, 21–41, 2000.
