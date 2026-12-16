# Acoplamentos estruturais multi-mundo coerentes

MOBS Core 1.6.39. Extensão abstrata, independente de domínio. O núcleo anterior 1.6.38 é preservado. A teoria de funções de resposta finitas e transporte multimarginal é clássica; esta especificação integra suas consequências aos perfis de obstrução, certificados minimax e dinâmicas do MOBS. Não se afirma prioridade científica.

## 1. Contrato: uma única lei estrutural

Considere contextos finitos C={0,...,n−1}; cada contexto i tem alfabeto finito Y_i e distribuição marginal K_i. Defina Ω=∏_i Y_i, ordenado lexicograficamente (última coordenada varia mais rapidamente). Um elemento f de Ω é uma tabela de respostas determinística para todos os contextos. A mesma tabela é avaliada em todos os mundos, inclusive quando dois mundos consultam o mesmo contexto. Uma lei estrutural é p∈Δ(Ω). A condição marginal é ∑_{f:f_i=y}p_f=K_i(y). Um conjunto de restrições adicionais e=(scope,event,target) exige P_p(f_scope∈event)=target. `scope` é uma lista de índices distintos e `event` lista de tuplas admissíveis, na ordem de scope. Uma marginal conjunta completa pode ser especificada por eventos singleton, um por célula; restrições de suporte são eventos proibidos com alvo zero. Nenhuma independência latente extra é presumida.

**Teorema 1 (representação finita).** Toda função estrutural F(i,U) com as marginais declaradas induz uma lei p sobre Ω, pela aplicação U↦(F(i,U))_i. Reciprocamente, para qualquer p viável, tome U uniforme em [0,1], particione o intervalo em segmentos de comprimentos p_f e defina F(i,U)=f_i no segmento de f. As marginais e os eventos declarados são preservados. Portanto o politopo de leis é exato para esta classe de funções arbitrárias de um exógeno comum, não para classes adicionais que exijam independência de várias fontes exógenas ou fatorações causais não declaradas. O mesmo contexto recebe a mesma resposta no mesmo instante; contextos distintos podem ter marginais iguais sem que suas respostas sejam iguais. Não se identifica uma lei estrutural única a partir de marginais.

## 2. Auditoria e perfil de incompatibilidade

Escreva Ap=b para normalização e marginais, Ep=t para eventos. A auditoria minimiza δ∈[0,1], sujeito a Ap=b, p≥0, |Ep−t|≤δ. O produto das marginais sempre é viável no problema relaxado (δ=1). O ótimo δ*=0 se e somente se as restrições exatas são simultaneamente realizáveis, por compacidade. Uma cota inferior estritamente positiva prova incoerência; um candidato com δ=0 prova coerência. Se não houver nenhuma dessas condições, a conclusão é indeterminada. O estimando é a maior discrepância absoluta de eventos especificados, não a distância TV de uma marginal conjunta inteira, salvo quando restrições apropriadas codificam essa distância.

**Teorema 2 (perfil).** Para J⊆C, mantenha todas as marginais e imponha apenas eventos cujo escopo esteja contido em J. Denote o ótimo por S_J, com máximo de família vazia igual a zero. O perfil O_k=max_{1≤|J|≤k} S_J é não decrescente. Prova: o acréscimo de eventos só restringe o epígrafo viável. O excesso coletivo O_n−O_2 é não negativo (n≥2), e a primeira ordem cujo limite inferior é positivo fornece uma obstrução coletiva certificada, sem necessariamente provar que ordens menores são coerentes se seus limites não fecharam. Quando todas as cotas fecham, pode-se calcular a ordem crítica pela primeira igualdade com o valor global. A implementação retorna níveis e a primeira ordem provadamente inconsistente. O número de subproblemas é 2^n−1. O perfil não é o perfil de recuperação por decodificadores convexos do manuscrito original: a função objetivo e o mecanismo de ativação por escopo são distintos. Não se aplica a lei binomial original sem nova prova.

**Teorema 3 (ciclos binários).** Para marginais Bernoulli(1/2) em um ciclo de n≥3 vértices, exija que as extremidades de cada aresta discordem com probabilidade 1. Se n é par, a mistura uniforme de duas colorações alternadas complementares realiza todas as restrições. Se n é ímpar, qualquer atribuição binária possui pelo menos uma aresta monocromática, logo ∑_e P(discordância_e)≤n−1 e δ*≥1/n. Para atingir, escolha uniformemente a aresta violada e uma das duas colorações complementares que alternam nas demais arestas. Cada marginal é simétrica e cada aresta falha com probabilidade 1/n. Assim δ*=1/n. Para um ciclo ímpar simples todo subconjunto próprio induz floresta, cujas restrições são realizáveis; o perfil é zero até n−1 e 1/n no último nível. Em particular, o triângulo dá (0,0,1/3), excesso 1/3. É um contraexemplo à transferência automática da lei escalar entre ordens para este novo perfil.

No triângulo o máximo da soma das três discordâncias é 2, enquanto a soma dos máximos separados é 3. Também, três Bernoulli simétricas com independência de cada par não identificam a lei do trio: P(111) varia exatamente de 0 a 1/4 (misturas uniformes dos quatro vetores de paridade par ou ímpar). Estas são obstruções e ambiguidades de natureza diferente: incompatibilidade versus não identificação.

## 3. Certificados lineares independentes do otimizador

Todos os programas lineares usados têm a forma min c·x, Ax=b, Bx≤d, 0≤x≤1. O candidato primal x é validado racionalmente. Para qualquer y livre e z≤0, para todo x viável vale

D=b·y+d·z+∑_j min(0,c_j−(Aᵀy)_j−(Bᵀz)_j) ≤ c·x.

Prova: subtraia e some os multiplicadores das restrições. Como z≤0 e Bx≤d, z·Bx≥z·d. O mínimo do custo residual em cada coordenada do cubo é min(0,resíduo). O certificado [D,c·x] continua válido quando a proposta dual arredondada não fecha. Para maximizar, minimize −c e inverta as extremidades com sinal. O verificador reconstrói as restrições e os custos e não usa SciPy, NumPy nem o valor objetivo numérico do solucionador. A implementação numérica propõe um vértice e multiplicadores, tenta reconstruir racionalmente coordenadas e, se necessário, resolve as equações ativas. Se não obtiver candidato primal exato, rejeita explicitamente. `structural_audit` é o caminho de certificação de restrições contraditórias; o erro do LP de otimização estrita não é, sozinho, uma prova de inviabilidade. Um relatório exato significa igualdade de limites para o objeto matemático declarado, não verdade empírica.

## 4. Extremos de risco e CVaR

Para custo arbitrário racional c_f, E_p c é linear e seus extremos globais são LPs. Para massa da cauda α∈(0,1], CVaR_α(c;p)=min_η [η+E_p(c−η)_+/α]. O mínimo sobre p comuta com o mínimo sobre η. Para cada p, um limiar ótimo pertence ao suporte global finito de c; portanto basta examinar todos os valores distintos de c. O máximo pode ser formulado diretamente sobre (p,q) com Ap=b, Ep=t, ∑q=1, 0≤q, αq≤p, max q·c. A igualdade é a dualidade usual de CVaR para cada p; maximizar conjuntamente produz exatamente o extremo superior. Não se usa somente vértices de p para maximizar uma função côncava na lei.

No par Bernoulli simétrico, custo X_1−X_2 e cauda α=3/4, o extremo inferior é 0 e o superior 1/3. A esperança é zero para todas as leis. No triângulo, a soma das discordâncias tem CVaR máximo 2, em contraste com 3 sob soma de extremos pareados. Os parâmetros de risco são massas da cauda superior.

## 5. Teorema minimax de lei estrutural compartilhada

Para decisões d de menu finito e custos G_{d,f}, o agente escolhe uma loteria w sobre d. A natureza escolhe uma única lei p viável sem conhecer a realização privada da escolha; o custo é E_{w,p} G. A natureza não recebe autorização para escolher p diferente para cada d realizado. O teorema minimax finito-dimensional, com conjuntos compactos convexos, dá

V=min_w max_{p∈P} ∑_d w_d G_d·p = max_{p∈P} min_d G_d·p.

Qualquer p viável fornece limite inferior min_d G_d·p. Para w viável, um certificado dual do LP que minimiza −∑_d w_d G_d·p fornece limite superior. A geração de leis testemunhas alterna um jogo matricial sobre leis já obtidas e uma melhor resposta LP sobre todo P. O verificador usa somente os dois candidatos finais e o certificado de melhor resposta. A parada por limite de iterações preserva o intervalo. A composição de leis testemunhas é viável por convexidade. No triângulo, decisões são escolher uma aresta e custos são indicadores de discordância. A loteria uniforme sobre arestas dá ≤2/3; a lei uniforme nos seis vetores binários não constantes dá ≥2/3 para qualquer aresta. Logo V=2/3; permitir à natureza escolher uma lei depois de conhecer a aresta produz V=1. Esse é um jogo estático sobre custos de resposta, não uma síntese geral de políticas dinâmicas com uma lei persistente desconhecida.

## 6. Dinâmica de ruído estrutural comum

Cada mundo w é um autômato finito de estados x_w, com contexto c_w(x_w), destino determinístico d_w(x_w,y) e perda r_w(x_w)∈[0,1]. O estado conjunto s=(x_1,...,x_W) tem distribuição inicial conjunta explícita μ. Para uma tabela f, defina F_f(s)=(d_w(x_w,f_{c_w(x_w)}))_w. Para lei estrutural fixa p e sorteios independentes renovados f_t∼p, temos

P_p(s,s')=∑_{f:F_f(s)=s'}p_f.

**Teorema 4 (coerência por construção).** Cada etapa avalia todos os contextos na mesma tabela. Se dois mundos consultam o mesmo contexto, recebem a mesma saída; qualquer relação de eventos imposta a p vale para a tabela integral, não só aos contextos consultados. A distribuição condicional marginal de cada saída, dado o passado conjunto, é K_i. O produto de estados constitui uma cadeia homogênea finita. Cada marginal de mundo tem exatamente o kernel induzido por K e pela sua atualização, independentemente de p. A escolha de contexto pode depender do estado e do histórico codificado no autômato; o sorteio f_t é feito independentemente desse passado. Para uma função estrutural arbitrária de um U_t iid com essa lei, a construção é equivalente. Não equivale a um mecanismo geral com dependência temporal latente.

**Teorema 5 (limites e perdas realizadas).** Para cada classe recorrente fechada C da cadeia conjunta, seja g_w(C)=∑_{s∈C}π_C(s)r_w(s). A média temporal do custo de cada mundo converge quase certamente ao ganho da classe atingida. A lei conjunta dos ganhos é ∑_C P_μ(atingir C) δ_{(g_1(C),...,g_W(C))}. A periodicidade não impede essa convergência. Resolve-se sistemas lineares racionais de estacionariedade e alcance. Para qualquer função φ do vetor de ganhos, E φ(G) é calculada exatamente para p fixado. Em particular φ=max(0,g_1−min_{w>1}g_w) corresponde ao regret relativo ao melhor comparador realizado dentre os mundos fornecidos, truncado em zero. As opções `tail`, `excess`, `spread`, `difference` são definidas no código: `tail` e `excess` aplicam limiar ao máximo positivo de regret; `spread` é máximo menos mínimo; `difference` é diferença assinada dos dois primeiros mundos. O máximo de ganhos não é o ganho médio do máximo de perdas por etapa. `limit_risk` e `average_stage_risk` são distintos. `discounted_stage_risk` é (1−β)μ(I−βP_p)^−1 φ(r(s)), não CVaR do total descontado. O estado inicial é cobrado antes da transição.

## 7. Relaxação retangular e certificado de Bellman descontado

A classe fixa exige a mesma distribuição p em todas as visitas e estados. A relaxação permite selecionar uma lei p_s∈P a cada etapa, inclusive em função do passado conjunto, mas cada seleção ainda é uma tabela estrutural multi-mundo coerente. A seleção preserva marginais condicionais; em geral não é um mecanismo exógeno iid único. Para custo de etapa a(s)=φ(r(s)) e β∈(0,1),

T_min v(s)=a(s)+β min_{p∈P}∑_f p_f v(F_f(s)); analogamente T_max.

Monotonicidade e invariância por translação com fator β dão contração supremo e pontos fixos únicos. Por indução em horizonte finito e limite descontado, eles otimizam a classe retangular, mesmo contra seleções dependentes do passado. Para um vetor v e limites [d_s,u_s] do resíduo de T_min, v+min_s d_s/(1−β) é subsolução e v+max_s u_s/(1−β) supersolução. A normalização multiplica por 1−β. Para maximização use minimização do custo com sinal trocado. O verificador aplica LP primal-dual a cada linha e calcula resíduos; a proposta utiliza melhoria de política e avaliação racional de cadeia. O menu de leis fixas viáveis fornece a direção oposta da cota para o ótimo fixo. Não se equipara optimum retangular ao optimum de uma lei iid fixa.

### Controle alternante e separação estrita

Dois contextos binários simétricos. Os mundos alternam duas fases. Na primeira, o resultado de ambos é seu bit sorteado; na segunda, o segundo mundo inverte seu bit. Perdas são os bits armazenados, estado inicial com ambos zero. Se d=P(f_1≠f_2), o custo de etapa `spread` tem esperança d em tempos ímpares e 1−d em tempos pares positivos. Para p fixa, o custo descontado normalizado é

J_β(d)=(β d+β²(1−d))/(1+β).

Como todo d∈[0,1] é admissível, mínimo β²/(1+β) e máximo β/(1+β). Para a relaxação, escolha d=1 nas transições que produzem tempos ímpares e d=0 nas que produzem tempos pares: risco máximo β; escolha o contrário: mínimo 0. Em β=1/2, extremos fixos 1/6 e 1/3 (prova analítica), extremos retangulares 0 e 1/2 (certificados exatos). A cobertura geral da seção seguinte retorna intervalos para os extremos fixos, não utiliza a fórmula particular como premissa.

## 8. Otimização contínua da lei fixa descontada

**Teorema 6 (estabilidade por acoplamento).** Se TV(p,q)=e, acople maximamente as tabelas renovadas em cada etapa, de forma independente entre etapas. Comece com mesmo s_0. Até o primeiro desacordo nas tabelas, todos os mundos coincidem. Portanto, P(s_t^p≠s_t^q)≤1−(1−e)^t. Se a(s) tem amplitude M=max a−min a, a diferença do custo descontado normalizado satisfaz

|J(p)−J(q)|≤M(1−β)∑_{t≥0}β^t[1−(1−e)^t]=M β e/(1−β+βe).

A implementação reduz o sistema Ap=b, Ep=t por eliminação racional, expressando p=a+Bt nas coordenadas livres. Cada coordenada livre é uma probabilidade de tipo, limitada superiormente pelo mínimo de suas marginais. A caixa inicial é dividida deterministicamente em metades pela maior largura, até a profundidade escolhida. O verificador reconstrói a cobertura completa. Em cada caixa, um LP mantém todas as restrições exatas e minimiza uma folga comum para as restrições da caixa. Se o limite inferior for positivo, a célula não contém lei viável. Se não, o primal fornece uma lei globalmente viável (possivelmente fora da célula), usada como representante. A imagem afim da caixa fornece cotas coordenadas para o maior TV entre essa lei e todas as leis viáveis na caixa; o teorema converte essa cota em erro de objetivo. Cada lei testemunha é avaliada exatamente por sistema linear. O mínimo de limites inferiores das células e o menor valor testemunha formam o intervalo do mínimo global; o máximo de limites superiores e o maior valor testemunha formam o intervalo do máximo global. Não é apenas amostragem de uma malha. Para caixas não vazias e representantes na caixa, o erro tende a zero com diâmetro; o limite de profundidade implementado não promete precisão arbitrária. Células vazias não certificadas podem manter cotas frouxas. A lei fixa de custo médio e eventos do ganho limite podem ser descontínuos quando muda a classe recorrente; a cota acima não é transferida ao caso sem desconto.

No controle alternante, profundidade 2 fornece min [0,1/6], max [1/3,8/15]. Profundidade 5: min [3/22,1/6], max [1/3,4/11]. A amplitude do erro por célula diminui de 1/5 para 1/33. Quando restrições deixam uma única lei, o método fecha exatamente.

## 9. Aleatoriedade persistente

O contrato `structural_persistent_bounds` sorteia uma tabela f∼p uma única vez, independentemente do estado inicial, e reutiliza essa mesma tabela para sempre. Condicionalmente a f e s_0, a trajetória é determinística e termina em um ciclo; cada ganho e custo descontado são computáveis exatamente pela parte transiente e série geométrica do ciclo. Para cada f calcule J_f, então E J=∑p_f J_f. Seus extremos globais são LPs, inclusive para funções do vetor de ganhos, porque a aleatoriedade está na escolha inicial do tipo. Este contrato preserva as marginais da tabela exógena inicial, **não** garante K_i como kernel condicional ao histórico; observar uma saída informa sobre a tabela sorteada. Por isso não é uma subclasse de leis renovadas com mesmos kernels condicionais.

Exemplo de dois mundos que a cada etapa armazenam seus bits: sob sorteios renovados e marginais simétricas, ambos os ganhos são 1/2 quase certamente e o regret médio limite é zero, mesmo se a discordância instantânea é frequente. Sob tabela persistente anticorrelacionada, o máximo de E do regret positivo limite é 1/2. Isso separa dependência temporal da dependência contrafactual.

## 10. Integração com regras endógenas

O adaptador `structural_endogenous` utiliza os contratos de modelos, controladores e transdutores adversariais da versão 1.6.37. Para controladores e uma regra determinísticos, o estado de cada mundo é (estado físico, memória do agente, memória adversarial). Deste obtêm-se ação a e regime i no mundo próprio, sem congelar os regimes do mundo factual. O contexto estrutural comum é a chave (i,x,a), e o resultado é (o,y) de suporte positivo da linha correspondente. Estados alcançáveis são enumerados; a atualização de ambas as memórias é determinística. Se o mesmo contexto é usado em vários mundos, a saída conjunta é idêntica. O estado físico inicial pode ser compartilhado ou independente, explicitamente. O verificador reconstrói o modelo de todos os mundos a partir da regra e controladores antes de verificar o trabalho interno. Regras e controladores estocásticos são rejeitados nesse adaptador; coordenar suas sementes exigiria um contrato adicional de ordem de amostragem e independência entre exógenos. O modelo genérico aceita autômatos fornecidos explicitamente, não sintetiza políticas de memória ilimitada. A integração não torna toda lei bicausal sobre cadeias expandidas estruturalmente realizável, nem afirma resolver a otimização geral em todas as políticas e mecanismos simultaneamente.

## 11. Reprodução e limites computacionais

```python
from mobs.structural_multiworld import structural_profile, structural_game
from mobs.structural_multiworld_benchmark import binary, cycle, triangle_game
from mobs.verify import verify_job
print(verify_job(structural_profile(binary(3),cycle(3)))['levels'])
# [[0,0],[0,0],[1/3,1/3]]
print(verify_job(structural_game(binary(3),triangle_game()))['bounds'])
# [2/3,2/3]
```

```bash
python -m mobs run examples/structural_multiworld.json --out resultado.json
python -S -m mobs.verify resultado.json
python -m unittest discover -s tests -p test_structural_multiworld.py -v
python -S -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

Limites: até 10 contextos, 8 saídas por contexto e 1024 tipos de resposta, 128 restrições de eventos, 6 contextos no perfil, 512 tipos e 64 valores de custo no CVaR, 64 decisões no jogo. Dinâmica: 2 a 6 mundos, até 16 estados individuais e 64 estados conjuntos, produto estados×tipos até 32768, menus até 64 leis e 32 iterações de melhoria; cobertura contínua até 32 tipos, 8 dimensões livres e profundidade 8, com limite de trabalho adicional. Os limites são deliberados para evitar explosão combinatória. O solucionador pode rejeitar entradas ou devolver intervalos quando a reconstrução ou limites de recursos não permitem fechamento. Nenhuma prova de escalabilidade polinomial geral é reivindicada. A verificação é racional e não usa o otimizador, mas reutiliza as construções determinísticas do contrato; não é formalização Lean, validação empírica ou replicação científica externa.

## Referências

- Balke, A.; Pearl, J. Counterfactual probabilities: computational methods, bounds and applications. UAI, 1994. https://arxiv.org/abs/1302.6784
- Pass, B. Multi-marginal optimal transport: theory and applications. ESAIM M2AN 49, 1771–1790, 2015. https://www.numdam.org/item/10.1051/m2an/2015020.pdf
- Padh, K. et al. Stochastic Causal Programming for Bounding Treatment Effects. PMLR 213, 2023. https://proceedings.mlr.press/v213/padh23a.html
- Altschuler, J.; Boix-Adserà, E. Polynomial-time algorithms for multimarginal optimal transport problems with structure. Mathematical Programming, 2023. https://doi.org/10.1007/s10107-022-01868-7
- Ver também as notas anteriores de comparadores aleatórios, comparadores endógenos, CVaR e comparadores com memória ilimitada; a relação com resultados equivalentes na literatura exige revisão sistemática antes de qualquer reivindicação de originalidade.
