# Otimização assintótica de kernels polinomiais gerais

MOBS Core 1.6.51 — especificação matemática e implementação de referência.

## 1. Contrato e escopo

O problema é escolher um parâmetro **fixo** θ em um conjunto semialgébrico real Θ definido por polinômios racionais e conectivos booleanos. A cada θ corresponde uma cadeia de Markov finita homogênea P(θ), distribuição inicial μ(θ) e recompensas vetoriais R(θ), todas com entradas polinomiais racionais. Um parâmetro pode ocorrer repetidamente e em diversas linhas e fontes. Não se exige afinidade, convexidade ou ergodicidade. Admite-se Θ aberta, fechada, desconexa, de dimensão inferior ou ilimitada. A escala das recompensas não é limitada a [0,1]; para cada ponto, as recompensas de uma cadeia finita são finitas.

A validade estocástica é uma condição universal no domínio declarado: cada entrada de P e μ deve ser não negativa e cada linha e μ devem somar 1. O módulo **não recorta silenciosamente Θ**. Se um ponto inválido for descoberto por decomposição exata, retorna `invalid_kernel` acompanhado de uma amostra algébrica. Um domínio vazio retorna `infeasible`. O problema é diferente de controlar P de forma retangular, adaptativa ou variável no tempo; tampouco realiza síntese universal de políticas parcialmente observáveis.

As operações simbólicas usam SymPy; a decisão é realizada pela CAD própria do MOBS. Nenhuma decisão Z3 é utilizada nesta extensão, e as funções de isolamento/comparação de extremos usam aritmética racional de Sturm. A certificação por replay da CAD não é equivalente a uma prova formal em Lean nem a uma identidade de Positivstellensatz portátil.

### Critérios

Para cada estado i, R_i∈ℝ^m. Definimos φ(r) como uma das funções:

- `stage`: r₁ (m=1);
- `difference`: r₁−r₂ (m=2);
- `spread`: max r−min r;
- `max_regret`: max(0,r₁−min_{j>1}rⱼ), uma diferença com referências fixas no vetor, não um oráculo reotimizado.

A cadeia tem ganho médio vetorial aleatório G=lim_{T→∞} T⁻¹Σ_{t<T}R(X_t) quase certamente, por recorrência finita. Os cinco critérios são:

1. `average_stage`: lim E[T⁻¹Σ φ(R(X_t))].
2. `limit`: E[φ(G)].
3. `limit_tail`: Pr(φ(G)>u), excedência **estrita** do ganho limite.
4. `limit_excess`: E[(φ(G)−u)₊].
5. `limit_cvar`: CVaR_α(φ(G)), α∈(0,1] é a massa da cauda superior.

No caso periódico a média de Cesàro e os ganhos ainda existem. A distribuição instantânea não precisa convergir. `limit_tail` não significa lim Pr(T⁻¹ΣR>u) em um átomo u. O CVaR é estático do ganho limite e não aninhado. Para cada θ, por convergência quase certa e limitação das recompensas naquela cadeia, o CVaR da média converge para o CVaR do ganho (com φ contínua); não se troca inf/sup em θ com esse limite sem hipóteses adicionais de uniformidade.

## 2. Teorema da partição de suportes

Considere as arestas não diagonais E(θ)={(i,j):i≠j, P_ij(θ)>0}. A relação de suporte é definida por igualdades e desigualdades estritas de polinômios. Logo Θ é união disjunta de um número finito de estratos Θ_E (alguns vazios), com E fixo. As componentes fortemente conexas terminais, portanto as classes recorrentes, são invariantes em cada estrato. A presença/ausência de auto-laços não altera as classes nem a validade do cálculo de ganhos de Cesàro.

**Construção.** Uma CAD de dimensão d inclui o domínio, os polinômios de validade estocástica e todas as probabilidades não diagonais não identicamente nulas. Cada célula recebe uma amostra algébrica exata. Pela invariância de sinais, o domínio, a validade e o suporte são constantes na célula. Agrupar as células factíveis por suporte descobre todos e somente os estratos não vazios, sem enumerar todas as 2^(n(n−1)) possibilidades. Predicados de arestas com sinal constante em todo Θ podem ser removidos sem modificar os estratos. Mesmo que o agrupamento seja desconexo, o grafo continua fixo.

**Prova.** Uma aresta existe exatamente quando o polinômio associado tem sinal positivo; as restrições booleanas dependem apenas dos sinais. A cobertura cilíndrica integral do espaço garante que todo θ pertence a uma célula examinada. As componentes terminais dependem somente das arestas positivas. ∎

## 3. Teorema da representação racional das estatísticas recorrentes

Fixe um estrato Θ_E. Reconstrua o kernel formal removendo as arestas ausentes, conservando as entradas polinomiais das arestas presentes e colocando P_ii=1−Σ_{j≠i}P_ij. Esse kernel formal coincide com P em Θ_E, mesmo quando as igualdades de normalização só valem em um subconjunto algébrico de dimensão inferior.

Para cada classe recorrente C, a distribuição estacionária π_C satisfaz

    (I−P_CC^⊤)π_C = 0,   1^⊤π_C = 1.

Uma equação redundante é substituída pela normalização. A matriz resultante é invertível em cada θ do estrato: por irreducibilidade, a dimensão do núcleo de I−P_CC^⊤ é um, e o vetor estacionário normalizado é único. O vetor ganho é g_C=Σ_{i∈C}π_C(i)R_i.

Para o conjunto T dos estados transientes, defina B_{iC}=Σ_{j∈C}P_ij. As probabilidades de atingir as classes são a matriz H=(I−P_TT)⁻¹B, pois o raio espectral de P_TT é menor que 1 para todo θ do estrato. Não se exige que esse raio seja uniformemente afastado de 1. As massas de classe são λ_C=Σ_{i∈C}μ_i+Σ_{i∈T}μ_i H_{iC}.

Por Cramer, π, H, λ e g são funções racionais em θ com denominadores não nulos em Θ_E. A implementação usa inversão simbólica e verifica os resíduos das equações matriciais exatamente. O ganho limite tem lei Σ_C λ_C δ_{g_C}, porque a cadeia absorve em uma classe recorrente com probabilidade 1 e a média temporal de cada classe converge quase certamente para seu ganho estacionário. Periodicidade não altera a conclusão.

O ganho da função de etapa é Σ_C λ_C Σ_{i∈C}π_C(i)φ(R_i), que em geral difere de Σ_C λ_C φ(g_C). ∎

## 4. Teorema de representação semialgébrica dos riscos

Sobre cada estrato, funções máximo, mínimo, valor positivo e comparações com um limiar admitem partições finitas por sinais de diferenças racionais. Para r=N/D, D≠0, o sinal de r é o sinal de ND, pois r=ND/D². Logo toda condição pode ser expressa por polinômios racionais, sem escolher arbitrariamente um sinal para o denominador.

Para o CVaR de ganhos escalares z_C=φ(g_C), ordene z_{i₁}≥…≥z_{i_k}, com λ as massas correspondentes. Se Σ_{j<r}λ_{i_j}≤α≤Σ_{j≤r}λ_{i_j}, então

    CVaR_α = (Σ_{j<r} λ_{i_j}z_{i_j} + (α−Σ_{j<r}λ_{i_j})z_{i_r})/α.

Essa expressão trata átomos fracionários e massas zero. As condições de ordenação são semialgébricas; todos os empates podem ser cobertos por sobreposição de partes, nas quais os valores coincidem. Massas de valores racionalmente idênticos podem ser agregadas antes da enumeração. Para α=1, o risco é a esperança. A implementação enumera ordens e cortes dentro do orçamento; cap excedido gera `unknown`.

Os cinco critérios, portanto, são funções racionais por partes em uma partição semialgébrica finita. As probabilidades de excedência podem apresentar descontinuidades adicionais nos limiares, mesmo com suporte fixo. ∎

## 5. Teorema da otimização exata e da identificação de regiões ótimas

Para cada estrato e cada parte k, escreva J=N_k/D_k e condições F_k(θ). O grafo do objetivo é

    F_k(θ) ∧ D_k(θ)≠0 ∧ zD_k(θ)−N_k(θ)=0.

A união sobre k e E descreve exatamente todos os pares admissíveis (θ,z). Por eliminação de quantificadores, a projeção dos parâmetros fornece o conjunto semialgébrico unidimensional dos valores atingíveis. Em um domínio não vazio, cada extremo finito é algébrico real (inclui racionais); extremos podem ser infinitos. A existência de um extremo não implica seu atingimento. No espaço de valores, uma fronteira é atingida se pertence a uma seção verdadeira. Se a primeira/última região verdadeira é um setor aberto, o extremo correspondente é excluído, ou infinito se não possui fronteira.

O algoritmo executa uma CAD de valores por estrato, depois compara exatamente extremos algébricos por isolamento de Sturm. O ínfimo global é o menor ínfimo local e o supremo global é o maior supremo local. O extremo global é atingido se ao menos um estrato o atinge. Se qualquer estrato não foi resolvido, não se afirma um extremo global certificado. O caso de uma única expressão racional constante dispensa a CAD de valores, pois o suporte já foi provado não vazio.

Para um extremo racional b, a região ótima é a união das partes com N−bD=0. Para um extremo algébrico irracional b, seja q um polinômio inteiro que o identifica e (l,u) um intervalo racional que contém exatamente essa raiz. A região ótima é a união das partes com q(N/D)=0 e l<N/D<u, convertidas em condições polinomiais. Não há necessidade de aproximar o parâmetro ótimo por um racional. As fórmulas usam as coordenadas originais, mesmo quando igualdades afins foram eliminadas internamente. Se sua compilação exceder um cap, `optimizer_regions` poderá ser `null` naquela direção sem invalidar o extremo já certificado. Uma lista vazia significa que o extremo não é atingido (incluindo extremos infinitos). ∎

**Completude matemática versus implementação.** A combinação de decomposição de sinais completa, sistemas lineares exatos e eliminação de quantificadores sobre os reais é um procedimento de decisão para a classe declarada, removidos os limites e supondo a correção dos algoritmos algébricos. Não se promete que toda instância caiba nos recursos atuais. A CAD pode ter complexidade duplamente exponencial; as expressões racionais podem crescer substancialmente. São rejeitados contratos acima dos limites de formato; limites de CAD, estratos e peças geram `unknown`. A versão não constitui certificação formal independente da CAD/SymPy.

## 6. Integração com SCMs dinâmicos fatorados

O modelo dinâmico da versão 1.6.46 tem fontes primitivas de memória finita, independentes entre si, equações estruturais acíclicas em cada fatia, intervenções locais e periodicidade finita. O estado aumentado inclui fase, valores de todas as fontes e estados endógenos de todos os mundos. Em cada fase, para uma realização u' das fontes,

    P(s,s') = Σ_{u':F(s,u')=s'} ∏_j K_{j,phase}(u'_j|u_j;θ).

As fontes são independentes condicionalmente aos respectivos estados. Compartilhar um bloco de parâmetros não significa compartilhar os sorteios entre fontes. Todos os mundos recebem a mesma realização das fontes compartilhadas. As probabilidades iniciais também são produtos. Por isso tanto P como μ são polinomiais, inclusive com múltiplos blocos e parâmetros repetidos na mesma etapa. O algoritmo constrói o conjunto de estados alcançáveis por arestas formalmente não nulas, que contém todos os estados alcançáveis em qualquer parâmetro admissível. Estados adicionais sem probabilidade inicial ou de chegada não alteram o ganho esperado.

Cada simplex de dimensão k−1 é parametrizado pelas primeiras k−1 coordenadas e pela última massa 1−Σ θ_i. Os blocos são ordenados lexicograficamente pelo nome. Se não há parâmetros, introduz-se uma coordenada fictícia igual a zero. O parâmetro `parameter_domain` admite restrições semialgébricas adicionais nessas coordenadas. O método recompila o modelo no verificador, evitando confiar em kernels polinomiais fornecidos separadamente.

## 7. Controles analíticos

### 7.1 Descontinuidade quadrática

P_01=P_10=t² em [0,1], estado inicial 0 e recompensa R=(0,1). Para t=0, o estado inicial é absorvente e g=0. Para todo t>0, a distribuição estacionária é (1/2,1/2) e g=1/2, inclusive quando a cadeia tem período 2. Extremos 0 e 1/2, atingidos.

### 7.2 Ínfimo não atingido em domínio compacto

P_01=t², P_10=t, μ=(0,1), R=(0,1). Em t=0, g=1; em t>0, g=t/(1+t). Ínfimo 0 não atingido, máximo 1 atingido. Não se estende a expressão racional cancelada à fronteira, onde mudam as classes recorrentes.

### 7.3 Singularidade direcional

P_01=p², P_10=q². Em p,q>0, g=p²/(p²+q²). Os limites ao longo de q=kp são 1/(1+k²). Em (0,0), o resultado depende de μ (0 para μ=(1,0)). No quadrado fechado, extremos 0 e 1 são atingidos; no quadrado aberto, ambos são não atingidos. A CAD trata todas as faces relevantes, sem supor continuidade em (0,0).

### 7.4 Máximo algébrico interior de kernel não afim

P_01=t, P_10=t²+1/8, 0≤t≤3/4. O ganho é g=t/(t+t²+1/8), inclusive t=0 por absorção em 0. A derivada tem sinal de 1/8−t², logo o máximo ocorre em t=√(1/8). O máximo é 2−√2, raiz real de índice 1 de z²−4z+2. O algoritmo descobre o polinômio automaticamente pela projeção do conjunto de valores.

### 7.5 Distribuições de ganhos multiclasse

Dois estados absorventes, massa r=t(1−t) na classe de ganho 1 e massa 1−r na de ganho 0. A esperança máxima é 1/4; CVaR com massa de cauda 1/2 tem máximo 1/2. Probabilidade estrita de ganho >1/2 tem máximo 1/4; excesso esperado acima de 1/2 tem máximo 1/8. No controle com ganhos t e 1−t equiprováveis, CVaR com α=1/2 é max(t,1−t), cuja imagem é [1/2,1].

### 7.6 Fatores dinâmicos com parâmetros reutilizados

Duas fontes iid independentes compartilham o parâmetro t, mas não seus sorteios. O evento U=0,V=1 possui probabilidade t(1−t). A cadeia aumentada tem quatro estados e transições quadráticas. O supremo do ganho é 1/4, atingido em t=1/2; o mínimo é 0. Com dois blocos independentes p,q e objetivo U=V=1, a probabilidade é produto das massas, e a cadeia compilada contém produtos de coordenadas de blocos distintos.

### 7.7 Distinção de critérios

Uma cadeia determinística alterna entre recompensas vetoriais (0,1) e (1,0). A média temporal do spread por etapa vale 1. O spread dos ganhos médios vale 0. Isso demonstra que os objetivos não podem ser substituídos uns pelos outros. Em controles de fontes persistentes, as probabilidades de absorção (e não somente as distribuições estacionárias de classe) determinam o risco.

### 7.8 Não comutação entre otimização e limite temporal

Considere dois estados, R=(0,1), estado inicial 1, P_01=0 e P_10=t² com 0<t<1. Para qualquer t admissível, o estado 1 é transiente e o ganho médio infinito é 0. Porém a recompensa esperada no instante k é (1−t²)^k. Para cada T finito, a média esperada T⁻¹Σ_{k<T}(1−t²)^k tem supremo 1, pela aproximação t→0⁺. Assim,

    sup_t lim_T E[media_T] = 0,
    lim_T sup_t E[media_T] = 1.

O algoritmo certifica exatamente o primeiro valor. O segundo decorre diretamente da soma finita e é um resultado analítico; não foi estimado por simulação. Isso mostra por que não se pode substituir a otimização assintótica por truncamentos uniformes sem uma hipótese de uniformidade.

A auditoria suplementar `tools/polynomial_average_validation.py` também compara 420 avaliações de expressões racionais simbólicas com a resolução direta por frações em uma cadeia de quatro estados, abrangendo 28 pontos, seis suportes, três funções de comparação e cinco critérios. Os resultados estão em `release/artifacts/reports/polynomial_average_validation.json`; não entram novamente na contagem de testes ou trabalhos da referência.

## 8. API, certificado e execução

```python
from mobs.polynomial_average import polynomial_average, polynomial_dynamic_average
from mobs.polynomial_average_benchmark import irrational, shared
from mobs.verify import verify_job

j = polynomial_average(**irrational())
r = verify_job(j)
assert r['maximum']['value'] == {'polynomial':[2,-4,1], 'root':1}
assert r['maximum']['attainment'] == 'attained'
# Regiões de parâmetros ótimos (lista de fórmulas polinomiais)
print(r['optimizer_regions']['maximum'])

j = polynomial_dynamic_average(**shared())
print(verify_job(j)['maximum'])
```

`polynomial_average_fixed` usa cálculos independentes com frações e sistemas lineares racionais para uma escolha racional de θ. Permite comparar resultados com as funções racionais compiladas. As entradas de P, μ e R podem ser escalares racionais (inteiros, Fraction, strings) ou listas de termos `{'powers':[...], 'coefficient':...}`; a fórmula do domínio usa a gramática de `mobs.exact_real_contract` (`atom`, `conj`, `disj`, `not`, `implies`, `true`, `false`). Números algébricos são polinômio em ordem crescente de coeficientes e índice 1-based entre raízes reais distintas, ou `{'rational': ...}`.

O certificado contém CAD de suporte, amostras e classes de cada estrato, funções racionais de distribuição estacionária, absorção e ganhos, peças semialgébricas do objetivo e CAD de valores. O verificador recompila e reproduz a cobertura, as equações e os extremos e compara o certificado inteiro por serialização canônica. O código não chama o Z3, não converte extremos para floats e não confia em resultados numéricos externos. A referência anterior continua com suas dependências próprias. O teste de bloqueio do backend Z3 verifica a separação.

```sh
python -m pip install '.[cad,projection,algebraic]'
python -m mobs run examples/polynomial_average.json --out result.json
python -m mobs.verify result.json
python -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

## 9. Limites e próximos passos

Até seis coordenadas de parâmetros, 12 estados (incluindo estados aumentados no SCM), seis recompensas por estado, até 256 estratos configuráveis (64 padrão) e até 1024 peças configuráveis (256 padrão). As opções de CAD são as mesmas da versão anterior (por padrão 12.000 células, 300 polinômios projetados, grau 24, 2.048 termos, matriz de subresultantes de ordem 24 e 1.000.000 unidades de trabalho; há caps maiores configuráveis). O formato polinomial original admite grau total ≤128 e 4096 termos. Tais limites não são garantias de tempo/memória. Sistemas grandes, muitas classes concorrentes ou expressões racionais de grau alto podem ser inconclusivos. A versão contém controles deliberadamente limitados e não conta `unknown` como exato.

Escolhas de escopo: otimização de uma família fixa de kernels polinomiais, risco estático assintótico e parâmetros reais de dimensão finita. A síntese de estratégias irrestritas em ambientes parcialmente observáveis, kernels escolhidos adversarialmente a cada etapa, dependência latente temporal irrestrita infinita sem representação finita, certificação formal em Lean, algoritmos CAD parciais mais eficientes e verificação algébrica integral sem SymPy não foram resolvidos nesta extensão. Não há avaliação empírica nem reivindicação de prioridade científica.

## 10. Referências matemáticas

- J. B. Norris. *Markov Chains*. Cambridge University Press, 1997. Classes recorrentes e teorema ergódico para cadeias finitas.
- S. Junges, E. Ábrahám, C. Hensel, N. Jansen, J.-P. Katoen, T. Quatmann e M. Volk *Parameter synthesis for Markov models: covering the parameter space*. Formal Methods in System Design, 62, 181–259, 2024. DOI: [10.1007/s10703-023-00442-X](https://doi.org/10.1007/s10703-023-00442-X). Funções de solução racionais em regiões graph-preserving e síntese paramétrica.
- G. E. Collins. Quantifier elimination for real closed fields by cylindrical algebraic decomposition. In *Automata Theory and Formal Languages*, LNCS 33, 1975.
- S. Basu, R. Pollack, M.-F. Roy. *Algorithms in Real Algebraic Geometry*. Springer, 2ª ed., 2006.
- R. T. Rockafellar, S. Uryasev. Optimization of conditional value-at-risk. *Journal of Risk*, 2(3), 2000.
- Documentação anterior do MOBS: `OTIMIZACAO_GLOBAL_CONTINUA_SEM_DESCONTO.md`, `FATORACOES_CAUSAIS_DINAMICAS_GERAIS.md`, `ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md`, `CERTIFICADOS_INVIABILIDADE_INDEPENDENTES_Z3.md`.
