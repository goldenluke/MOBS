# Otimização global contínua sem desconto

MOBS Core 1.6.40. Especificação, demonstrações, algoritmos e escopo. A extensão trata mecanismos estruturais com **uma lei fixa**, renovada independentemente em cada etapa, e núcleos de Markov que pertencem ao envoltório convexo de uma lista finita de matrizes racionais. A lei é escolhida uma vez, não adaptativamente ao estado conjunto. Não se substitui o problema por um MDP retangular nem por uma malha de parâmetros. A classe global é contínua, mas os limites de recursos da implementação são explícitos. O objetivo é fornecer limites matematicamente válidos para ínfimo e supremo; a obtenção do ótimo exato depende de cada problema.

## 1. Contratos de custo e risco

No contrato estrutural herdado, um tipo de resposta f∈Ω é uma tabela de saídas potenciais, p∈Δ(Ω), e o politopo de leis admissíveis é P={p≥0:Ap=b}, incluindo normalização, marginais e restrições de eventos. No espaço conjunto S, J(s,f) é a transição determinística de todos os mundos, e P_p(s,s')=Σ_{f:J(s,f)=s'}p_f. A distribuição inicial μ não depende de p. O vetor de perdas por estado r(s)∈[0,1]^m também é fixo.

`structural_global_average(marginals,worlds,initial,objective,threshold,criterion,constraints,depth,resolution,cutoff,max_cells,alpha)` utiliza exatamente o contrato `dyn_spec` da versão 1.6.39. `parametric_global_average(transitions,rewards,initial,...)` fornece diretamente P_1,...,P_v e define P(w)=Σ_i w_i P_i, w∈Δ_v. Neste segundo caso `law` no resultado é o vetor de pesos das matrizes, não uma tabela estrutural. `vertices` e `weights` permitem reconstruir a lei de ambos os contratos. Um terceiro ponto de entrada é `structural_endogenous(...,analysis='global_average',...)`, para a redução determinística já suportada por `endogenous_model`.

Seja φ a função de custo escalar `max_regret` (máximo de zero e diferenças do primeiro mundo contra os restantes), `difference` (primeiro menos segundo), `spread` (máximo menos mínimo), `tail` (indicador estrito do max_regret maior que threshold), ou `excess` (parte positiva do max_regret menos threshold). Os critérios são:

- `average_stage`: J(p)=E_p[lim_{T→∞} T^{-1}Σ_{t<T}φ(r(S_t))].
- `limit`: J(p)=E_p[φ(lim_{T→∞}T^{-1}Σ_{t<T}r(S_t))].
- `limit_cvar`: J(p)=CVaR_α(φ(lim_{T→∞}T^{-1}Σ_{t<T}r(S_t))), com massa de cauda superior α∈(0,1].

As convergências quase certas existem para cada cadeia finita homogênea, inclusive periódica ou multiclasse. As funções são limitadas; por convergência dominada o primeiro objetivo também é o limite da média dos custos esperados. Não se confunde média de diferenças absolutas com diferença absoluta de médias. `tail` no critério `limit` é a probabilidade de excedência estrita do ganho limite, não a conclusão sobre o limite das probabilidades de excedência dos prefixos em um átomo. `limit_cvar` é estático no ganho limite, não CVaR aninhado ao longo do tempo. A massa α só altera o objetivo `limit_cvar`.

## 2. Por que desconto e média não são intercambiáveis

Com β<1, a versão anterior utilizava a contração de Bellman e o acoplamento de sequências para majorar a variação da perda normalizada descontada. Não existe módulo de continuidade global análogo para J sem hipóteses adicionais. Duas matrizes arbitrariamente próximas podem possuir diferentes classes recorrentes.

Controle estrutural: dois mundos têm estados binários x e y, ambos começam em zero, e cada um atualiza o bit por XOR com seu próprio bit exógeno. As marginais exógenas são Bernoulli(1/2). A lei conjunta é determinada pela massa de discordância d∈[0,1]. O bit de paridade Z=x XOR y muda com probabilidade d. Se d=0, a paridade é sempre zero; para 0<d≤1, sua média temporal é 1/2 (para d=1 a cadeia é periódica). Logo o custo médio de `spread` é 0 em d=0 e 1/2 no restante. Os dois ganhos marginais são 1/2, de modo que `limit` e `limit_cvar` de `spread` são zero em todo o politopo. Essa descontinuidade acontece mesmo com marginais fixas e mecanismo estrutural coerente.

## 3. Teorema de cobertura estratificada

**Teorema 1.** Seja V={v_1,...,v_k} o conjunto completo de vértices do politopo estrutural (ou a lista de geradores fornecida no modelo paramétrico). Toda lei admissível é Σ_i w_i v_i, w∈Δ_k. Para cada conjunto não vazio I⊆{1,...,k}, considere a carta aberta Δ_I^+ com pesos estritamente positivos em I e nulos fora de I. Em cada carta o grafo de transições positivas é constante, igual à união dos grafos dos geradores de I. Assim também são constantes as classes recorrentes e o conjunto de estados alcançáveis da distribuição inicial. A união das 2^k−1 cartas cobre a classe completa.

**Prova.** O politopo é limitado pela normalização e não negatividade, e o teorema fundamental dos politopos fornece a representação convexa por vértices. Para uma entrada da matriz de transição, P(w)_{xy}=Σ_i w_i P_i(x,y) é soma de não negativos, sendo positiva exatamente quando algum termo de um gerador ativo é positivo. Todo vetor w tem suporte não vazio. ∎

A implementação enumera os vértices racionalmente: a eliminação de Gauss fornece p=a+Bz, com d coordenadas livres. Em cada vértice existem d restrições de não negatividade linearmente independentes ativas em relação ao espaço afim dado, mesmo se o politopo for degenerado. Enumera-se cada conjunto de d índices, resolve-se B_I z=−a_I, descarta-se sistemas singulares e candidatos que não satisfazem Ap=b,p≥0. Duplicatas são removidas. Não se supõe que todas as desigualdades ativas sejam independentes. No contrato paramétrico a lista de geradores pode incluir pontos redundantes; a cobertura continua correta.

O algoritmo não chama um LP numérico para decidir a existência de uma carta. Todas as combinações são reconstruídas no verificador. Uma carta da simplex de pesos não precisa corresponder biunivocamente a uma face geométrica do politopo de leis; essa redundância não prejudica a cobertura. O código rejeita um problema que ultrapasse o limite de enumeração, em vez de declarar completude parcial.

## 4. Teorema de florestas e representação racional positiva

Para uma carta I, elimine estados não alcançáveis da distribuição inicial pelo grafo união. Seja n o número remanescente de estados e C_1,...,C_c as classes fechadas recorrentes. Um máximo in-forest F é uma floresta dirigida que inclui todos os estados, orienta cada árvore para sua raiz, tem uma raiz em cada C_j e contém n−c arestas. Seu peso é W_F(w)=∏_{(x,y)∈F}P(w)_{xy}. Escreva r_F(x) para a raiz atingida desde x na floresta.

**Teorema 2 (representação).** A projeção de Cesàro da cadeia é

$$\Pi_{xy}(w)=\frac{\sum_{F:r_F(x)=y}W_F(w)}{\sum_F W_F(w)}.$$

Essa é a forma estocástica do teorema clássico das florestas de Markov (Leighton–Rivest; Chebotarev–Agaev). O denominador D é positivo na carta, porque um grafo finito sempre admite uma floresta máxima com pesos positivos; as arestas são lineares não negativas nos pesos. O grau homogêneo é n−c.

Para `average_stage`,

$$ J(w)=\frac{\sum_F W_F(w)\sum_x\mu_x\phi(r(r_F(x)))}{D(w)}.$$

Para `limit`/`limit_cvar`, basta reconstruir as probabilidades de absorção λ_j e as diferenças de ganhos dentro de cada C_j. Para uma raiz q_j∈C_j escolhida em F, defina a massa da classe na floresta como Σ_{x:r_F(x)=q_j} μ_x. A média dessa estatística sob pesos W_F/D é λ_j. Para um representante x_j∈C_j, a média de r(r_F(x_j)) é o vetor de ganhos estacionários da classe. Diferenças de pares são computadas diretamente no numerador (e não subtraindo intervalos independentes de ganhos marginais); isso conserva cancelamentos, inclusive a igualdade de ganhos.

**Corolário.** Todas as estatísticas necessárias são razões homogêneas N_l(w)/D(w) com denominador comum e coeficientes não negativos de D. Os numeradores podem ter sinais. Expandindo em monômios, D=Σ_e d_e w^e com d_e>0, N_l=Σ_e n_{el} w^e, e

$$ \frac{N_l}{D}=\frac{\sum_e d_e w^e (n_{el}/d_e)}{\sum_e d_e w^e}. $$

Portanto cada estatística está entre o menor e o maior quociente de coeficientes, sem exigir continuidade do quociente na fronteira. Cada termo tem o mesmo grau; cancelar fatores monomiais comuns a todos os numeradores e D não muda a razão no interior da carta.

O código enumera uma raiz por classe, as escolhas de arestas de saída de cada nó não raiz, rejeita ciclos, expande os produtos lineares com Fraction, e agrega as estatísticas da floresta. Os melhores testemunhos globais factíveis são recalculados por resolução direta das equações estacionárias, de Poisson e de absorção, independentes da fórmula de florestas. Testes adicionais com cadeias racionais geradas aleatoriamente conferem a identidade para múltiplas cartas e critérios.

## 5. Cobertura de cartas unidimensionais e extremos não atingidos

**Teorema 3.** Em uma carta de dois geradores w=(1−t,t), 0<t<1, cancele as menores potências comuns de t e 1−t. O denominador resultante possui coeficientes não negativos e é positivo em toda a extensão fechada [0,1]: pelo cancelamento há um monômio sobrevivente não nulo em cada extremo. As razões admitem extensão contínua. Em base de Bernstein de grau d, os coeficientes vetoriais são os coeficientes homogêneos divididos por binom(d,i). Como a base é não negativa e o denominador é positivo, os quocientes de coeficientes fornecem um envelope em [0,1]. A subdivisão de de Casteljau com aritmética racional produz envelopes nas duas metades cuja união cobre o segmento. Refinando todas as metades, os envelopes convergem uniformemente para a faixa da função razão, pois os coeficientes de Bernstein em intervalos de diâmetro tendendo a zero convergem para os valores locais do polinômio; D permanece separado de zero após cancelamento.

Para o critério escalar `average_stage`, se os quocientes de coeficientes não nulos estão ordenados monotonicamente pelo expoente de t, então a razão é monotônica. Com x=t/(1−t)>0, é uma média ponderada de valores v_i=n_i/d_i com pesos d_i x^i. A derivada em log x é Cov(v_i,i), cuja expressão como soma de pares é não negativa (ou não positiva) sob a ordem. Se os valores extremos diferem, a monotonicidade é estrita no intervalo aberto. Os extremos são os limites nos dois endpoints; **nenhum é atingido no interior**. Se todos os quocientes coincidem, a razão é constante.

Os limites da extensão fechada de uma carta aberta não são automaticamente valores da cadeia nos endpoints reais. Para objetivos contínuos nas estatísticas, podem ser usados como limites de sequências factíveis, fornecendo a cota interna de ínfimo/supremo (não testemunho factível). Os endpoints reais são computados separadamente nas cartas singleton. Para `limit`/`limit_cvar` com objetivo `tail`, não se usa esse raciocínio de continuidade, pois o indicador pode mudar em um átomo. A subdivisão ainda fornece cotas, mas não garante fechamento.

### Controle explícito de não atingimento

P(t)=(1−t)P_0+tP_1, com

P_0=[[1,0,0],[0,1,0],[0,1,0]], P_1=[[0,1,0],[0,0,1],[1,0,0]].

O estado inicial é 0 e sua perda é 1; as demais são zero. Em t=0 o estado inicial é absorvente e J(0)=1. Para t>0, o balanço dá π_0=π_2=tπ_1, logo J(t)=t/(1+2t). Assim inf J=0 e sup J=1, somente o sup é atingido. A computação certifica a monotonicidade estrita da razão na carta aberta e os valores dos singletons. O melhor testemunho factível encontrado não é falsamente chamado de ótimo.

### Controle de máximo interior

Uma cadeia com relógio de três fases cobra 1 somente se os dois primeiros sorteios, com parâmetros t e 1−t, ocorrerem em uma ordem designada. Sua média é t(1−t)/3. Ambos os vértices valem zero e o máximo é 1/12 em t=1/2. O solver obtém [1/12,1/9] sem subdivisão e fecha [1/12,1/12] após uma bissecção.

## 6. Cobertura simplicial multidimensional

**Teorema 4.** Um simplex de pesos pode ser dividido ao meio substituindo cada um dos vértices de uma aresta pelo seu ponto médio em um dos filhos. A união dos dois filhos é o simplex original. Para um filho, a mudança de coordenadas é linear não negativa; por exemplo w_i=z_i+z_j/2, w_j=z_j/2, demais w_l=z_l. A expansão binomial de cada monômio produz novo denominador de coeficientes não negativos e estatísticas com numeradores no mesmo suporte. O envelope de razões de coeficientes continua válido em qualquer ponto onde D>0, inclusive em aproximações a pontos singulares. Repetir subdivisões e manter todas as regiões não refinadas certifica a cobertura.

O código cancela fatores monomiais comuns, faz bissecção da maior aresta em cada célula selecionada, transforma os coeficientes exatamente e avalia o baricentro interno como candidato factível. Em regiões em que a extensão do denominador não se anula, uma sequência de refinamentos cujo diâmetro máximo tende a zero aproxima uniformemente a razão. Em dimensão ≥2, contudo, cancelar monômios comuns não basta para remover todas as singularidades. D pode conter, por exemplo, w_1+w_2 na vizinhança do vértice w_0=1; o valor pode depender da direção de aproximação. Por isso o método usa também uma cobertura logarítmica.

## 7. Cobertura logarítmica de razões de monômios

**Teorema 5 (cobertura sem corte de pesos).** Se D=Σ_e d_e w^e com d_e>0 e grau comum, selecione uma potência dominante w^{e_*}≥w^e em cada ponto de uma carta positiva. Fixe q=1+1/r>1 racional e escreva w_i proporcional a q^{-x_i}; pela homogeneidade, pode-se fixar x_k=0, com demais x_i∈R. Defina g_e=(e−e_*)·x≥0. O monômio normalizado w^e/w^{e_*}=q^{-g_e}. A região de cada pivô é um cone poliédrico em x. O conjunto de todos os pivôs cobre a carta, com sobreposição nas igualdades.

Para cada g_e, use intervalos de expoentes [l_e,h_e], permitindo h_e=+∞. A massa relativa está entre q^{-h_e} (zero se infinito) e q^{-l_e}. O termo pivô é fixado em 1, garantindo que o denominador normalizado é ≥d_{e_*}>0, mesmo quando os pesos originais tendem a zero. Os vínculos entre expoentes são desigualdades lineares racionais. Eliminação de Fourier–Motzkin (FM) exata permite excluir células inviáveis e encontrar um representante racional em coordenadas logarítmicas. Se o limite de FM é excedido, a célula permanece no envelope externo. A divisão em intervalos contíguos preserva cobertura; as regiões não subdivididas nunca são descartadas. ∎

Para cada célula, relaxe a dependência entre razões de monômios, preservando seus intervalos. Uma estatística é média de v_e=n_e/d_e com massas z_e=d_e q^{-g_e}∈[l'_e,h'_e]. O mínimo da média em uma caixa com denominador positivo é encontrado iniciando nas massas inferiores e elevando sucessivamente as massas dos menores valores à cota superior, testando os prefixos; o máximo usa a ordem inversa. Prova: uma solução extrema de razão R pode diminuir sua média aumentando uma massa de valor v_e<R ou diminuindo massa de valor v_e>R. Existe extremo nos vértices correspondentes a um limiar de valores. Esta é uma relaxação da célula real, não um conjunto de testemunhos factíveis.

### Aproximação uniforme sem hipóteses de mistura rápida

Considere a cobertura integral, removendo os limites de implementação. Para cada pivô, subdivida todos os g_e em bins unitários [j,j+1] até um corte L, mais o bin [L,+∞). A largura de cada razão é ≤ε=max(1−1/q,q^{-L}). Como D normalizado ≥d_{e_*}, para duas escolhas de massas na mesma caixa a diferença de cada média é no máximo

$$\operatorname{osc}(v)\,\epsilon\frac{\sum_e d_e}{d_{e_*}}.$$

Isso segue da identidade da diferença de médias (subtraia uma média constante do numerador) e do limite de variação da massa total. O mínimo dos d_e é positivo em cada carta finita. Logo as larguras tendem a zero quando q↓1 e q^{-L}→0. A cobertura é finita para cada q,L, sem eliminar regiões próximas a singularidades.

Para aproximar testemunhos, FM encontra x racional em cada célula factível. Subtraia min_i x_i e arredonde as coordenadas para inteiros. As razões normalizadas mudam por fatores limitados por q^{±2d}, com d o grau dos monômios; isso dá erro uniformemente pequeno conforme q↓1. Os pesos q^{-inteiro}, normalizados, são racionais e estritamente positivos. O código avalia-os na carta, sem pressupor que o arredondamento permaneça na célula. Removendo também o limite sobre o expoente de testemunho, as duas cotas convergem ao ínfimo/supremo para objetivos contínuos nas estatísticas. A prova é de aproximabilidade global, não uma garantia de taxa eficiente, nem garantia de fechamento em execução com limites fixos. Para o indicador estrito de ganho limite, a aproximação por estatísticas contínuas pode não decidir igualdade exata; esse caso permanece com cotas válidas e pode ficar intervalar. O algoritmo devolve a interseção do envelope logarítmico com o simplicial, preservando a validade.

## 8. Risco de classes recorrentes e CVaR

**Teorema 6 (composição de intervalos).** Para cada C_j, os envelopes de suas diferenças de ganhos fornecem limites [a_j,b_j] para φ(g_j); para a massa de absorção, [l_j,h_j]. O risco esperado pertence aos extremos de Σ_j λ_j z_j com l_j≤λ_j≤h_j, Σλ_j=1, a_j≤z_j≤b_j. Para CVaR, use a mesma caixa de leis e valores. CVaR superior é monótono em cada perda e em dominância estocástica de primeira ordem. A menor distribuição na caixa de massas é obtida alocando primeiro às menores perdas a massa que resta após as cotas inferiores, respeitando as cotas superiores. A maior usa a ordem oposta. Isso minimiza/maximiza simultaneamente a probabilidade de exceder todo limiar, pois preenche cada prefixo ordenado ao máximo (ou mínimo). Avalia-se o CVaR dessas duas leis por preenchimento racional da cauda. As cotas são válidas mesmo que as estatísticas estejam correlacionadas, pois a caixa relaxa as relações.

Para `spread` usam-se intervalos de diferenças de todos os pares; |d| tem limite inferior 0 se o intervalo contém zero, senão min(|a|,|b|), e superior max(|a|,|b|). Para `max_regret` e `excess`, as operações máximo e parte positiva são monótonas. Para `tail`, apenas se todo intervalo estiver estritamente acima do limiar certifica-se 1; se o superior não exceder o limiar, certifica-se 0; caso contrário mantém-se [0,1]. O CVaR é contínuo para α fixado positivo nas probabilidades e nas perdas limitadas: usando a representação variacional em limiar η no intervalo de perdas, a diferença é majorada por ||c−c'||∞+osc(c)/α·TV(λ,λ') quando as listas de classes são fixas. Isso justifica a extensão da convergência por cartas ao critério `limit_cvar` contínuo.

## 9. Composição de extremos e certificado de atingimento

Para cada carta I, o módulo fornece [L_I,U_I] que contém todos os valores e um conjunto de candidatos internos reais. Limites de endpoint contínuos podem ser acrescentados como valores de sequências. Se m_I é o menor desses valores e M_I o maior, o ínfimo global está em [min_I L_I,min_I m_I]; o supremo global em [max_I M_I,max_I U_I]. O relatório `minimum`/`maximum` são esses intervalos, não afirmações de existência de minimizadores/maximizadores. `best_feasible_minimum` e `best_feasible_maximum` sempre contêm uma lei admissível e seu valor exato, validado independentemente. `endpoint_limits` são dados separados da carta e não são testemunhos de atingimento.

Se um intervalo fecha e o melhor testemunho factível coincide com seu extremo, o status é `attained`. Se fecha, nenhuma testemunha o atinge e toda carta ou tem uma cota externa estritamente separada do extremo ou possui monotonicidade estrita certificada com esse extremo apenas como limite de endpoint, o status é `not_attained`. Nos demais casos `undetermined`. A falta de uma testemunha não basta para afirmar não atingimento. O mesmo vale para supremo e máximo. Essa classificação é suficiente, não completa para todo problema.

## 10. Resultados de controle e reprodutibilidade

| Controle | Ínfimo | Supremo |
|---|---|---|
| Paridade estrutural, custo por etapa | 0 | 1/2 |
| Paridade, discrepância de ganhos | 0 | 0 |
| Reset binário, custo por etapa | 0 | 1 |
| Reset, discordância fixada em 1/3 | 1/3 | 1/3 |
| Alternância estrutural | 1/2 | 1/2 |
| Não atingimento | 0 (não atingido) | 1 |
| Dois parâmetros (um segmento), máximo interior | 0 | 1/12 |
| Três pesos, controle de produto (analítico 1/108) | 0 | [1/108,29/3072] |
| Absorção multiclasse, risco médio limite | 1/4 | 3/4 |
| Absorção multiclasse, CVaR de cauda 1/2 | 1/2 | 1 |

No controle com três pesos, o custo é w_0w_1w_2/4, com máximo analítico 1/108. Essa informação é usada como referência independente, não como premissa do solver. O limite superior computacional grosseiro 1/60 foi reduzido a 29/3072. A execução refinada não declarou o ótimo exato. O controle direcional usa dois estados absorventes e um estado inicial que fica parado quando w_0=1. Para w_1+w_2>0, J=w_2/(w_1+w_2); o vértice w_0=1 vale 1/2. A carta interior contém direções que se aproximam de 0 ou 1 mesmo quando ambos os pesos tendem a zero. A cobertura logarítmica encontra candidatos próximos dos limites sem excluir pesos pequenos.

```python
from mobs.global_average import structural_global_average, parametric_global_average
from mobs.global_average_benchmark import parity, nonattainment
from mobs.structural_multiworld_benchmark import binary
from mobs.verify import verify_job
r = verify_job(structural_global_average(binary(2), parity(), [1,0,0,0], objective='spread'))
assert r['maximum'] == [0.5,0.5]
s = verify_job(parametric_global_average(*nonattainment()))
assert s['minimum'] == [0,0] and s['minimum_attainment'] == 'not_attained'
```

```sh
python -m mobs run examples/global_average.json --out resultado.json
python -S -m mobs.verify resultado.json
python -m unittest discover -s tests -p test_global_average.py -v
python -S -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

## 11. Limites de escopo e complexidade

A enumeração exata usa até 32 tipos estruturais, 50.000 bases potenciais, seis vértices/geradores, até 63 cartas, 12 estados alcançáveis por carta, 250.000 combinações de florestas por carta, 350.000 florestas no total, 256 monômios por carta de floresta, 4.096 no total, e 3.000.000 de passos de expansão por carta. A subdivisão unidimensional usa profundidade até 8; a multidimensional até 128 bisseções simpliciais; a cobertura logarítmica usa resolução até 64, corte até 256, até 512 bisseções por carta, e FM com 12.000 desigualdades intermediárias. Testemunhos logarítmicos com expoentes maiores que 512 não são materializados. Limites podem provocar rejeição de instâncias grandes ou intervalos largos; não são hipóteses teóricas de validade. O código é integralmente racional e o verificador recompõe o algoritmo sem NumPy/SciPy. A validação direta das cadeias e os controles analíticos são independentes de partes específicas do solucionador, mas não são uma revisão independente de todo o sistema nem uma prova em Lean.

O solver não cobre parâmetros contínuos não politópicos gerais, kernels racionais com coeficientes negativos sem representação por geradores estocásticos, custos que variem com a lei, otimização simultânea de controladores de memória irrestrita, incerteza sobre a própria estrutura causal, aleatoriedade estrutural temporalmente dependente irrestrita, ou otimização global de CVaR dinâmico aninhado sem desconto. A decisão exata de desigualdades polinomiais e de atingimento em dimensão superior permanece além do contrato. Não se reivindica originalidade dos teoremas clássicos utilizados; a combinação operacional de cobertura por suportes, envelopes de florestas e distinção de atingimento é uma construção deste núcleo a ser revisada externamente.

## Referências

- Leighton, F. T.; Rivest, R. L. The Markov Chain Tree Theorem. MIT/LCS/TM-249. https://publications.csail.mit.edu/lcs/pubs/pdf/MIT-LCS-TM-249.pdf
- Chebotarev, P.; Agaev, R. Forest matrices around the Laplacian matrix. Linear Algebra and its Applications 356 (2002), 253–274. https://arxiv.org/abs/math/0508178
- Literatura de síntese paramétrica de modelos de Markov: *Parameter synthesis for Markov models: covering the parameter space*. Formal Methods in System Design. https://doi.org/10.1007/S10703-023-00442-X
- Rockafellar, R. T.; Uryasev, S. Optimization of Conditional Value-at-Risk. Journal of Risk, 2000.
- Documentação herdada: [ACOPLAMENTOS_ESTRUTURAIS_MULTI_MUNDO.md](ACOPLAMENTOS_ESTRUTURAIS_MULTI_MUNDO.md), [CVAR_DINAMICO_ANINHADO.md](CVAR_DINAMICO_ANINHADO.md).
