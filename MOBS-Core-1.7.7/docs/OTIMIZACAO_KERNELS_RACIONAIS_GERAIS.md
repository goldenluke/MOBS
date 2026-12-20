# Otimização de kernels racionais gerais — MOBS Core 1.6.53

## Escopo e contrato matemático

Seja Θ um conjunto semialgébrico sobre Q, com até seis coordenadas reais. A cadeia finita tem até 12 estados e seis componentes de recompensa. Cada entrada de P(θ), μ(θ) e r(θ) é uma função racional N(θ)/D(θ) representada por polinômios esparsos racionais. O formato aceita também constantes e polinômios da versão 1.6.51. A natureza escolhe um único parâmetro antes da trajetória. Não há mudança adversarial de θ durante a execução.

Uma entrada racional é `{"numerator": N, "denominator": D}`, em que N e D são escalares racionais ou listas de termos `{"powers": [...], "coefficient": ...}`. Um denominador identicamente nulo é erro de entrada. Uma fração não é uma extensão contínua: p/p é indefinida em p=0. Guardas de todos os denominadores declarados, inclusive os cancelados e os das recompensas de estados inalcançáveis, são conservados. Não há preenchimento implícito de pontos removíveis. Para declarar um valor em um polo removível, o usuário precisa fornecer outro modelo definido nesse ponto.

`pole_policy='reject'` (padrão) exige que toda entrada seja definida em Θ. `exclude` substitui Θ explicitamente por Θ ∩ {todos os denominadores não nulos}. Em ambos os casos, um ponto definido que viole a validade estocástica é erro do modelo, não um ponto a excluir. `undefined_kernel` também cobre polos na distribuição inicial ou nas recompensas. Se houver simultaneamente classes diferentes de pontos inválidos, o relatório apresenta um contraexemplo, sem afirmar que enumerou todos. `infeasible` significa domínio efetivo vazio. A avaliação pontual exige que o ponto seja definido e estocasticamente válido, independentemente da validade global da família.

## Proposição 1 — compilação semialgébrica

Para D≠0, N/D ≥ 0 equivale a ND ≥ 0. Para N/D ≤ z, a condição equivalente é (N−zD)D ≤ 0. Igualdades podem ser multiplicadas pelos denominadores não nulos. A prova é multiplicar por D²>0, preservando a ordem. O verificador armazena guardas originais e prova P≥0, μ≥0, soma de cada linha de P=1 e soma de μ=1 sobre o domínio efetivo. A prova de validade precede a otimização. A CAD própria constrói células sign-invariantes para todas essas fórmulas e para os produtos ND das transições entre estados distintos. Os polinômios podem ser simplificados após a preservação das guardas.

## Teorema 2 — estratificação e ganho limite

Sobre cada padrão de suporte E de transições entre estados distintos, as classes recorrentes C e os estados transientes T são invariantes. Dentro da região correspondente, a diagonal pode ser reconstruída como um menos a soma das transições para estados distintos. Transições ausentes são substituídas por zero. As distribuições estacionárias π_C são soluções únicas dos sistemas π_C P_C=π_C, π_C 1=1. As probabilidades de absorção H resolvem (I−P_TT)H=P_TC, agregando as transições para cada classe. O sistema transiente é invertível porque a probabilidade de permanecer em T converge a zero; o sistema estacionário normalizado é invertível pela unicidade da distribuição estacionária na classe irredutível. Os sistemas são resolvidos no corpo de funções racionais e seus resíduos são verificados simbolicamente. Seus denominadores são não nulos sobre a respectiva região, não necessariamente em sua fronteira. Logo, ganhos g_C=Σ_i π_C(i)r_i e massas a_C=μ(C)+μ_T H_C são funções racionais. Para cada θ fixo, a média temporal das recompensas converge quase certamente para o ganho da classe alcançada; as perdas são finitas em cada θ, mesmo que não uniformemente limitadas em Θ.

Critérios: `average_stage` calcula a esperança da média de φ(r_i); `limit` calcula E[φ(g_C)]; `limit_tail` calcula P(φ(g_C)>u), estritamente; `limit_excess` calcula E[(φ(g_C)−u)+]; `limit_cvar` calcula CVaR superior de massa α∈(0,1]. As funções φ incluem `stage` (escalar), `difference` (assinada, duas componentes), `spread` (máximo menos mínimo) e `max_regret` (excesso positivo da primeira componente sobre a menor referência). Para máximo, excesso e cauda, são enumeradas condições semialgébricas de seleção. Para CVaR, em cada ordem admissível dos ganhos, somam-se os átomos completos acima do corte e uma fração do átomo no corte. Não se substitui E[φ(G)] por φ(E[G]). As condições são verificadas sobre o domínio da peça; as peças podem se sobrepor em empates, onde seus valores coincidem.

## Teorema 3 — conjunto de valores e extremos

Para cada peça com valor N/D, a relação de valores é ∃θ (θ∈Θ_E ∧ condições ∧ D≠0 ∧ zD=N). Sua projeção sobre z é semialgébrica. A união finita das projeções contém exatamente todos os valores. Uma CAD da reta representa a união por pontos e intervalos, identificando mínimo, máximo, ínfimo/supremo não atingido e ilimitabilidade; todo extremo finito é algébrico sobre Q. O valor é representado por racional ou polinômio inteiro e índice de raiz real, não por aproximação decimal. Preimagens de extremos atingidos são fórmulas semialgébricas; se a descrição exceder os limites, `optimizer_regions` pode ser nulo sem invalidar os extremos. Não se supõe continuidade entre estratos. Em caso de interrupção da CAD, `unknown` não autoriza afirmar optimalidade.

## Teorema 4 — desconto infinito sem truncamento

Para 0≤β<1, (I−βP) é invertível pois o raio espectral de βP é β. O vetor de ocupações normalizadas é dᵀ=(1−β) μᵀ (I−βP)⁻¹. Calcula-se d pelo sistema transposto e o objetivo Σ_i d_i φ(r_i). É uma função racional por partes e admite a mesma eliminação exata. A rota descontada implementa somente a esperança da soma de perdas por etapa; não é CVaR estático da soma aleatória nem CVaR aninhado. β=0 é permitido. Não há erro de truncamento. A avaliação pontual usa exclusivamente frações e resolução de sistemas lineares da biblioteca padrão.

## Teorema 5 — síntese simultânea

Para domínios cartesianos não vazios W×Θ e J(w,θ) finito em cada ponto, o problema cooperativo é inf_w inf_θ J, o robusto é inf_w sup_θ J, e o informado é sup_θ inf_w J. Sempre Vcoop≤Vinf≤Vrob (ordem dos ínfimos e supremos), inclusive nos reais estendidos. As relações de limiar são:

- cooperação: ∃w∈W ∃θ∈Θ J(w,θ)≤z, ínfimo em z;
- robustez: ∃w∈W ∀θ∈Θ J(w,θ)≤z, ínfimo em z;
- informado: ∃θ∈Θ ∀w∈W J(w,θ)≥z, supremo em z.

Os quantificadores são aplicados a fórmulas polinomiais de comparação com os denominadores protegidos. O atingimento do limiar ótimo refere-se à otimização EXTERNA; não implica que o extremo interno seja realizado. Conjuntos vazios são tratados antes da síntese, sem verdade vacuamente satisfeita. A exclusão de polos não é disponibilizada nessa interface: ela poderia criar uma família de mecanismos dependente da política, alterando o jogo. O usuário precisa declarar domínios cartesianos já definidos. `rational_kernel_guarantee` elimina apenas as variáveis da natureza para um limiar racional e devolve a fórmula nas coordenadas da política. A classe de políticas é aquela parametrizada pelo usuário no kernel; a síntese não estabelece optimalidade geral sobre políticas de memória arbitrária ou adversários reativos. Um modelo FSC racional pode ser fornecido como cadeia aumentada explicitamente, mas não se implementou um novo compilador automático de FSC/SCM racionais.

## Controles e contraexemplos

1. P=[[1/(1+p),p/(1+p)],[1,0]], r=[0,1], μ=[1,0], 0≤p≤1. J=p/(1+2p), faixa [0,1/3]. Com β=1/2, Jβ=p/(2+3p), faixa [0,1/5]. Multiplicar numeradores e denominadores por −1 não altera os valores. Com p=1/2, os dois resultados fixos são 1/4 e 1/7.
2. P=[[p/p]], p∈[0,1]. `reject` detecta o polo; `exclude` certifica ganho 1 para recompensa 1 em (0,1]. Se Θ={0}, `exclude` dá domínio vazio. Recompensa p²/p no domínio excluído tem ínfimo 0 não atingido. Recompensa 1/p em p>0 tem ínfimo 0 não atingido e supremo +∞.
3. P com ambas as linhas [q²/(p²+q²),p²/(p²+q²)]. O ganho p²/(p²+q²) não admite extensão contínua na origem. Domínio (0,1)²: ínfimo 0 e supremo 1 não atingidos; quadrado fechado menos origem: ambos atingidos. Excluir o polo não elimina pontos dos eixos diferentes da origem.
4. P01=p²/(1+p), P10=p/(1+p), estado inicial 1. J(0)=1 e J(p)=p/(1+p) para p>0. O ínfimo zero não é atingido, apesar do domínio fechado e dos denominadores estritamente positivos.
5. Ganho p/(p+p²+1/8) em [0,1], representado por recompensa racional em cadeia de um estado. Derivada de sinal 1/8−p²; máximo 2−√2 em p=√2/4. O algoritmo descobre o polinômio z²−4z+2 e seleciona a menor raiz real sem candidato fornecido.
6. Duas classes absorventes com perdas 0 e 1 e massa p/(1+p) na segunda. Esperança máxima 1/2, CVaR superior de massa 1/2 máximo 1, cauda estrita em 1/2 máxima 1/2, excesso máximo 1/4. A cauda estrita em um átomo igual ao limiar não inclui o átomo.
7. J(w,θ)=(w+θ−2wθ)/(1+θ), ambos em [0,1]. O mecanismo θ=0 produz w, θ=1 produz (1−w)/2. Para qualquer w, a derivada em θ tem sinal 1−3w. Assim o supremo ocorre em um extremo, e o minimax é 1/3 em w=1/3. O cooperativo é zero e o informado é 1/3 em θ=1/2. A região robusta de nível 1/3 é exatamente {w=1/3}.
8. O jogo com perdas quadráticas divididas por 1+θ² foi explorado, mas o custo da CAD completa excedeu o orçamento de execução. O benchmark distribuído usa limite de projeção 8 e retorna `unknown`. Não é um resultado certificado de optimalidade.

## Implementação e reprodução

- `mobs/rational_kernel.py`: interfaces públicas e construtor `ratio`.
- `mobs/rational_kernel_contract.py`: compilação, guardas, suporte, sistemas de ganhos, funções de risco, CAD e reprodução de certificados.
- `mobs/rational_kernel_benchmark.py`: 30 controles sintéticos.
- `tests/test_rational_kernel.py`: 45 testes, incluindo adulteração de certificado, comparação pontual em malha racional e teste com Z3 bloqueado.
- `release/artifacts/reports/rational_kernel_reference.json`: referência isolada da extensão.
- `examples/rational_kernel.json`: exemplos CLI.

```bash
python -m pip install '.[cad,projection,algebraic]'
python -m mobs.verify release/artifacts/reports/rational_kernel_reference.json
python -m mobs run examples/rational_kernel.json --out resultado.json
python -m mobs.verify resultado.json
python -m unittest discover -s tests -p test_rational_kernel.py
sha256sum -c SHA256SUMS
```

Os trabalhos da extensão utilizam SymPy para aritmética algébrica e a CAD própria; não executam Z3. O verificador recompila o modelo e reproduz a cobertura, os sistemas racionais e a eliminação, não confia em uma simples alegação de ótimo. A rota é uma reprodução de algoritmo exato, não uma formalização em Lean ou uma prova de correção de todas as dependências. A versão anterior 1.6.52 foi preservada integralmente em código e referência, com seus relatórios finais de fonte e wheel recuperados. Os testes acumulados da versão anterior foram executados nela; não são apresentados como uma nova execução integral da regressão na 1.6.53.

Limites: 6 parâmetros, 12 estados, 6 componentes, até 256 estratos e 1024 peças, limites da CAD configuráveis. O crescimento algébrico pode impedir a resolução mesmo de instâncias pequenas. Não há solução universal eficiente. Recompensas racionais não uniformemente limitadas são permitidas; não se reivindica convergência uniforme de limites temporais. Os critérios são matemáticos/sintéticos e não constituem evidência empírica.

## Referência bibliográfica

*Parameter synthesis for Markov models: covering the parameter space*. Formal Methods in System Design. DOI: 10.1007/s10703-023-00442-X. https://link.springer.com/article/10.1007/S10703-023-00442-X

*Finding Provably Optimal Markov Chains*. https://pmc.ncbi.nlm.nih.gov/articles/PMC7979194/ . Consulte também a documentação matemática das versões 1.6.49, 1.6.51 e 1.6.52 incluída nesta distribuição.
