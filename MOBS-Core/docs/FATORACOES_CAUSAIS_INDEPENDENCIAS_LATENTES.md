# Fatorações causais com independências latentes

MOBS Core 1.6.42 — especificação matemática e computacional. O núcleo continua abstrato. A extensão aplica os perfis minimax a modelos causais estruturais discretos acíclicos com fatores exógenos independentes. Não reivindica prioridade de resultados clássicos de causalidade ou otimização polinomial.

## 1. Contrato estrutural e filtração

Sejam U_1,...,U_m fontes finitas independentes, cada uma com distribuição p_i no simplex Δ_{d_i}; algumas podem possuir lei fixa racional. Cada nó endógeno V_j de um DAG ordenado topologicamente possui função determinística f_j dos seus pais, que podem incluir fontes exógenas e nós endógenos anteriores (observados ou latentes). A distribuição de u é p(u)=∏_i p_i(u_i). A independência é uma hipótese estrutural, não conclusão de um teste sobre dados. Uma fonte pode ser pai de múltiplos nós, produzindo confundimento. Dependência entre nós latentes endógenos pode ser gerada por pais compartilhados ou por setas causais; somente as fontes primitivas são mutuamente independentes.

O contrato JSON `graph` contém `sources` (campos `name`, `size`, `law`, nula para lei desconhecida) e `nodes` (campos `name`, `size`, `parents`, `table`). Os alfabetos são inteiros 0,...,size-1. A tabela contém uma saída por tupla de pais, em ordem lexicográfica; a última dimensão varia mais rapidamente. `worlds` mapeia nomes de mundos para intervenções (dicionário nó→valor). A avaliação percorre o DAG em ordem topológica, substituindo a equação de todo nó interveniente pelo valor fornecido. Não se permite intervir nas fontes primitivas. Os mesmos u_i e as mesmas funções são utilizados em todos os mundos. A independência entre fontes não implica independência de mundos.

A função `response_node` constrói uma fonte cujos tipos representam todas as funções determinísticas possíveis de um nó. Por exemplo, para Y binário e X binário, os tipos são (0,0),(0,1),(1,0),(1,1). O helper gera uma tabela Y(X,U_Y) e permite que a lei de U_Y seja desconhecida. Uma distribuição arbitrária sobre esses tipos representa qualquer kernel condicional finito (escolher, por exemplo, as saídas potenciais independentemente segundo as linhas desejadas), além de dependências contrafactuais não identificadas por essas linhas. O mesmo tipo U_Y é reutilizado em intervenções distintas. Fontes independentes de resposta por nó representam a classe markoviana de DAGs com erros independentes; fontes compartilhadas e nós latentes explícitos representam classes adicionais de confundimento. O catálogo de cardinalidades e funções continua explicitamente fornecido pelo usuário. Não se infere automaticamente um DAG, uma cardinalidade latente mínima ou todas as representações equivalentes. Um DAG temporal finito pode ser desenrolado com fontes novas ou reutilizadas; não se resolve aqui otimização irrestrita de grafos causais infinitos.

## 2. Teorema de compilação multilinear

Para um evento E envolvendo quaisquer mundos, escreva I_E(u)=1 se a avaliação determinística conjunta satisfaz E. A mesma realização u determina todos os nós de todos os mundos por indução topológica. Logo

P_p(E)=Σ_u I_E(u) ∏_i p_i(u_i).

Para qualquer escore c(u) (combinação linear de indicadores, inclusive perdas assinadas), J(p)=Σ_u c(u)∏_i p_i(u_i). Isso é multilinear nos blocos p_i, ou seja, afim em cada bloco quando os outros são fixos. A demonstração é a lei da esperança total sobre u. Os indicadores não dependem de p. A função `event_score` representa uma conjunção de igualdades de variáveis como escore. O formato geral é `{'constant': c0, 'terms': [{'weight': w, 'event': {'world': {'node': value}}}, ...]}`. Um evento vazio é verdadeiro. Observações factuais, intervenções e eventos contrafactuais são combináveis. O módulo valida eventos e tabelas, calcula cada resultado potencial e recompõe probabilidades racionalmente.

## 3. Independências condicionais e d-separação

Para eventos A,B,C, a condição de independência dos indicadores dado o estrato C de massa positiva é

P(A∩B∩C)P(C) − P(A∩C)P(B∩C)=0.

O resíduo é polinomial, de grau no máximo dois por bloco de fonte. A condição é vacuamente satisfeita se P(C)=0; para exigir positividade, acrescente uma restrição linear P(C)≥ε>0. Para independência de vetores finitos X ⟂ Y | Z, enumere todas as atribuições (x,y,z), usando os respectivos eventos. `independence_constraints` gera esses resíduos (até 32 células). A auditoria permite também intervalos para os resíduos, mas esses valores são discrepâncias **não normalizadas** pela massa de C; não equivalem a diferenças de probabilidades condicionais nem a informação mútua. Todos os momentos lineares e resíduos polinomiais podem ser reunidos em um mesmo catálogo de restrições.

A verificação gráfica `causal_factor_separation` constrói o DAG expandido, com cópia dos nós endógenos em cada mundo e as fontes primitivas compartilhadas. Remove as setas incidentes de entrada dos nós intervenientes. Para testar d-separação de A e B dado C, toma o subgrafo ancestral de A∪B∪C, moraliza (conecta pais de um mesmo filho e elimina orientação), remove C e procura caminho entre A e B. O critério clássico de d-separação é equivalente à separação neste grafo. A lei fatorada Markoviana em relação ao DAG (kernels determinísticos inclusive) satisfaz as independências implicadas por d-separação. Um caminho aberto **não** demonstra dependência estatística: parâmetros degenerados, cancelamentos e restrições adicionais podem produzir independência. A resposta `d_separated=false` apenas nega a garantia gráfica. As referências de consulta são pares `[world,node]`; as fontes com mesmo nome são uma só variável, mesmo se referidas em mundos distintos.

Controle: X,Y são bits independentes e justos, Z=X XOR Y. Sem condicionar, X e Y são independentes. Condicionado a Z=0, X=Y e cada valor conjunto permitido tem probabilidade 1/2. O resíduo não normalizado de uma célula é 1/16 em módulo. O grafo confirma a abertura do colisor ao condicionar Z. Outro controle utiliza a mesma fonte para X e Y; uma intervenção em X remove a seta dessa fonte para X, ao passo que a fonte permanece compartilhada pelos demais contrafactuais.

## 4. Auditoria e perfis de obstrução

Cada restrição é `{'score': score, 'target': [l,u]}` ou `{'independence': {'left': A, 'right': B, 'given': C}, 'target': [l,u]}`; um alvo escalar é igualdade. Seja m_j(p) o momento ou resíduo e I_j=[l_j,u_j]. A auditoria define

S(J)=min_{p∈D} max_{j∈J} dist(m_j(p),I_j), D=∏_i Δ_{d_i} (leis fixas como singletons).

D é compacto, os momentos são contínuos, e o mínimo existe. A compatibilidade equivale a S(J)=0. Para k≥1, O_k=max_{1≤|J|≤k} S(J). O perfil é não decrescente por inclusão; o excesso coletivo O_n−O_2 é não negativo. Se os subproblemas têm intervalos [L_J,U_J], tomar máximos produz cotas para cada nível e [max(0,L_n−U_2),U_n−L_2] para o excesso. O módulo verifica todas as subfamílias (até seis restrições). A cardinalidade refere-se a restrições, não a número de nós. Não se aplica automaticamente a lei binomial do problema escalar original: o domínio é não convexo na distribuição conjunta.

**Controle de obstrução coletiva de ordem três.** X∼Bernoulli(p), Y∼Bernoulli(q) independentes. Exigir p=q=1/2 e pq=0. Cada par é realizável (p=q=1/2; p=1/2,q=0; q=1/2,p=0). As três condições não são. Para tolerância δ≤1/2, p,q≥1/2−δ e pq≤δ; logo (1/2−δ)^2≤δ, com igualdade atingível por p=q=1/2−δ. A obstrução exata é δ*=1−√3/2≈0,1339746. A subdivisão racional, sem usar a fórmula analítica, certifica [1/8,9/64]. O perfil [0,0,[1/8,9/64]] prova uma obstrução invisível em todos os pares. A relaxação de lei conjunta arbitrária admite X=1−Y com marginais justas e pq (probabilidade conjunta de sucesso no modelo relaxado) substituído por zero, portanto risco zero. Com leis justas fixadas, a obstrução fatorada para o alvo conjunto zero é exatamente 1/4.

## 5. Teorema de cobertura por produto de simplexes

Cada fator desconhecido inicialmente é seu simplex com vértices unitários. Seja C=∏_i conv(V_i) uma célula produto. Se p_i=Σ_a λ_{ia} v_{ia}, então

J(p)=Σ_{a_1,...,a_m} (∏_i λ_{ia_i}) J(v_{1a_1},...,v_{ma_m}).

Logo qualquer momento linear na lei conjunta é delimitado pelo mínimo e máximo de seus valores nos vértices produto. A identidade vale para todos os momentos simultaneamente. A faixa de um resíduo de independência é limitada pela aritmética intervalar não negativa de suas quatro probabilidades: para r=ab−cd, r∈[a_lo b_lo−c_hi d_hi, a_hi b_hi−c_lo d_lo]. Estes limites podem ser frouxos, mas são rigorosos.

Se uma restrição dura não intersecta sua faixa, a célula é inviável. Para auditoria, uma faixa [L_j,U_j] fornece lower bound max(0,l_j−U_j,L_j−u_j); o máximo sobre j dá cota inferior da célula. Pontos racionais fornecem cotas superiores por avaliação direta. Para otimização com restrições duras, apenas testemunhas exatamente factíveis são usadas como limites internos. Uma célula não eliminada não é considerada factível. Sem testemunha, o relatório mantém status `undetermined` e limites internos `null`. Com toda cobertura eliminada, o status é `infeasible` certificado.

O algoritmo divide a aresta de maior comprimento euclidiano quadrado entre todos os simplexes por seu ponto médio, substituindo um extremo em cada filho. A união dos dois filhos é o simplex original (e os demais fatores não mudam). Um certificado registra os caminhos binários de todos os nós subdivididos. O verificador reconstrói a cobertura desde a raiz, rejeita caminhos não alcançáveis, recalcula todas as faixas e confere as testemunhas. Não aceita uma lista incompleta de caixas como cobertura. O solucionador pode parar de subdividir uma região quando seus limites não podem melhorar testemunhas já obtidas.

**Convergência dos limites externos.** Em uma célula com comprimento máximo D, os novos segmentos incidentes ao ponto médio têm comprimento quadrado no máximo 3D²/4 (identidade do paralelogramo), e as duas metades da aresta têm D²/4. Após no máximo a soma das quantidades de arestas dos fatores subdividirem-se ao longo de um ramo, nenhum segmento maior que sqrt(3/4)D permanece. Assim os diâmetros tendem uniformemente a zero com profundidade, na cobertura teórica sem limites. Pela continuidade uniforme dos momentos e objetivos, as faixas convergem pontualmente e uniformemente; toda célula sobrevivente de uma subsequência convergente aproxima um ponto que satisfaz as restrições duras. Se a região factível for vazia, a compacidade e a continuidade garantem eliminação total em profundidade suficiente. Na auditoria, os centros tornam-se densos, garantindo convergência das cotas interna e externa. Em otimização com igualdades duras, pontos racionais amostrados podem jamais satisfazer as igualdades (inclusive quando não há pontos racionais factíveis); **não** se promete convergência dos limites internos, nem decisão geral de factibilidade. O usuário pode fornecer testemunhas racionais adicionais, verificadas exatamente. O limite prático de profundidade não implica precisão pré-fixada.

## 6. Objetivos de risco e evidência

- `mean`: esperança do escore. Sem restrições adicionais, os extremos são atingidos nos vértices produto, por multilinearidade. Com restrições, pontos internos podem ser essenciais.
- `conditional`: E[c|E]=N(p)/D(p), D=P(E)≥ε>0 explicitamente imposto como restrição dura, N=E[c 1_E]. Nos vértices produto com D=0 também N=0. A razão de um ponto da célula é uma média ponderada das razões nos vértices de denominador positivo, com pesos proporcionais a λD. Logo as razões extremas dos vértices positivos limitam o objetivo, mesmo se o escore tiver sinal. A condição ε garante continuidade sobre o conjunto factível e evita estimandos indefinidos. O módulo condiciona a distribuição comum dos latentes sobre a evidência factual e avalia eventos no mundo contrafactual; não reamostra fontes entre mundos.
- `cvar`: massa superior α∈(0,1], ρ_α(c)=min_η{η+E[(c−η)_+]/α}. Basta enumerar η no suporte finito do escore. Cada expressão para η fixado é multilinear. Sendo o mínimo de funções lineares da lei, CVaR é côncavo na lei. Portanto, em uma célula, min_{vértices}ρ fornece cota inferior e min_η max_{vértices}(η+E[(c−η)_+]/α) fornece cota superior. O máximo em geral não ocorre em vértices produto. As testemunhas são avaliadas pelo CVaR da lei fatorada real, não pela média de CVaRs. Não se implementa aqui CVaR condicional aninhado em DAGs infinitos.

## 7. Reduções lineares e relaxações convexas

`causal_factor_relaxation` substitui a distribuição fatorada por uma lei conjunta arbitrária sobre os tipos u. Mantém as leis marginais fixas de fontes e as restrições lineares de momentos. Minimiza uma variável de folga comum; a escala garante que a folga normalizada permaneça em [0,1]. Toda lei fatorada é admissível na relaxação; portanto uma cota inferior positiva implica incompatibilidade na classe fatorada. O inverso não é verdadeiro. O módulo não admite resíduos de independência polinomiais nessa interface linear.

`causal_factor_linear` representa as leis dos vértices produto, inclusive as distribuições fixas, por colunas, e permite uma mistura arbitrária entre essas colunas. Com um único fator desconhecido (ou nenhum), a classe original é convexa na lei, então a redução é exata para qualquer conjunto de restrições lineares. Sem restrições, extremos de esperança também são exatos pela multilinearidade. Para vários fatores livres e restrições, a mistura pode correlacioná-los e a redução é somente externa. O relatório `factor_exact` distingue as classes. O campo `relaxation_exact` indica fechamento do LP, não do problema fatorado. Para LPs de viabilidade dura que não fornecem testemunha primal, a interface rejeita a proposta; a auditoria com folga é a alternativa para diagnosticar contradições. Propostas SciPy são verificadas por viabilidade primal e dual racional, com o resíduo dual delimitado sobre a caixa [0,1].

Controle de resposta binária: X aleatorizado justo, independente dos potenciais Y(0),Y(1), com P(Y=1|X=0)=1/4 e P(Y=1|X=1)=3/4. Os momentos observacionais P(X=0,Y=1)=1/8, P(X=1,Y=1)=3/8 definem uma região linear da distribuição dos quatro tipos de resposta. Segue E[Y(1)−Y(0)]=1/2, mas P(Y(1)=1,Y(0)=0)∈[1/2,3/4] e P(Y(1)=0,Y(0)=1)∈[0,1/4]. Os três intervalos fecham por LP racional. Não se pressupõe monotonicidade individual. A identificação da média não identifica a distribuição de efeitos individuais.

## 8. Jogo minimax com fatoração latente

Sejam d decisões, com escores c_d(u), e w distribuição privada sobre decisões. A natureza escolhe um vetor de leis independentes p∈F antes de observar a decisão sorteada. V=min_w sup_{p∈F} Σ_d w_d E_p c_d. Para testemunhas factíveis p^j e prior λ, a cota inferior é min_d Σ_j λ_j E_{p^j}c_d. O prior é apenas uma certificação (mistura de valores adversariais), não afirma que a mistura de leis preserve independência. Para w candidato, a cota superior é o maior envelope nos vértices de todas as células não eliminadas. A matriz de escores tem expectativa multilinear para w fixo. O solver usa LPs para propor w e λ e o verificador reconstrói as duas cotas. O domínio não convexo não autoriza tratar um prior sobre parâmetros como um único mecanismo estrutural independente. Sem restrições duras, a classe de vértices produto fornece o valor exato do jogo linear (a natureza pode escolher um vértice). Com restrições, o resultado pode ser intervalar. Sem testemunha factível, esta interface rejeita a síntese e remete à auditoria/otimização. O caso de escores p e 1−p fecha em 1/2; com escores p e q, restrição pq=1/4, o programa certifica [5/8,21/32], e o valor analítico é 5/8: simetria permite w=(1/2,1/2), p+q≤5/4 na hipérbole admissível, e os extremos (1,1/4),(1/4,1) são testemunhas.

## 9. Limites e interpretação científica

Até oito fontes, oito valores por fonte, 1024 atribuições latentes, 16 nós endógenos e 16 mundos; até 4096 entradas por tabela; 32 restrições (6 no perfil), 128 termos por escore, 64 valores de suporte CVaR, 32 decisões, 256 testemunhas e profundidade até 11 (2047 subdivisões), limite adicional de 12 milhões de atribuições avaliadas por problema. `response_node` rejeita mais de oito tipos, não trunca respostas. O custo cresce exponencialmente. A classe finita é expressiva para DAGs com latentes explicitados, mas não há algoritmo universal eficiente para cardinalidades desconhecidas, mecanismos contínuos, grafos cíclicos, identificação causal a partir de dados incompletos sem hipóteses, inflação de ordem arbitrária ou síntese irrestrita de políticas em SCMs infinitos. Não se confunde um intervalo computacional certificado com intervalo de confiança estatístico: os momentos são dados exatos ou intervalos determinísticos fornecidos. Não há garantia de validade empírica das hipóteses, formalização Lean ou revisão externa. A verificação compartilha a compilação de modelos com o solucionador, usa apenas a biblioteca padrão e refaz os limites racionais.

## 10. Reprodução

```python
from mobs.causal_factor import causal_factor_profile, causal_factor_relaxation
from mobs.causal_factor_benchmark import independent, incompatible, W
from mobs.verify import verify_job
print(verify_job(causal_factor_profile(independent(), W, incompatible(), depth=10))['levels'])
# [[0,0], [0,0], [1/8,9/64]]
print(verify_job(causal_factor_relaxation(independent(), W, incompatible()))['bounds'])
# [0,0]
```

```sh
python -m mobs run examples/causal_factor.json --out resultado.json
python -S -m mobs.verify resultado.json
python -m unittest discover -s tests -p test_causal_factor.py -v
python -S -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

28 trabalhos, 47 registros novos (38 classificados como exatos, incluindo resultados gráficos e relaxações auditadas), 54 testes específicos. Os registros não representam experimentos científicos independentes. As versões anteriores permanecem no pacote.

## Referências

- Pearl, J. *Causality: Models, Reasoning, and Inference*. 2nd ed. Cambridge University Press, 2009.
- Lauritzen, S. L. *Graphical Models*. Oxford University Press, 1996.
- Balke, A.; Pearl, J. Bounds on Treatment Effects From Studies With Imperfect Compliance. JASA 92, 1171–1176, 1997.
- Duarte, G.; Finkelstein, N.; Knox, D.; Mummolo, J.; Shpitser, I. An Automated Approach to Causal Inference in Discrete Settings. JASA 119, 1778–1793, 2024. https://doi.org/10.1080/01621459.2023.2216909
- Wolfe, E.; Spekkens, R. W.; Fritz, T. The Inflation Technique for Causal Inference with Latent Variables. Journal of Causal Inference 7(2), 2019. https://arxiv.org/abs/1609.00672
- Finkelstein, N.; Shpitser, I. Deriving Bounds and Inequality Constraints Using Logical Relations Among Counterfactuals. UAI, 2020. https://pmc.ncbi.nlm.nih.gov/articles/PMC7720862/
- Rockafellar, R. T.; Uryasev, S. Optimization of Conditional Value-at-Risk. Journal of Risk, 2000.

A literatura já desenvolve programação polinomial causal e testes de compatibilidade por inflação. O MOBS integra esses problemas ao seu contrato de perfis de obstrução, com uma implementação própria de cobertura de simplexes; não implementa a técnica de inflação nem afirma superioridade geral sobre os solucionadores publicados.
