# Perfis vetoriais e robustos esparsos e largura de árvore

MOBS Core 1.6.18 — extensão abstrata, independente de domínio. Os resultados teóricos abaixo são condicionais às hipóteses declaradas. Os métodos de Helly, eliminação linear, decomposição arbórea e busca paramétrica são clássicos; não se alega prioridade bibliográfica. Os testes são controles sintéticos, não uma validação empírica externa.

## 1. Problema e convenções

Seja \(I\in\mathbb Q^{n\times m}\) a matriz estocástica de distribuições iniciais sobre o mesmo espaço oculto. Um cenário é um índice de linha de \(I\). O estado físico, as transições, os alvos, a perda, as regras de observação e a classe de políticas são comuns. A restrição de uma subfamília nunca remove estados físicos ou resultados observacionais. A ambiguidade \(\mathcal U\) é comum. As políticas têm recordação perfeita e podem aleatorizar; em horizonte infinito consideramos a classe abstrata de políticas do contrato robusto descontado. A perda e os custos são não negativos e limitados (por etapa, no caso descontado). O orçamento por trajetória restringe estruturalmente a classe comum de políticas. Orçamentos esperados \(B_i\ge0\), quando presentes, são restrições adicionais por cenário.

Defina \(R_i(\pi)=\sup_{M\in\mathcal U}R_i(\pi,M)\) e analogamente \(C_i(\pi)\). Na ambiguidade retangular, o supremo é sobre estratégias adversariais condicionais admissíveis. O valor \(V(J)\) é o ínfimo do máximo dos riscos robustos nas políticas comuns que satisfazem os orçamentos de todos os índices de \(J\), com \(+\infty\) se não há política factível. O perfil \(A_k=\max_{1\le|J|\le k}V(J)\) é crescente. Um nível é exato quando os limites racionais coincidem; a igualdade simbólica de valores algébricos em subproblemas L2 é mantida nos certificados internos. A saída esparsa utiliza os intervalos racionais desses subproblemas.

## 2. Saturação por dimensão efetiva de respostas

**Lema (Helly para cenários agrupados).** Suponha que, para cada política, seja possível representar seu vetor de respostas em um espaço de dimensão efetiva \(d\) e que o conjunto de respostas atingíveis, ou seu fecho superior relevante para a viabilidade, seja convexo. Para um limiar de risco \(v\ge0\), cada cenário determina um conjunto convexo de respostas que satisfaz suas desigualdades de risco e custo. Suponha que esses conjuntos, sem a exigência de pertencer ao conjunto atingível, tenham interseção não vazia. Então \(A_{\min(d,n)}=A_n\) se \(d\ge1\).

**Prova.** Se \(v<V([n])\), a interseção do conjunto atingível (ou superior equivalente) com todos os conjuntos de cenário é vazia. Helly fornece uma subcoleção de no máximo \(d+1\) conjuntos de interseção vazia. Como a interseção dos conjuntos de cenário sem o conjunto atingível é não vazia, a subcoleção contém o conjunto atingível e no máximo \(d\) cenários. Logo existe \(J\) com \(|J|\le d\) e \(V(J)\ge v\). Tomando \(v\uparrow V([n])\) (ou \(v\to\infty\) na inviabilidade), resulta o enunciado por monotonicidade e finitude das subfamílias. Se o valor global é zero, segue da não negatividade. Não é necessário supor que o ínfimo seja atingido. Caso a classe estrutural de políticas seja vazia, toda subfamília não vazia é inviável e a ordem é um. □

Seja \(r=\operatorname{rank}(I)\). Trabalhamos com os funcionais definidos no span das linhas de \(I\); cada bloco de respostas tem dimensão no máximo \(r\). Os conjuntos de cenário são dados por desigualdades lineares (possivelmente infinitas) nesse espaço. A origem satisfaz todos os limiares não negativos. Seguem os casos implementados:

1. **Kernel conhecido ou catálogo persistente finito de tamanho \(m_0\).** Para um modelo fixo, o risco inicial é \(I_i v_M(\pi)\). A resposta de uma mistura privada de políticas é a mistura dos vetores de respostas em todos os modelos. As desigualdades são \(I_i v_M\le v\) para todo modelo do catálogo; dimensão \(d\le m_0r\). Com custo esperado, use também \(I_i c_M\le B_i\), dimensão \(d\le2m_0r\). Isso também vale em horizonte infinito descontado com perdas limitadas.
2. **Retangularidade por linhas.** Na semântica do Core, a natureza pode observar o estado oculto e a ação e suas escolhas condicionais independem entre linhas. Para cada política, existe um vetor de supremos por estado inicial que representa simultaneamente os riscos robustos \(I_i v^*(\pi)\); analogamente para os custos. Em horizonte finito isto decorre da recursão adversarial por linhas; em horizonte infinito a natureza pode condicionar sua estratégia ao estado inicial e obter aproximações arbitrárias dos supremos, separadamente para cada estado. O fecho superior (conjunto de majorantes atingíveis) é convexo: a mistura de políticas tem supremo não superior à mistura dos respectivos supremos. Se o modelo permite conhecer a moeda sorteada, a desigualdade também permanece válida. Os limiares são equivalentes à existência de um majorante que os satisfaça, pois \(I_i\ge0\). A dimensão é \(r\) sem custo esperado, \(2r\) com custo. Inclui TV, Wasserstein e ambas orientações KL retangulares. Não se aplica essa redução a uma classe não retangular só por estar contida numa caixa paramétrica.
3. **Persistente afim uniparamétrico, horizonte finito H.** A resposta de uma política fixa é um polinômio de grau até H para cada estado inicial. A mistura de políticas mistura seus coeficientes. As desigualdades são \(I_i\sum_j \theta^j v_j\le v\) para todos os parâmetros admissíveis, portanto \(d\le(H+1)r\). Com custo, duplica-se a dimensão.
4. **Persistente polinomial multidimensional.** Cada kernel possui grau por coordenada \(b_j\) (inclui pesos polinomiais assinados certificados). Os coeficientes da resposta até H transições estão em uma base de no máximo \(\prod_j(1+Hb_j)\) monômios. O mesmo argumento fornece \(d\le r\prod_j(1+Hb_j)\), dobrado para risco e custo. Restrições semialgébricas do parâmetro alteram as desigualdades, não a validade da representação. A cota não supõe que o máximo esteja em um vértice.

Em segmento persistente infinito a resposta pode ser racional e não ter uma representação linear de dimensão uniforme conhecida para todas as políticas. Não se aplica a cota polinomial finita; permanecem as reduções de convexidade, testemunhas e monotonicidade. Para classes robustas com diferente estrutura informacional da natureza, a linearidade simultânea por estado inicial deve ser demonstrada antes de aplicar a cota retangular.

## 3. Redução por envoltório convexo e compressão de testemunhas

**Lema de representatividade global.** Se \(I_i=\sum_{j\in S}\alpha_{ij} I_j\), com \(\alpha\) no simplex, então para qualquer política \(R_i\le\sum_j\alpha_{ij}R_j\) pela linearidade em I sob cada modelo e subaditividade do supremo. O mesmo vale para C. Se há orçamento, imponha também \(B_i=\sum_j\alpha_{ij}B_j\). Toda política factível para S satisfaz as restrições dos cenários representados e tem risco máximo nos representados no máximo igual ao máximo em S. Portanto \(V(S)=V([n])\). Uma desigualdade na direção \(B_i\ge\sum_j\alpha_{ij}B_j\) também seria suficiente, mas a implementação usa a igualdade. O solver propõe eliminação gulosa com LP e aceita apenas identidades racionais; não precisa encontrar o menor conjunto de representantes. O verificador reconstitui todos os momentos. Não se elimina um cenário intermediário das ordens menores: por exemplo, um cenário que é mistura uniforme de dois estados indistinguíveis pode ter risco individual positivo embora os estados puros isolados tenham risco zero.

**Lema de compressão.** Um mestre finito validado fornece pesos de risco \(\lambda_{M,i}\) e de custo \(\mu_{M,i}\) para cada modelo testemunha M. Seu valor de Bayes bruto depende de \(\sum_i\lambda_{M,i}I_i\) e \(\sum_i\mu_{M,i}I_i\); a parte líquida subtrai \(\sum_{M,i}\mu_{M,i}B_i\). Comprimir separadamente as duas medidas em cada modelo preservando seus momentos (em I e em [I B], respectivamente) conserva o valor dual e a normalização das massas, porque cada linha de I soma um. Quando não há orçamento esperado explícito, o mestre usa uma constante estrutural comum e a preservação da massa de \(\mu\) preserva também o offset. A eliminação por dependência linear reduz os suportes ao posto das respectivas matrizes. O verificador reconstrói a compressão com frações, não depende de um vetor dual numérico comprimido fornecido pelo usuário. Na união S dos suportes comprimidos, o valor inferior do mestre original continua válido, pois os mesmos modelos testemunhas são admissíveis na restrição; uma testemunha de fase I continua demonstrando inviabilidade. Se a cota inferior preservada coincide com o limite superior global, \(A_{|S|}=A_n\). O mesmo raciocínio vale para o prior do limite inferior descontado robusto (o avaliador depende das massas iniciais por modelo). A rotina não transfere automaticamente os priors das malhas de perdas suaves/L2: seus certificados contínuos continuam válidos, mas a transferência esparsa usa as leis já verificadas e a redução geométrica.

A ordem de saturação utilizada é o mínimo das cotas aplicáveis: dimensão de respostas, quantidade de representantes convexos e suporte de um certificado global fechado (ou de inviabilidade).

## 4. Algoritmo esparso e certificados

1. Resolva o problema robusto global com `profile=False`, ou receba um trabalho global já certificado. Para vetor conhecido use `conditional_robust` com um modelo fixo.
2. Valide o trabalho completo; reconstrua o posto, as combinações convexas, a ordem estrutural e o suporte comprimido quando disponível.
3. Obtenha cotas inferiores das leis cardinais multiplicativas já demonstradas (sem orçamento adicional), do suporte global e dos subproblemas resolvidos.
4. Para cada ordem abaixo da saturação, enumere as combinações em streaming. Uma política global factível com cotas robustas individuais U_i fornece \(V(J)\le\max_{i\in J}U_i\). Se a cota não supera a inferior já conhecida, dispense a resolução. Se o limite de chamadas/candidatos for atingido, preserve a cota global superior para os candidatos não resolvidos (ou None quando não demonstrada).
5. Acima da saturação, use o intervalo global, reforçado por monotonicidade. Propague cotas superiores de ordens maiores para menores. Registre ordens críticas/inviabilidade como intervalos quando necessário.

O verificador não confia na marcação de poda do solver: enumera somente as ordens declaradas examinadas, verifica cada restrição contra o modelo global completo e recompõe limites para os candidatos ausentes. Um candidato ausente não é implicitamente exato. Para perda suave e L2 sem cota individual exposta pelo verificador, usa-se somente a cota superior global comum. As desigualdades para todos os níveis usam a definição de cardinalidade no máximo k; maximizar sobre conjuntos de tamanho exatamente k é equivalente por monotonicidade.

Se s é a cota de saturação, são necessárias no máximo \(1+\sum_{j=1}^{s-1}\binom nj\) chamadas a um oráculo robusto. Para s fixo, \(O(n^{s-1})\); para \(s=o(n)\), o limite entrópico fornece \(2^{o(n)}\). A quantidade de operações dentro de cada oráculo deve ser contabilizada separadamente. A redução não promete um algoritmo subexponencial irrestrito, nem lista explicitamente os 2^n-1 valores individuais.

## 5. Densidade hipergáfica e decomposição arbórea

Considere H=(V,E) com pesos \(c_T\ge0\), \(w_i>0\) e \(D_k=\max_{1\le|J|\le k}c(J)/w(J)\), com \(c(J)=\sum_{T\subseteq J}c_T\), \(w(J)=\sum_{i\in J}w_i\).

Uma decomposição arbórea é uma árvore de bolsas \(B_a\subseteq V\) que cobre todos os vértices, contém cada hiperaresta em pelo menos uma bolsa e tem a propriedade de interseção corrente (as bolsas de cada vértice formam subárvore conexa). Trata-se de uma decomposição do grafo primal: cada hiperaresta induz um clique. A largura é \(t=\max_a|B_a|-1\). O contrato verifica todas essas condições. Min-fill produz uma decomposição candidata quando nenhuma é fornecida, e sua largura é apenas uma cota superior à largura de árvore ótima. Não é um algoritmo de reconhecimento de largura ótima.

Enraíze a árvore. Atribua a cada vértice sua bolsa proprietária (a bolsa mais próxima da raiz que o contém), e a cada hiperaresta uma bolsa hospedeira que a contenha. Os fatores locais para um limiar racional z são

\[
\phi_a(S)=\sum_{T:\operatorname{host}(T)=a,T\subseteq S}c_T-z\sum_{i:\operatorname{owner}(i)=a,i\in S}w_i.
\]

Para cada bolsa a, cada seleção do separador com seu pai e cada cardinalidade j de vértices proprietários selecionados na subárvore, armazene o maior valor de \(c-z w\) e uma testemunha. Para uma máscara \(S\subseteq B_a\), some o fator local às mensagens de cada filho compatíveis com a interseção \(S\cap B_{filho}\), combinando contagens por convolução máximo-mais. Depois maximize sobre máscaras com a mesma seleção de separador. Na raiz o separador é vazio; a mensagem fornece os máximos por cardinalidade exata. A cardinalidade zero é permitida nas mensagens, mas excluída no resultado de densidade.

**Prova.** A interseção corrente implica que variáveis comuns a subárvores distintas ocorrem na bolsa que as separa. A compatibilidade de máscaras é necessária e suficiente para colar atribuições. Cada vértice e cada hiperaresta são contados exatamente uma vez pelas regras de propriedade e hospedagem. Para uma folha, a tabela é exata por enumeração local. Supondo exatas as tabelas dos filhos, a convolução explora todas as distribuições possíveis da cardinalidade residual e todas as escolhas compatíveis. Por indução na árvore, a tabela da raiz é exata. A máscara global testemunha atinge o valor computado. □

## 6. Pesos uniformes e heterogêneos

Com pesos uniformes w, uma execução em z=0 fornece \(M_j=\max_{|S|=j}c(S)\) para cada j. Então \(D_k=\max_{1\le j\le k}M_j/(jw)\). O verificador confere a densidade da testemunha e a cota superior usando a tabela da raiz.

Com pesos heterogêneos, a razão impede a simples ordenação por ganho. A equivalência

\[
D_k\ge z\iff \max_{1\le|S|\le k}(c(S)-zw(S))\ge0
\]

permite busca paramétrica. Multiplique pesos de aresta por a e de vértice por b, seus respectivos mínimos múltiplos comuns de denominadores. Obtenha inteiros C_T e W_i; a razão original é \((b/a)\sum C_T/\sum W_i\). Valores distintos têm distância pelo menos \((b/a)/(\sum W_i)^2\). Inicie com intervalo inferior de testemunha factível e superior estrito maior que \((b/a)\sum C_T\). A bisseção mantém uma testemunha para o limite inferior; após reduzir a largura abaixo da separação, o melhor valor da testemunha coincide com o ótimo. O verificador não repete a bisseção: verifica diretamente para cada z declarado que nenhuma atribuição não vazia de cardinalidade até k possui escore positivo e que a testemunha atinge z. Usa frações exatas.

Se b0 é o número de bolsas, a DP custa \(O(2^{t+1}(b_0 n^2 + |E|(t+1)))\) operações aritméticas (cota conservadora; a avaliação local de fatores e máscaras também é contabilizada), com espaço polinomial em n e b0 vezes \(2^{t+1}\) estados, incluindo bitsets de testemunhas. Para pesos uniformes uma execução; para pesos heterogêneos no máximo O(n L) execuções, onde L é o comprimento binário relevante da escala inteira e da separação. A complexidade em bits também depende do tamanho dos racionais. Para decomposição fornecida, o algoritmo é FPT na largura e subexponencial em n se t=o(n) e os demais fatores são polinomiais. A heurística min-fill pode obter largura maior que a ótima e falhar no limite. Em grafos arbitrários, a condição \(D_k=(k-1)/2\) para pesos unitários equivale à existência de um clique de k vértices, portanto não se alega eficiência universal.

## 7. Realização vetorial implícita exata

Para hipergrafo (r+1)-uniforme, use a construção da versão 1.2 (`ITERACAO_2.md`): índices i distintos, \(u_i=(1,i,\ldots,i^{r-1})\), \(g_i=(i^r,0,\ldots,0)\), perda \(|u_i\cdot(a-g_i)|\). Para cada hiperaresta T, \(b_i^T=1/\prod_{j\in T\setminus\{i\}}(i-j)\) satisfaz \(\sum b_i^Tu_i=0\), \(\sum b_i^Ti^r=1\). Defina \(B=\max(1,\max_i\sum_{T\ni i}c_T|b_i^T|)\), \(K_{iT}=c_T|b_i^T|/B\), \(s_i=w_i/B\); complete cada linha com saída privada. Pela interpolação, a contribuição ótima de Bayes de T é \(c_T\min_{i\in T}(p_i/w_i)\). Para uma aresta incompleta essa contribuição é zero. Pela integração em camadas dos níveis de \(p_i/w_i\), a soma é média ponderada de densidades de subconjuntos do suporte. Um prior proporcional aos w_i em um subconjunto ótimo atinge sua densidade. Logo \(A_k=D_k\) exatamente. A API `treewidth_vector_profile` verifica as hipóteses da realização uniforme e aplica a DP; não precisa materializar K. `realization(job)` fornece K, g, s e facetas quando desejado. A realização é para perdas poliédricas específicas, não para uma norma comum arbitrária nem para hipergrafos de tamanhos mistos. A densidade genérica admite tamanhos mistos.

## 8. Transferência direta de testemunhas robustas

As versões 1.6.13 e 1.6.17 certificam empacotamentos \(W_T\ge0\) e um prior agrupado \(\lambda_i\), com offsets de orçamento \(b_i\ge0\). Para todo S do suporte da fonte,

\[
\lambda(S)V(S)\ge\sum_{T\subseteq S}W_T-\sum_{i\in S}b_i
\]

quando \(\lambda(S)>0\); a inviabilidade é tratada em separado pela fonte. A nova API aceita um trabalho `robust_cardinal_law` ou `optimal_witness_coupling` validado. Neste último caso utiliza o empacotamento de uniões primal de uma ordem indicada (por padrão a última). Reconstrói exatamente os pesos, o índice de cenário original e a massa a partir do certificado anterior; não aceita pesos arbitrários como certificado de risco. Restringe-se a vértices com prior positivo, descartando as arestas que os ultrapassem; isso só enfraquece a cota. Para acomodar offsets sem pesos de aresta negativos, defina

\[
a=\max_{i:\lambda_i>0} b_i/\lambda_i.
\]

Acrescente ao hipergrafo uma aresta singleton de peso \(a\lambda_i-b_i\ge0\) para cada vértice (agregando arestas existentes). A densidade com pesos de vértice \(\lambda_i\), menos a, equivale exatamente à cota líquida do empacotamento para cada S. Assim

\[
A_k\ge\max(0,D_k-a).
\]

A DP encontra o melhor subconjunto do empacotamento fixado, não o melhor prior ou empacotamento entre todos os possíveis. O relatório combina a cota resultante com a cota já verificada da fonte e confere a compatibilidade com o limite superior original. A exatidão da densidade não prova a exatidão do minimax geral. Para fontes com massa de risco nula, a API rejeita a transferência de densidade; não divide por zero. As fontes explícitas anteriores estão limitadas a oito cenários. O algoritmo de densidade em si admite hipergrafos maiores, mas produzir e certificar empacotamentos robustos maiores não está resolvido nesta versão.

## 9. APIs e reprodução

```python
from fractions import Fraction as Q
from mobs.sparse_robust import sparse_robust_profile
from mobs.treewidth_profile import treewidth_density_profile
from mobs.treewidth_transfer import treewidth_vector_profile, treewidth_witness_profile
from mobs.verify import verify_job

I = [[Q(i,29), 1-Q(i,29)] for i in range(30)]
a = sparse_robust_profile(dict(kind='conditional_robust',trees=[{'stop':True}],
    g=[[0,0],[1,1]],initial=I))
assert verify_job(a)['solves'] == 31
b = treewidth_density_profile(120,[((i,i+1),1) for i in range(119)])
assert verify_job(b)['levels'][-1] == Q(119,120)
c = treewidth_vector_profile(40,2,[((i,i+1,i+2),1) for i in range(38)])
assert verify_job(c)['levels'][-1] == Q(19,20)
```

Também `sparse_robust_profile(global_job=...)` para reaproveitar um trabalho global com `profile=False`, `treewidth_density_profile(..., bags=..., links=...)` para fornecer uma decomposição, e `treewidth_witness_profile(source=..., subset=..., packing_order=...)` para um empacotamento anterior. A verificação das quatro APIs não importa bibliotecas externas de otimização. A proposta de combinações convexas e as resoluções robustas herdadas utilizam o solver numérico apenas no gerador, com verificação racional. A DP e a bisseção são inteiramente racionais; o verificador compartilha a recorrência exata, mas verifica a testemunha e a cota superior sem repetir a bisseção.

```bash
python -m mobs run examples/treewidth.json --out novo.json
python -S -m mobs.verify novo.json
python -m unittest discover -s tests -v
```

## 10. Limites e validação

Perfis esparsos: até 30 cenários, limites de 5.000 chamadas e 100.000 candidatos, além dos limites herdados de estados, árvores, modelos, malhas, graus e oráculos. A ambiguidade persistente infinita e o catálogo podem exigir muitas ordens; não há uma garantia de ganho uniforme. Resultados interrompidos preservam intervalos. O certificado de representatividade não prova minimalidade do conjunto de representantes. O módulo não formaliza no Lean os teoremas, não fornece a enumeração explícita de todas as subfamílias e não calcula automaticamente largura de árvore ótima.

DP: até 300 vértices, largura fornecida/heurística até 10, 10.000 hiperarestas, 2n+1 bolsas, limite de bits e estimativa de trabalho (100 milhões de unidades conservadoras); combinações maiores podem ser recusadas mesmo dentro de limites individuais. No caso heterogêneo o limite inclui o custo das buscas por ordem. A geração da decomposição é uma heurística, mas a verificação da decomposição e dos valores é exata. Uma realização uniforme implícita admite r até 8 e pode exceder os limites do antigo solver vetorial denso, sem pretender que ele consiga reexecutar a instância densa.

Testes: comparação exaustiva de 32 hipergrafos aleatórios pequenos, pesos racionais e cardinalidades mistas; comparação de perfis esparsos e completos em 12 famílias; grafos caminho, ciclo, triplas consecutivas, componentes desconexas, testemunhas orçamentárias, controles L2 e suaves, TV, Wasserstein, KL, catálogos, segmentos, ambiguidade multidimensional e horizonte infinito. Testes de adulteração cobrem decomposição inválida, testemunha, resumo, combinação convexa e submodelo alterado. Veja `release/artifacts/logs/treewidth_tests.log`, `release/artifacts/logs/tests.log`, `release/artifacts/reports/treewidth_statistics.json`, `reference.json` e `verification.json` para os resultados efetivamente executados. Não se alega reprodução externa, prioridade bibliográfica, avaliação em dados reais ou melhora equivalente em tempo de execução.
