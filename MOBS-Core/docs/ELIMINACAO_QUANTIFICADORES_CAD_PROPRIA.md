# Eliminação de quantificadores por decomposição algébrica cilíndrica própria

**MOBS Core 1.6.49 — especificação matemática, algoritmo, implementação e verificação.**

## 1. Objeto e escopo

A entrada é uma fórmula de primeira ordem sobre corpos reais fechados, em forma prenex, com matriz booleana de condições de sinal de polinômios racionais. As variáveis livres aparecem primeiro na ordem cilíndrica, e os blocos quantificados aparecem na ordem dada, do externo para o interno. A saída, quando concluída, é uma fórmula booleana **sem quantificadores**, constituída exclusivamente por condições de sinal de polinômios racionais nas variáveis livres. Para uma sentença fechada, é `true` ou `false`. Não é apenas um teste de satisfatibilidade.

A construção é um algoritmo próprio de projeção e levantamento, do tipo CAD de invariância de sinal completa. Usa uma projeção deliberadamente redundante: todos os coeficientes, truncações, coeficientes principais de subresultantes e fechamento por derivação/fatoração. A redundância protege contra degenerescências sem exigir hipóteses de boa orientação de uma projeção reduzida. Não é uma implementação de QEPCAD, McCallum, CAD parcial ou CAD por cadeias regulares. SymPy 1.14.0 fornece operações algébricas elementares exatas (polinômios, fatoração racional, determinantes, resultantes, corpos de números e representações `CRootOf`). O algoritmo de CAD, a escolha da projeção, a construção das pilhas, o isolamento racional usado na comparação de raízes, a propagação de quantificadores e a produção de fórmulas são implementados no MOBS. Não chama um eliminador de quantificadores externo, Z3 ou NLSAT. A aritmética de SymPy permanece parte da base de confiança; não se trata de uma biblioteca aritmética inteira escrita do zero.

A extensão não remove os contratos algébricos das versões 1.6.47–48. Esses trabalhos continuam exigindo seu backend Z3. A CAD oferece uma rota alternativa verificável sem depender desse backend. O projeto permanece abstrato, sem aplicação setorial ou reivindicação de prioridade sobre a CAD clássica.

## 2. Contrato de entrada e saída

`cad_eliminate(dimension, formula, quantifiers=None, free_variables=None, limits=None)` aceita a gramática de polinômios esparsos já usada por `exact_real_contract`:

- `{'op':'atom','poly':[{'powers':[e0,...], 'coefficient':'3/7'},...], 'relation':'eq'|'ne'|'gt'|'ge'|'lt'|'le'}` compara o polinômio a zero;
- `and`, `or`, `implies` contêm `args` (a implicação tem dois); `not` contém `arg`; `true` e `false` são constantes;
- `quantifiers=[{'kind':'exists'|'forall', 'variables':[índices]},...]` e `free_variables=[índices]` particionam as coordenadas originais, sem duplicatas. Se os quantificadores forem omitidos, todas as coordenadas não livres são existenciais. Nenhum limite artificial de domínio é imposto.

Qualquer fórmula de primeira ordem da linguagem dos corpos ordenados pode ser posta na forma prenex, renomeando variáveis ligadas e eliminando implicações. Essa transformação lógica é clássica; a interface atual solicita a forma prenex, não aceita sintaxe de quantificadores aninhados dentro da matriz. O problema de eliminação propriamente dito aceita alternâncias arbitrárias dentro da cota de dimensão.

A saída `summary.formula` usa a mesma gramática e expoentes na **ordem de `free_variables`**, não os índices originais. Não contém raízes indexadas como predicados nem símbolos novos. O resultado pode ser uma DNF extensa; não se promete uma expressão mínima. `summary.status='eliminated'` significa que a cobertura inteira foi processada; `truth` só é booleano para fórmulas fechadas. `unknown` significa interrupção por cota explícita e não fornece fórmula exata. Em `certificate`, `order` é a ordem cilíndrica, `projection` contém as famílias por nível (expoentes na ordem cilíndrica até esse nível), e `cells` contém pai, nível, indicador de seção, amostra exata da nova coordenada, sinais das famílias do nível e verdade após a quantificação das coordenadas posteriores (ou `null` quando ainda restam variáveis livres).

## 3. Projeção completa e tratamento de graus variáveis

Seja x a última variável de uma família de polinômios P em Q[y_1,...,y_k,x]. Fatoramos sobre Q e normalizamos cada fator não constante; seu sinal, junto com o dos demais fatores, determina o sinal do polinômio original, salvo o multiplicador racional fixo. Registramos cada fator no maior nível em que efetivamente depende de uma variável.

Fechamos a família por todos os fatores de todas as derivadas em x, incluindo derivadas superiores, e repetimos para os fatores recém-introduzidos. O procedimento termina em cada nível: derivar reduz o grau em x; fatorar não aumenta esse grau. Fatores independentes de x vão a níveis inferiores.

Para p(y,x)=sum_{i=0}^m a_i(y)x^i, projetamos todos os a_i e consideramos cada truncação p_{[j]}=sum_{i=0}^j a_i x^i com a_j não identicamente zero, j>=1. Para cada truncação p_{[j]}, projetamos coeficientes principais de subresultantes de (p_{[j]},p'_{[j]}). Para cada par de fatores distintos, projetamos os coeficientes principais de subresultantes de todos os pares de suas truncações. O grau zero não exige subresultantes. Se o coeficiente principal de índice j for uma constante não nula, índices maiores não são necessários para determinar o grau do gcd. Cada polinômio projetado é novamente fatorado sobre Q; os fatores são registrados no seu nível real.

### 3.1. Matriz dos coeficientes principais

Para p,q com graus m>=n>=1, e j=0,...,n-1, construa uma matriz quadrada de ordem m+n-2j. As linhas são os vetores de coeficientes de x^{n-j-1}p,...,p e x^{m-j-1}q,...,q, restritos às colunas correspondentes aos graus m+n-j-1,...,j. Seu determinante é, até a convenção fixa de sinal, o coeficiente principal de subresultante PSC_j(p,q). O caso j=0 é o resultante. Para graus fixos e coeficientes líderes não nulos, o teorema dos subresultantes estabelece que o grau do máximo divisor comum é o primeiro índice j cujo PSC_j não é zero, ou n se todos os índices menores forem zero.

As matrizes são polinomiais no parâmetro y; a especialização com graus fixos comuta com o determinante. A inclusão de todas as truncações possíveis é essencial: aplicar uma fórmula de subresultantes de graus genéricos a uma especialização de grau menor sem tratamento adicional não justificaria a conclusão.

### 3.2. Teorema da invariância de raízes

Seja C uma célula conexa da CAD em R^k, invariante em sinal para a projeção completa.

1. Cada coeficiente a_i é identicamente zero em C ou tem sinal estritamente fixo. Portanto p é identicamente nulo na fibra sobre toda C, ou possui grau efetivo constante d. No primeiro caso p tem sinal zero sobre todo o cilindro e não gera uma infinidade de seções. No segundo, selecionamos p_[d] e aplicamos os PSC dessa truncação.
2. O grau de gcd(p,p') é constante em C. Assim o número de raízes complexas distintas, d-deg gcd(p,p'), é constante. Por continuidade das raízes como multiconjunto, em uma vizinhança de cada ponto elas se agrupam em discos disjuntos em torno das raízes distintas do ponto. Cada disco contém a multiplicidade total fixa correspondente; o número constante de raízes distintas impede que um desses grupos se divida localmente. Logo as multiplicidades são localmente constantes e uma raiz real não pode tornar-se não real sem divisão ou colisão. As raízes reais distintas, ordenadas, definem funções contínuas sobre C.
3. Para p,q não nulos de graus efetivos fixos, o grau de gcd(p,q) é constante em C. Em vizinhanças pequenas, raízes que não coincidem no ponto central permanecem separadas. As multiplicidades individuais são constantes. Se uma coincidência central se desfez, o grau do gcd diminuiria; nenhuma nova coincidência entre raízes separadas no centro pode compensá-la localmente. Logo o padrão de coincidências permanece localmente constante e, pela conexidade, constante em C. As funções de raiz da união da família não se cruzam, salvo coincidência em todo C.

Portanto, o conjunto de raízes reais de todos os polinômios não nulos sobre C é descrito por uma lista ordenada de funções contínuas r_1<...<r_l, e cada fator tem sinal invariável em cada seção ou setor. A prova não requer que resultantes ou discriminantes permaneçam não nulos. As condições de grau efetivo e gcd são verificadas mesmo nas células de dimensão inferior. Este é o argumento que evita a dificuldade de nulificação de operadores reduzidos.

## 4. Levantamento e amostras algébricas exatas

Partindo do ponto único de R^0, para cada célula de base C, já representada por uma amostra algébrica b, calculamos todas as raízes reais distintas das especializações p(b,x). A pilha sobre C possui 2l+1 células:

- setores abertos (-infinito,r_1), (r_i,r_{i+1}), (r_l,+infinito), e
- seções x=r_i.

Se l=0, há um único setor que cobre toda a reta. Escolhemos a raiz exata nas seções e uma amostra racional no interior de cada setor. Os setores e seções são conexos, pois C é conexa e suas fronteiras são funções contínuas ordenadas. A união de todas as pilhas cobre R^{k+1}, e suas projeções coincidem ou são disjuntas. A construção é cilíndrica.

### 4.1. Norma algébrica e conjugados espúrios

O corpo K=Q(b_1,...,b_k) é uma extensão algébrica real finita. SymPy fornece uma representação por elemento primitivo theta, com polinômio mínimo m(T) racional e aritmética exata no corpo. Cada coeficiente de p(b,x) é representado por polinômio em theta, de grau menor que deg m. Seja P(T,x) essa representação. Calculamos a norma via

$$N(x)=\operatorname{Res}_T(m(T),P(T,x)).$$

Para p(b,x) não nulo, a norma não é identicamente zero. Ela contém todas as raízes da especialização em sua imersão real escolhida, mas também pode conter raízes vindas de imersões conjugadas. Fatoramos N em polinômios irredutíveis primitivos inteiros, isolamos suas raízes reais e **filtramos cada candidato pela igualdade exata p(b,r)=0**, em Q(b,r). Não assumimos que toda raiz da norma é válida na imersão atual.

Uma amostra racional é codificada como `{'rational': q}`. Uma amostra irracional é `{'polynomial':[a_0,...,a_d], 'root':i}`, com polinômio irredutível primitivo inteiro de líder positivo e índice i das raízes reais em ordem crescente (base 1). A normalização evita que, por exemplo, uma raiz escrita como duas vezes outra raiz seja confundida com uma representação não canônica.

### 4.2. Isolamento de Sturm e sinais

O isolamento usa a implementação racional de Sturm já presente no Core. Para comparar duas raízes distintas, refinamos seus intervalos isolantes racionais até que sejam disjuntos; para escolher uma amostra setorial, usamos extremos racionais dos intervalos, incluindo casos não limitados. Para avaliar o sinal de um polinômio na amostra, primeiro usamos aritmética intervalar racional; se o intervalo contém zero, verificamos a igualdade no corpo algébrico exato. Se o valor for não nulo, refinamos intervalos até separar seu sinal de zero. Não se declara um valor nulo por tolerância nem se escolhe seu sinal com base em `evalf` no código da CAD. A aritmética e o gerenciamento das imersões algébricas de SymPy continuam sendo parte da base de confiança. As cotas de grau e refinamento podem interromper o cálculo.

## 5. Eliminação efetiva, não apenas decisão

Na célula de dimensão n, a matriz booleana tem verdade constante, porque os sinais de todos os polinômios originais são constantes. Avaliamos a matriz em uma única amostra exata por célula.

Para cada variável quantificada, de dentro para fora:

- existe: verdade do pai é a disjunção das verdades das células da pilha;
- para todo: verdade do pai é a conjunção das verdades das células da pilha.

Como toda fibra sobre C está coberta pela pilha, cada resultado é constante em C. A propagação termina nas células das coordenadas livres.

### 5.1. Descrição polinomial das células livres

Só produzir amostras verdadeiras não basta para eliminação de quantificadores. Precisamos descrever os conjuntos verdadeiros sem usar quantificadores ou referências a raízes indexadas.

Para um polinômio real univariado p, o conjunto de pontos com uma sequência fixada de sinais (p,p',...,p^{(d)}) é vazio, ponto ou intervalo. Prova por indução na derivada: a condição sobre (p',...,p^{(d)}) define um intervalo ou ponto; nesse intervalo p é monótono (ou constante), de modo que a imposição do sinal de p preserva conexidade. A interseção desses conjuntos para todos os polinômios permanece intervalo ou ponto. Essa é a propriedade de Thom utilizada aqui. Como projetamos e incluímos todos os fatores de todas as derivadas, seus sinais determinam os sinais da cadeia de derivadas, mesmo quando um fator depende apenas das coordenadas de base. Assim, duas células distintas de uma pilha não podem possuir a mesma assinatura completa de sinais. O programa verifica essa propriedade nas amostras e verifica também unicidade das assinaturas no nível livre.

Por indução nos níveis, cada célula livre é descrita por sua assinatura de sinais em todos os níveis livres. Logo a resposta é

$$\bigvee_{C\text{ verdadeira}}\ \bigwedge_{p\in\mathcal P_{\le f}} \operatorname{sgn}(p)=\operatorname{sgn}(p(b_C)).$$

Cada átomo é concretamente p<0, p=0 ou p>0; a fórmula não contém quantificadores. A descrição pode ser redundante, mas é exata.

### 5.2. Teorema de correção e completude matemática

Por indução descendente na projeção e ascendente no levantamento, o teorema de invariância garante uma CAD completa invariante em sinal. A propagação das verdades é semanticamente equivalente aos quantificadores em cada fibra, e a descrição das células verdadeiras é uma fórmula quantifier-free equivalente à fórmula inicial. A projeção é finita em cada nível (graus finitos, número finito de coeficientes, truncações e pares), e o levantamento finito em cada pilha. Com algoritmos exatos totais para fatoração, aritmética em corpos algébricos e isolamento e sem limites computacionais, o procedimento decide toda sentença de primeira ordem da linguagem, e elimina todos os quantificadores de toda fórmula na forma prenex. Este é um resultado algorítmico clássico, não uma reivindicação de novo teorema de eliminação de quantificadores.

O programa tem cotas explícitas; o teorema não afirma que a implementação parametrizada com recursos finitos resolve todas as entradas. Uma etapa simbólica isolada pode ser dispendiosa; as cotas de operações não são um timeout de relógio. A complexidade de CAD é duplamente exponencial no número de variáveis no pior caso. A projeção redundante pode ser consideravelmente mais cara que operadores modernos reduzidos.

## 6. Otimização global diretamente pela CAD

`cad_optimize(dimension, domain, objective, sense='min', limits=None)` constrói o conjunto de valores

$$V(z)=\exists x\,[D(x)\land z=f(x)].$$

Se o objetivo já é uma coordenada, ela é colocada em primeiro lugar sem adicionar variável. Antes disso eliminamos igualdades afins em conjunções existenciais por substituição exata: uma igualdade ax_i+g=0, a racional não nulo, determina x_i=-g/a; substituí-la em todos os átomos e no objetivo preserva o conjunto de valores, sem relaxação. Quando acrescentamos z, preservamos z na substituição. A operação não é aplicada indiscriminadamente a fórmulas com alternância de quantificadores.

A CAD resultante fornece os pontos e intervalos verdadeiros da reta de valores. O primeiro ponto/seção verdadeira para minimização é o mínimo atingido. Se o primeiro conjunto verdadeiro é um setor limitado inferiormente por uma seção falsa, seu extremo inferior é um ínfimo não atingido. Se o setor é ilimitado inferiormente, o problema é ilimitado. Analogamente para supremos. Se não há células verdadeiras, o domínio é vazio. Não precisamos descobrir um candidato por heurística nem verificar uma fórmula de aproximação epsilon com um SMT solver. A eliminação produz o conjunto de valores integral, inclusive seus buracos e a inclusão/exclusão das extremidades.

`cad_quantified_optimum(dimension,formula,quantifiers,sense='min',value_variable=0,limits=None)` usa a mesma extração de extremos quando o conjunto escalar de valores já é especificado por uma fórmula quantificada com uma única variável livre. Exemplos: limiares de risco robusto e valores de jogos.

## 7. Integração com o MOBS

`cad_dynamic_causal` recompila o SCM dinâmico com `exact_dynamic_contract.compile_problem` e utiliza CAD, não o solver anterior, para `audit`, `bounds` (esperança, condicionamento e CVaR conforme contrato herdado) e `feasibility`. A compilação causal permanece a mesma: igualdade de razão com denominador limitado abaixo, ou mínimo entre os limiares finitos para CVaR.

`cad_dynamic_game` recompila o conjunto de limiares robustos, verifica primeiro a não vacuidade da família de mecanismos, e determina o menor limiar admissível. A representação semialgébrica é

$$\exists w\in\Delta\quad\forall\theta\in\Theta:\ \sum_i w_i L_i(\theta)\le z.$$

Reduzimos cada igualdade simplex por substituição da última coordenada por 1 menos a soma das demais. Para o jogador existencial isso é uma parametrização bijetiva do hiperplano da igualdade, mantendo as desigualdades de não negatividade. Para parâmetros universais da natureza, o antecedente já restringe ao simplex, de modo que as coordenadas externas ao hiperplano eram vacuamente verdadeiras; a parametrização preserva a quantificação efetiva. A não vacuidade é verificada separadamente. A decisão não extrai, em geral, uma função de estratégia para quantificadores existenciais internos.

`cad_profile` verifica todas as subfamílias de restrições sobre um domínio comum. O perfil é categórico: `compatible`, `incompatible`, `unknown`. A ordem crítica é fornecida apenas se todos os níveis inferiores tiverem sido certificados compatíveis. Para a incompatibilidade de duas fontes independentes simétricas e produto zero, o perfil é (compatível, compatível, incompatível), ordem 3. O valor numérico da obstrução é resolvido pelo otimizador geral; o controle explícito do MOBS fornece exatamente 1−sqrt(3)/2. A extensão não adiciona uma nova rotina específica de diferença algébrica entre níveis numéricos de perfis causais; essa tarefa continua disponível nos contratos anteriores.

## 8. Controles computacionais

| Controle | Resultado |
|---|---|
| exists y: y²=x | x>=0, fórmula livre equivalente |
| exists x: ax²+bx+1=0 | (a!=0 e b²−4a>=0) ou (a=0 e b!=0) |
| exists z: xz+y=0 | x!=0 ou y=0, incluindo nulificação x=y=0 |
| forall x exists y: y²=x | falso |
| forall x exists y: y=x | verdadeiro |
| exists x forall y: x=y | falso |
| exists x forall y exists z: z=xy | verdadeiro |
| x²=2, x<0, y²=x | falso: raízes de conjugado eliminadas |
| x²=2, x>0, y²=x, y>0 | verdadeiro; y=raiz quarta positiva de 2 |
| min y na torre anterior | raiz quarta de 2, atingida |
| max x+y no círculo unitário | sqrt(2), atingido |
| inf x com x>0, x²>2 | sqrt(2), não atingido |
| inf x com x>0, xy=1 | 0, não atingido |
| min max(|p−1/2|,|q−1/2|,pq) em [0,1]² | 1−sqrt(3)/2, atingido |
| valor robusto quantificado de 2y−y² sobre [0,1] | 1 |
| probabilidade causal de palavra 1,0 com parâmetro iid compartilhado | máximo 1/4 |
| jogo causal de custos p e 1−p | mínimo robusto 1/2 |
| cota deliberadamente insuficiente | unknown, sem certificado de eliminação |

No problema de obstrução irracional, foram levantadas 19, 243 e 2453 células nos três níveis, total de 2715, com 20 polinômios de projeção. O valor retorna o polinômio inteiro 1−8t+4t² e o índice 1. O controle de equação quadrática paramétrica efetivamente registrou cinco ocorrências de queda de grau e uma nulificação; a decisão em cada ponto racional de uma grade de controles foi comparada com a fórmula discriminante/linear analítica. A torre de raízes e a soma de sqrt(2) e sqrt(3) exercitam extensões algébricas e filtragem de conjugados. Os testes de adulteração removem células, modificam a projeção, mudam a verdade e trocam o índice de raiz. Um teste proíbe chamadas aos backends Z3 antigos durante a verificação dos controles CAD.

## 9. Certificados, reprodução e fronteiras

O verificador reconstrói a projeção, todas as pilhas de células, sinais e propagação lógica e compara os objetos JSON canonicamente. Não aceita um conjunto incompleto de células como prova. O certificado de uma decisão `unknown` é `null`; nenhuma conclusão matemática é inferida. A verificação é replay determinístico da própria CAD com aritmética algébrica confiável, não uma prova formal independente em Lean nem um checker de certificados produzidos por qualquer CAD externa. Essa distinção importa: um defeito comum na implementação ou em sua biblioteca aritmética não é eliminado pela mera reprodução. A prova matemática das condições de projeção e os testes analíticos constituem controles adicionais, não revisão independente.

### Limites do contrato

- até 12 coordenadas no problema CAD após eventuais reduções (a introdução da variável de valor pode exigir uma coordenada adicional);
- padrão: 12.000 células, 300 fatores de projeção, grau total 24, 2.048 monômios por polinômio, matriz 24, 1.000.000 unidades de trabalho; o usuário pode ajustar esses limites até os tetos explicitados em `cad_contract.CAPS`;
- grau máximo 128 da norma e do polinômio de uma amostra, refinamento racional até 256 bits, limites de coeficientes, tamanho do formato e do bundle;
- SymPy 1.14.0 fixado no extra `cad`; o uso interno de `CRootOf._new` evita transformação de escala no identificador da raiz. Essa API privada justifica fixar a versão da biblioteca;
- problemas grandes podem ser lentos ou exceder as cotas; não há promessa de completude operacional sob recursos finitos. Uma tentativa exploratória de auditoria causal dinâmica com duas fontes desconhecidas mostrou custo elevado e foi interrompida, enquanto o problema algébrico reduzido equivalente foi resolvido exatamente. Essa tentativa não é contada entre os trabalhos de referência;
- não há otimização de ordem de variáveis, CAD parcial, compressão mínima da fórmula final, certificados formais em Lean ou aritmética de corpos de números independente da SymPy.

### Exemplo

```python
from mobs.cad import cad_eliminate, cad_optimize
from mobs.exact_real_contract import atom, var, times, plus, ser
from mobs.exact_real_benchmark import irr_pair
from mobs.verify import verify_job
x, y = var(2, 0), var(2, 1)
j = cad_eliminate(2, atom(plus(times(y,y),x,-1)), free_variables=[0])
print(verify_job(j)['formula'])  # DNF equivalente a x >= 0
j = cad_optimize(2, irr_pair(), ser(y))
print(verify_job(j)['value'])  # {'polynomial': [-2,0,0,0,1], 'root': 2}
```

```sh
python -m pip install '.[cad,projection,algebraic]'
python -m mobs run examples/cad.json --out resultado.json
python -m mobs.verify resultado.json
python -m mobs.verify reference.json
python -m unittest discover -s tests -p test_cad.py -v
sha256sum -c SHA256SUMS
```

A verificação de bundles contendo exclusivamente os novos trabalhos CAD requer SymPy, mas não a biblioteca nativa Z3. A referência acumulada contém trabalhos históricos que ainda requerem Z3; por isso execute o verificador integral em Python normal, não com `-S` (que normalmente exclui SymPy do caminho de importação). O relatório da referência preserva os 1195 trabalhos anteriores, acrescenta 27 trabalhos, 34 registros de certificação e 33 classificados como exatos. Um trabalho é `unknown` deliberado. Esses números incluem verificações auxiliares e subfamílias, não experimentos científicos independentes.

## 10. Referências

- Collins, G. E. (1975). Quantifier elimination for real closed fields by cylindrical algebraic decomposition. In *Automata Theory and Formal Languages*, LNCS 33, Springer, pp. 134–183. Reimpresso em Caviness & Johnson (eds.), *Quantifier Elimination and Cylindrical Algebraic Decomposition*, Springer, 1998. https://link.springer.com/book/10.1007/978-3-7091-9459-1
- Chen, C.; Moreno Maza, M. (2016). Quantifier elimination by cylindrical algebraic decomposition based on regular chains. *Journal of Symbolic Computation* 75, 74–93. https://doi.org/10.1016/j.jsc.2015.11.008 (para fórmulas definidoras, sinais, derivadas e células; não é o algoritmo aqui implementado).
- Basu, S.; Pollack, R.; Roy, M.-F. *Algorithms in Real Algebraic Geometry*, 2nd ed., Springer, 2006 (subresultantes, isolamento e lema de Thom).
- SymPy 1.14.0, documentação de polinômios e corpos algébricos: https://docs.sympy.org/latest/modules/polys/reference.html
