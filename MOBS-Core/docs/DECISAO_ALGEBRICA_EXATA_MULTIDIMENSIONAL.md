# Decisão algébrica exata multidimensional

MOBS Core 1.6.47. Extensão de pesquisa abstrata, sem dependência de domínio. A formulação utiliza a teoria de corpos reais fechados, a decisão SMT de aritmética não linear e a identificação de números algébricos. Não se reivindica prioridade sobre esses métodos clássicos. A integração, a compilação de problemas causais do MOBS e os controles abaixo constituem a contribuição desta distribuição.

## 1. Contrato lógico e alcance

Uma variável real pode ser positiva, negativa, nula, racional ou irracional. Um polinômio em d variáveis tem representação esparsa `[{"powers":[e1,...,ed],"coefficient":"a/b"}, ...]`, com expoentes naturais e coeficientes racionais exatos. A fórmula é uma árvore de átomos `{"op":"atom","poly":polynomial,"relation":"eq"}` (polinômio comparado a zero). Relações: `eq,ne,ge,gt,le,lt`. Conectivos `and,or,implies` com campo `args`, `not` com campo `arg`, e constantes `true,false`. A relação `implies` exige duas entradas. `quantifiers=None` significa existência de uma atribuição para todas as variáveis. Uma lista explícita de blocos `{"kind":"exists"|"forall","variables":[indices]}` determina a ordem exterior-interior de quantificação. Cada índice 0..d−1 deve ocorrer exatamente uma vez. Não há texto SMT-LIB executável fornecido pelo usuário: a tradução é gerada pelo contrato. Toda sentença de primeira ordem sobre corpos reais fechados pode ser convertida à forma prenexa, antes dos limites computacionais. A implementação aceita essa forma, não uma linguagem irrestrita de funções transcendentais, inteiros ou processos infinitos.

**Teorema (fundamentação clássica).** A teoria de primeira ordem dos corpos reais fechados admite eliminação de quantificadores; em particular, a verdade de qualquer sentença construída com operações polinomiais, ordem, conectivos e quantificadores reais é decidível. A quantificação sobre os reais pode ser substituída pela teoria do corpo dos números reais algébricos para sentenças de coeficientes racionais. Logo, toda fórmula existencial satisfatível com esses coeficientes admite uma testemunha algébrica. Isso não implica que a testemunha possa ser racional nem que a complexidade seja polinomial.

O MOBS usa `libz3` como backend: `qfnra-nlsat` para fórmulas sem quantificadores com variáveis livres reais (existenciais implicitamente), e a sequência simplificação/`qe` com tratamento não linear/SMT para alternâncias, com tentativa adicional `nlqsat` quando o primeiro método retorna `unknown`. NLSAT é um procedimento de decisão para o fragmento polinomial real sem quantificadores, sem limite de recursos. A integração de quantificadores é parcial no sentido algorítmico: não se implementa uma CAD completa própria, nem se garante que as táticas resolvam toda sentença quantificada. Há limites de tempo por tentativa, e `unknown` é um resultado explícito. `timeout_ms` não é um limite total de um trabalho composto; cada consulta pode executar uma ou duas táticas. Falhas de instalação, sintaxe ou contrato produzem erros e não respostas lógicas negativas.

## 2. Teorema de redução do certificado de decisão

Para uma fórmula F(x) sem quantificadores, o backend decide a satisfatibilidade de F. Para universalidade, verifica-se a satisfatibilidade de ¬F; UNSAT implica ∀x F(x). Para fórmulas prenexas com alternância, a sentença fechada é entregue ao backend quantificado. A resposta SAT/UNSAT para uma sentença fechada significa verdade/falsidade; `unknown` não permite inferência. Para a classe existencial e para a falsidade universal, uma testemunha numérica exata é registrada e pode ser verificada fixando todas as coordenadas e resolvendo a fórmula residual. Para alternância não se presume a existência de uma testemunha constante nem se promete extrair uma estratégia de Skolem. O verificador reconstrói a consulta e reexecuta o backend. O status desconhecido é conservador: um resultado mais forte em nova execução não invalida a ausência de uma reivindicação anterior. Uma decisão positiva ou negativa precisa ser reproduzida para passar a verificação.

O núcleo de confiança inclui o Z3 nativo e a tradução do MOBS. O resultado `exact=1` significa uma decisão algébrica não intervalar, ou uma igualdade de ótimo certificada sob esse núcleo; não significa certificado formal independente do backend, prova Lean, revisão matemática externa ou descoberta científica autônoma. Em particular, UNSAT não é apresentado como uma identidade de Positivstellensatz explicitamente verificável sem o Z3. Os certificados racionais das versões anteriores continuam utilizáveis e não são substituídos.

## 3. Números reais algébricos e isolamento racional

Um valor é `{"rational":"a/b"}` ou `{"polynomial":[c0,c1,...,ck],"root":i}`, representando a i-ésima raiz real distinta em ordem crescente de ∑ c_j t^j. O polinômio não precisa ser mínimo ou irredutível. Coeficientes são racionais, o grau é positivo e o coeficiente líder não nulo. A representação independe de aproximações decimais. O índice de raiz é verificado pela contagem exata de Sturm. O backend gera valores de modelos usando `root-obj`; sua saída é analisada como expressão numérica restrita, não executada como código arbitrário. O contrato reconstrói os termos, limpa denominadores e verifica a faixa de índices.

A função `exact_real_isolate` fornece um intervalo racional de largura ≤2^(−bits), ou uma raiz racional exata quando identificada. Para uma raiz algébrica, calcula-se primeiro a parte livre de quadrados via máximo divisor comum de p e p', por divisões euclidianas exatas. Para o polinômio livre de quadrados P, a cadeia de Sturm é P, P', −rem(P,P'), ... . A variação de sinais (omitindo zeros) em −∞ menos a variação em +∞ é o número de raízes reais distintas. Em r racional, V(−∞)−V(r) conta raízes ≤r; na raiz simples, a omissão do zero fornece a variação do limite à direita. A cota de Cauchy 1+max|c_i/c_k| limita todas as raízes. A bissecção mantém o invariante de que o índice desejado está entre as contagens dos extremos. A saída não degenerada só ocorre quando os extremos não são raízes e a diferença das contagens é 1. Uma saída degenerada é uma raiz racional verificada. Esse isolamento é independente do backend Z3 e funciona apenas com a biblioteca padrão. A determinação da relação multivariada entre várias coordenadas algébricas ainda usa o backend exato.

Controle: x²=2, x>0, y²=x, y>0. A solução é (√2, 2^(1/4)); a segunda coordenada é a segunda raiz real de y⁴−2. Nenhuma atribuição racional resolve esse sistema. A restrição adicional y<1 torna o sistema inviável. A referência contém ambos, além de um controle de raiz repetida (t²−2)².

## 4. Teorema de certificação de extremos gerais

Considere D={x∈R^d:F(x)} com F semialgébrica, possivelmente não fechada ou não limitada, e perda polinomial f. Para minimizar, um candidato algébrico b é o ínfimo finito se e somente se D≠∅ e:

1. não existe x∈D tal que f(x)<b;
2. para todo ε>0 existe x∈D tal que f(x)<b+ε.

A primeira condição prova que b é cota inferior. A segunda exclui qualquer cota inferior estritamente maior. Para maximizar, invertem-se as desigualdades. A segunda condição é automática se existe x∈D com f(x)=b. Para distinguir atingimento de não atingimento, decide-se a fórmula existencial F(x)∧f(x)=b. SAT implica `attained`; UNSAT, conjuntamente com as duas condições anteriores, implica `not_attained`. Uma decisão inconclusiva de atingimento produz `undetermined` se a tightness for certificada. Para distinguir domínio vazio e objetivo ilimitado, verifica-se primeiro ∃x F(x), depois a existência de uma cota finita ∃b∀x(F(x)⇒b≤f(x)) (ou b≥f(x)). A falsidade da segunda sentença, sob domínio não vazio, implica ilimitabilidade na direção solicitada.

`exact_real_optimize` tenta obter automaticamente um candidato pelo valor de um ponto factível, pela fórmula que expressa um extremo atingido, e depois pela fórmula quantificada de ínfimo/supremo. Cada candidato é submetido às condições de verificação acima. Também aceita candidato fornecido explicitamente; um candidato incorreto ou não verificável não é aceito. Nem toda otimização obtém automaticamente uma raiz algébrica dentro do orçamento. Não há promessa de gerar a fórmula de eliminação de quantificadores para toda projeção.

`exact_real_interval` é uma alternativa independente de conjecturar a forma algébrica do ótimo. Para uma faixa racional [a,b] fornecida, primeiro prova que f(x)∈[a,b] em todo D e que D é não vazio. Em seguida, decide consultas existenciais com limiares racionais por bissecção. Para mínimo, a satisfatibilidade de f(x)≤m implica inf f≤m; a inviabilidade implica inf f≥m, inclusive se o limite não é atingido. Para máximo, utiliza f(x)≥m. Cada resposta decidida preserva o invariante de contenção; `unknown` interrompe a subdivisão. O resultado pode ser um intervalo certificado, não um valor algébrico identificado. Não há perda de rigor por aritmética de ponto flutuante.

Controles: máximo interior de x(1−x)y(1−y) em [0,1]² igual a 1/16; ínfimo de x em 0<x<1 igual a zero e não atingido; máximo de x em R ilimitado; mínimo de y em sistema x²=2,y²=x,x,y>0 igual a 2^(1/4) automaticamente recuperado. A bissecção de 12 etapas delimita esse último valor por [2435/2048,4871/4096].

## 5. Obstruções semialgébricas coletivas e perfil cardinal

Dada uma família de exigências C_i e domínio de base D, a compatibilidade de J é decidida por ∃x [F(x)∧∧_{i∈J} C_i(x)]. `exact_real_profile` enumera todos os subconjuntos não vazios, até oito exigências. Em cada cardinalidade k, `compatible` significa que todas as subfamílias de tamanho k são satisfatíveis; `incompatible` significa que ao menos uma é inviável; `unknown` significa que não há uma inviabilidade decidida, mas tampouco cobertura de compatibilidade. A ordem crítica é determinada apenas quando as cardinalidades menores estão certificadas compatíveis. Por monotonicidade da conjunção, essa noção é coerente com o perfil por cardinalidades cumulativas. Um certificado de incompatibilidade não depende de aproximar uma fronteira semialgébrica por malhas.

Para duas fontes independentes com probabilidades p,q∈[0,1], considere p=1/2, q=1/2 e pq=0. Todo subconjunto próprio é compatível. A família completa não é. A versão anterior produzia apenas intervalo numérico para a discrepância uniforme:

$$ S=\min_{p,q\in[0,1]}\max(|p-1/2|,|q-1/2|,pq). $$

Introduzindo t≥0 e as cinco desigualdades polinomiais correspondentes, obtém-se um problema de minimizar t. Para t<1/2, as duas primeiras exigências implicam p,q≥1/2−t. Logo pq≥(1/2−t)², e a factibilidade exige (1/2−t)²≤t. A menor raiz de t²−2t+1/4=0 é δ=1−√3/2. A escolha p=q=1/2−δ atinge o limite, porque seu produto é δ. Assim S=δ exatamente, não racional. O certificado computacional não usa essa derivação como prova: recebe o candidato δ, refuta a existência de t<δ e encontra igualdade pelo backend. A ordem crítica é 3. O perfil numérico dinâmico é (0,0,δ) e o excesso coletivo é δ. A identificação automática da raiz da auditoria completa não é garantida; o benchmark numérico fornece seu polinômio e índice explicitamente. Para a compatibilidade qualitativa, não é fornecido candidato.

## 6. Compilação causal dinâmica exata

A classe de SCMs discretos dinâmicos da 1.6.46 possui fontes independentes entre processos, parâmetros de linhas estocásticas compartilhados, intervenções e observações em mundos comuns. O compilador `exact_dynamic_contract` reconstrói `dynamic_causal_contract.Problem` e seu banco completo de caminhos prefixais. Cada caminho tem probabilidade racional-coeficiente vezes monômio nas coordenadas das linhas parametrizadas. Se uma probabilidade é reutilizada temporalmente, a potência correspondente é incrementada; não é tratada como parâmetro independente. Cada linha tem coordenadas não negativas e soma exatamente um. Uma expectativa de score é, portanto, um polinômio.

A compilação de uma restrição de score a≤E[s]≤b produz duas desigualdades. Para independência condicional utiliza o resíduo P(A,B,C)P(C)−P(A,C)P(B,C), exatamente conforme a versão anterior. Resíduo zero em evidência de probabilidade zero é vacuamente válido; um estimando condicional exige piso positivo para evidência. `analysis='feasibility'` decide a conjunção de todas as restrições. `analysis='audit'` acrescenta t≥0 às desigualdades com tolerância t e minimiza t. `analysis='bounds'` acrescenta uma variável de risco r com igualdade à esperança do score. Para expectativa condicional, usa rD=N e D≥ε>0; não multiplica por denominador de sinal desconhecido. Para CVaR de suporte finito z_j e massa superior α, introduz r≤φ_{z_j}(p) para todos os limiares e ∨_j r=φ_{z_j}(p), onde φ_η=η+E[(Z−η)_+]/α. Essa codificação é equivalente ao mínimo sobre o suporte, pois toda distribuição factível possui suporte contido no suporte global. Assim também permite resolver máximos de CVaR e não apenas mínimos.

O verificador recompila a fórmula e confere sua identidade com a consulta interna. Para `exact_dynamic_profile`, todos os subconjuntos de até cinco restrições são auditados numericamente; testemunhas de ótimo podem ser fornecidas por chave `"0,1,2"`. A compatibilidade exata é usada para propor zero sem aproximação. O perfil retorna o máximo algébrico de cada cardinalidade quando todas as subauditorias relevantes fecham e `None` caso contrário; diferenças algébricas são verificadas pela relação exata. Os certificados de perfil contam subproblemas de auditoria e um resultado agregado, não experimentos científicos independentes.

## 7. Decisão robusta com alternância

Para um menu finito de decisões com custos polinomiais f_i(θ), mecanismo admissível Θ e limiar τ, a consulta

$$\exists w\in\Delta\;\forall\theta:\quad\theta\in\Theta\implies\sum_i w_i f_i(\theta)\le\tau$$

expressa a existência de uma loteria privada que protege contra todo mecanismo admissível. `exact_dynamic_game` recompila essa sentença. Exige Θ não vazio (certificado separado), evitando interpretar uma garantia vacuamente verdadeira como valor robusto. O contrato permite mecanismos contínuos não convexos sem substituí-los por uma malha. A sentença fala sobre o menu de scores fornecido, não sobre controladores infinitos gerais. A consulta retorna verdadeira para o controle p,1−p no limiar 1/2 e falsa no limiar 49/100. Não extrai estratégia de Skolem em geral; é um teste de limiar, e não um solucionador universal de síntese quantificada. Para comprovar um valor exato por meio de um único limiar, também seria necessário um certificado de cota inferior/tightness correspondente.

## 8. Limites, reprodutibilidade e dependência externa

- 128 variáveis reais, 32 blocos de quantificadores, grau total até 128, 4.096 termos por polinômio, 4.096 nós de fórmula, profundidade 64; limites adicionais de bits de coeficientes e tamanho do bundle. Raízes de grau até 128 e isolamento de 1 a 256 bits. São limites de entrada, não garantias de desempenho em todas essas dimensões.
- Orçamento de 10 a 60.000 milissegundos por tentativa de solver. O procedimento de decisão sem quantificadores é completo em teoria, mas pode não terminar dentro dos recursos. Para alternância a estratégia de táticas não constitui uma implementação completa própria de eliminação de quantificadores. Exponenciais, funções trigonométricas, variáveis inteiras gerais, processos contínuos infinitos e otimização assintótica de kernels polinomiais gerais não são resolvidos automaticamente por este módulo.
- Backend nativo Z3 4.13.3.0 utilizado nesta validação. Em Debian/Ubuntu, instale a biblioteca de execução `libz3-4` (ou equivalente na distribuição); alternativamente, em ambiente Python comum, `python -m pip install 'mobs-minimax[algebraic]'` instala o extra com z3-solver, se a distribuição estiver disponível, ou instale `z3-solver==4.13.3.0`. A ponte procura primeiro a biblioteca nativa do sistema e depois a biblioteca empacotada pelo módulo z3. A verificação `python -S` exige biblioteca visível no sistema; não importa o pacote Python z3, NumPy ou SciPy. O isolamento de Sturm e as verificações racionais anteriores não exigem Z3. Não se redistribui o binário nativo de terceiros no ZIP. A validação foi feita em Linux, não em todos os sistemas operacionais.
- A referência registra 29 novos trabalhos e 44 registros de certificação, dos quais 43 exatos. O único registro intervalar é a bissecção de 12 passos. 52 testes específicos incluem falsificação de testemunhas, raízes incorretas, controles analíticos, cobertura de quantificadores, adulteração de compilação causal, valores ótimos incorretos, rejeição de entradas não polinomiais e teste explícito de `unknown`. Os 1.877 testes anteriores foram executados separadamente e preservados.
- Esta extensão não implementa a decisão exata multidimensional inteiramente dentro da biblioteca padrão, pois delega as decisões multivariadas ao Z3. Uma cadeia de confiança independente para UNSAT, eliminação completa por CAD ou formalização Lean permanece uma fronteira de pesquisa/engenharia.

```python
from mobs.exact_real import exact_real_decision, exact_real_optimize, exact_real_isolate
from mobs.exact_real_benchmark import irr_pair
from mobs.exact_real_contract import var, ser
from mobs.verify import verify_job

j = exact_real_decision(2, irr_pair())
assert verify_job(j)['truth'] is True
j = exact_real_optimize(2, irr_pair(), ser(var(2,1)), sense='min')
r = verify_job(j)
assert r['value']['polynomial'] == [-2, 0, 0, 0, 1]
print(verify_job(exact_real_isolate(r['value'], bits=32)))
```

```bash
python -m mobs run examples/exact_real.json --out resultado.json
python -S -m mobs.verify resultado.json
python -m unittest discover -s tests -p test_exact_real.py -v
python -S -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

## Referências matemáticas e computacionais

- Tarski, A. *A Decision Method for Elementary Algebra and Geometry*, 1951.
- Collins, G. E. *Quantifier elimination for real closed fields by cylindrical algebraic decomposition*, 1975.
- Jovanović, D.; de Moura, L. *Solving Non-linear Arithmetic*, IJCAR, 2012.
- Bjørner, N.; de Moura, L. et al. *Programming Z3*. https://z3prover.github.io/papers/programmingz3.html
- Z3 Guide, Arithmetic. https://microsoft.github.io/z3guide/docs/theories/Arithmetic/
- Davenport, J. H.; Heintz, J. *Real quantifier elimination is doubly exponential*. Journal of Symbolic Computation, 1988.
- Basu, S.; Pollack, R.; Roy, M.-F. *Algorithms in Real Algebraic Geometry*, 2nd ed., Springer, 2006.
- Notas internas: `FATORACOES_CAUSAIS_DINAMICAS_GERAIS.md`, `FATORACOES_CAUSAIS_INDEPENDENCIAS_LATENTES.md`, `OTIMIZACAO_GLOBAL_CONTINUA_SEM_DESCONTO.md`.
