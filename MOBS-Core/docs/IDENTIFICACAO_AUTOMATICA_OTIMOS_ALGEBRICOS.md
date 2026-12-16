# Identificação automática de extremos algébricos

MOBS Core 1.6.48 — especificação matemática, implementação e contratos de certificação. O núcleo permanece independente de domínio. A construção usa resultados clássicos de geometria algébrica real; não se reivindica prioridade científica para eliminação de quantificadores ou isolamento de raízes.

## 1. Problema e representação

Seja D⊆R^n definido por fórmula semialgébrica F com coeficientes racionais e f∈Q[x_1,…,x_n]. Os objetos são inf_D f e sup_D f, admitindo D vazio, extremos infinitos e extremos finitos não atingidos. Não se exige caixa, compacidade, regularidade, convexidade, interior não vazio ou testemunhas racionais.

A função `automatic_algebraic_optimum(dimension,domain,objective,sense,...)` utiliza o formato de polinômios esparsos da versão 1.6.47: cada termo contém `powers` (vetor de expoentes) e `coefficient` (inteiro ou racional exato, não float); `domain` contém átomos `eq`, `ne`, `ge`, `gt`, `le`, `lt` e conectivos `and`, `or`, `not`, `implies`. Não há argumento `candidate` nem intervalo inicial exigido. `automatic_algebraic_range` resolve as duas direções separadamente. A saída algébrica é `{rational: q}` ou `{polynomial: [a0,...,ad], root: i}`, com coeficientes em ordem crescente e índice de raiz real distinta em ordem crescente. O polinômio identifica a raiz; não se exige que seja o polinômio mínimo. A projeção usa fatores irredutíveis racionais, a enumeração usa normalização primitiva e livre de quadrados. O isolamento racional de Sturm é reconstruído pelo verificador, por padrão com largura ≤2^-48 (salvo raiz racional isolada exatamente).

## 2. Teorema de existência algébrica geral

Defina R(z)≡∃x [F(x) ∧ z=f(x)]. Por eliminação de quantificadores em corpos reais fechados, R é equivalente a uma fórmula sem quantificadores sobre Q[z]. Sejam P_1,…,P_k os polinômios não constantes nessa fórmula. Entre raízes reais consecutivas da união desses polinômios, todos os sinais são constantes; portanto a pertinência a R é constante. A imagem é uma união finita de intervalos, com extremidades abertas ou fechadas, e pontos isolados. Todo extremo finito de um R não vazio é raiz de algum P_i e portanto algébrico sobre Q. Este resultado não vale automaticamente para funções transcendentes, parâmetros reais arbitrários não algébricos ou otimização inteira irrestrita.

Mais geralmente, `automatic_quantified_optimum` recebe uma fórmula com coordenada 0 livre, interpretada como z, e um prefixo de quantificadores que vincula exatamente uma vez as demais coordenadas. O mesmo teorema vale para qualquer alternância finita de quantificadores reais: por eliminação, R(z) continua semialgébrico sobre Q. Isso inclui epígrafos de valores minimax de funções polinomiais sobre domínios semialgébricos.

## 3. Caracterização única dos extremos e certificados

Para mínimo, defina B(b)≡¬∃z[R(z) ∧ z<b] e C(b)≡∀ε>0 ∃z[R(z) ∧ z<b+ε]. Então b=inf R se e somente se B(b)∧C(b). A primeira condição fornece limite inferior; a segunda prova não vacuidade e aproximação arbitrária. Se b1<b2 e ambos satisfizessem, escolhendo ε<(b2−b1) a condição C(b1) contradiz B(b2). Para máximo, inverta as desigualdades e use b−ε. A condição R(b) decide atingimento separadamente. R vazio equivale a ¬∃z R(z); ilimitado para baixo equivale a ∀b∃z[R(z)∧z<b], e analogamente para cima. Todas são sentenças de corpos reais fechados quando b é representado por uma raiz isolada.

O verificador `automatic_algebraic_contract.result` valida o valor, isola a raiz por Sturm, exclui melhoria estrita e confirma R(b) ou uma prova de aproximação. Para uma prova de aproximação sem decisão de R(b), marca atingimento `undetermined`. Para certificar não atingimento, exige resposta UNSAT à igualdade. Status: `optimal`, `infeasible`, `unbounded`, `interval`, `unknown`. `unknown` não equivale a falso ou a inviável. O campo `exact` vale um somente nas três primeiras classes. O campo `bounds` de um resultado algébrico ótimo é o intervalo isolante de uma raiz exatamente identificada, não um ótimo apenas intervalar. `interval` possui dois extremos racionais certificados, mas não uma identificação exata. Os metadados `discovery` não são provas e não entram no núcleo de confiança.

## 4. Teorema de identificação automática em princípio

Enumere todos os polinômios inteiros não constantes primitivos com coeficiente líder positivo, em camadas s=max(grau,altura), onde altura é a maior magnitude absoluta dos coeficientes. Cada camada é finita. Remova fatores repetidos e isole as raízes reais. Para cada raiz candidata, decida B∧C. Antes da enumeração, decida vazio e ilimitado. Se R não for vazio e possuir extremo finito, o teorema 2 implica que algum polinômio inteiro não nulo o possui como raiz. Dividir pelo conteúdo, trocar sinal se necessário e remover multiplicidades não elimina essa raiz. A enumeração visita esse polinômio em tempo finito. Com um oráculo completo de decisão de corpos reais fechados, o teste aceita precisamente o extremo procurado e termina. Isto prova existência de um algoritmo geral, sem informação a priori sobre grau, altura ou polinômio mínimo. O custo pode ser enorme. A implementação contém a enumeração efetiva de prefixos dessa ordem e usa um oráculo computacional sujeito a `unknown`; por isso não é uma implementação total sem limites. A afirmação de completude é teórica, condicional a remover os limites e utilizar decisão completa. Não é uma afirmação de completude de Z3 para fórmulas quantificadas.

## 5. Algoritmo prático de descoberta

A função `discover` combina caminhos independentes, todos submetidos aos certificados do item 3:

1. Consultar factibilidade e extrair um valor de um modelo. Caso o valor já exclua melhoria estrita, é ótimo atingido.
2. Construir intervalo inicial por isolamento do modelo e expansão geométrica de um extremo racional. Para mínimo, uma consulta UNSAT a z<l certifica a cota inferior, enquanto o valor factível certifica a cota superior. Para máximo, trocam-se os sentidos. Se não houver intervalo, tentar a sentença de ilimitabilidade.
3. Refinar por bissecção de consultas de melhoria estrita. Em minimização, SAT para z<m permite reduzir u para m; UNSAT permite elevar l para m. A versão dual vale para máximo. Uma resposta desconhecida não modifica o intervalo. A reconstrução racional por denominadores crescentes é somente proponente.
4. Gerar polinômios candidatos por projeção simbólica. Para otimização polinomial, acrescente z−f(x) à lista de polinômios dos átomos; para fórmulas quantificadas, preserve a coordenada 0. Elimine variáveis auxiliares escolhendo uma ordem heurística. Use fatores racionais, coeficientes, discriminantes e resultantes aos pares. Colete fatores univariados em z durante a projeção. Em caso de degenerescência, crescimento de grau, limite de operações ou de tempo, a lista pode estar incompleta. A projeção é executada em subprocesso com limite temporal e depende opcionalmente do SymPy. Ela não é uma implementação de CAD sign-invariant completa; não se deduz que a ausência de candidato prove inexistência do extremo. A eliminação simbólica não altera a ordem dos quantificadores do problema verificado.
5. Filtrar raízes pelos intervalos isolantes, testar melhoria estrita e atingimento. A aproximação construtiva é tentada quando apropriada. Os candidatos racionais que não são atingidos são adiados para evitar gastar todo o orçamento com cotas não apertadas.
6. Tentar extração de modelo da caracterização de extremo atingido e depois da caracterização completa B∧C. A decisão quantificada pode retornar unknown.
7. Enumerar polinômios inteiros até os limites explícitos, isolando e testando raízes. A enumeração pode operar sem SymPy e sem extração de modelo quantificado. Em caso de esgotamento, retornar o último intervalo rigoroso ou unknown.

`query_cap` limita chamadas lógicas de descoberta, não chamadas nativas internas de fallback, isolamento, nem replay. Cada consulta tem seu próprio timeout. `projection_seconds` limita o subprocesso, não toda a operação. Não existe promessa de limite de tempo total igual ao timeout de uma consulta.

## 6. Certificados construtivos de não atingimento

A exigência ∀ε∃z pode ser difícil para o backend. Para domínios polinomiais não quantificados, acrescentamos testemunhas de trajetória que são verificáveis exclusivamente por aritmética real sem quantificadores (refutação de um contraexemplo).

### Caminho de interpolação

Dados pontos algébricos a,c e inteiros positivos k_i, defina x_i(t)=a_i+(c_i−a_i)t^{k_i}, t∈(0,r], r racional positivo. O verificador prova F(x(t)) para todo t nesse intervalo, refutando ∃t,x [0<t≤r ∧ x=x(t) ∧ ¬F(x)]. Também verifica f(a)=b. Pela continuidade polinomial, f(x(t))→b. Logo C(b). Relaxar desigualdades estritas é usado apenas para propor a; a pertença à clausura não é presumida. Um caminho pode falhar mesmo quando o extremo existe; nesse caso não há certificado. As potências por coordenada incluem curvas como (t,t²).

### Caminho monomial ao infinito

Dados coeficientes algébricos c_i e inteiros k_i, defina x_i(t)=c_i t^{k_i}, inclusive k_i negativos. No domínio t>0, represente as potências negativas mediante equações polinomiais x_i t^{-k_i}=c_i. Verifique para todo 0<t≤r simultaneamente F(x(t)) e |f(x(t))−b|≤Kt, K racional positivo. A cota assegura a aproximação arbitrária. Não é necessário existir uma âncora finita; por exemplo xy=1, x>0, minimizar x, admite (x,y)=(t,1/t). O ínfimo é 0 e não é atingido. Nenhum desses dois esquemas é uma representação universal efetiva de todas as curvas semialgébricas. São condições suficientes; a alternativa geral é a sentença de aproximação.

## 7. Controles matemáticos

- Obstrução latente: min_{p,q∈[0,1]} max(|p−1/2|,|q−1/2|,pq). Para t<1/2, p,q≥1/2−t e pq≤t. A menor tolerância satisfaz (1/2−t)^2=t. O programa descobriu por resultantes o polinômio 4t²−8t+1, raiz real 1, sem candidato fornecido. O valor é 1−√3/2, atingido por p=q=(√3−1)/2. O perfil causal dinâmico completo é (0,0,1−√3/2), descoberto sem mapa de candidatos. O excesso coletivo tem o mesmo valor. Não se supõe que o polinômio fosse conhecido pelo código de síntese.
- Círculo x²+y²=1, objetivo x+y: extremos ±√2 (raízes distintas de z²−2). A desigualdade de Cauchy e pontos de igualdade fornecem controle independente.
- Interior: max x(1−x)y(1−y) em [0,1]^2 = 1/16, atingido em (1/2,1/2); o método não se limita a vértices.
- Raiz sétima: min x sujeito a x>0 e x^7≥2. O programa identifica raiz real de z^7−2, sem fornecimento de candidato.
- Ínfimo aberto irracional: min x+y com x>0,y>0,y²>2. O valor √2 não é atingido. A âncora (0,√2) e um ponto factível formam um caminho interpolante. O verificador prova domínio para todo parâmetro positivo e o limite, sem depender da tática quantificada.
- Não atingimento no infinito: min x com x>0,xy=1, valor 0, caminho monomial (t,1/t).
- Enumeração independente: desabilitar projeção e extração de modelo de extremo e encontrar √2 na enumeração de polinômios de altura e grau limitados.
- Fórmula quantificada: valores b que satisfazem ∀t∈[0,1], b≥2t−t²; mínimo 1. O exemplo dinâmico robusto com duas decisões e perdas p,1−p fecha em 1/2.
- Controles deliberadamente interrompidos: intervalo certificado para √2; consulta limitada a uma chamada lógica retorna unknown. Não se promove nenhum dos dois a ótimo exato.

## 8. Integração com o MOBS

`automatic_dynamic_causal` recompila o contrato causal da versão 1.6.46/47 com `exact_dynamic_contract.compile_problem`. `analysis='audit'` minimiza a tolerância conjunta; `analysis='bounds'` otimiza uma esperança, razão condicional com denominador ≥ε positivo ou CVaR finito. `automatic_dynamic_profile` percorre todas as subfamílias (até cinco restrições); o verificador reconstrói os modelos e compara os valores algébricos sem arredondamento. O perfil fica parcialmente desconhecido se algum subproblema não fecha. `automatic_dynamic_game` introduz uma coordenada livre b e compila ∃w∈Δ ∀θ (F(θ)⇒Σw_d L_d(θ)≤b); o verificador prova também que F tem pelo menos um mecanismo, evitando validade vacuosa. Identificar o valor não significa extrair estratégias funcionais de todos os quantificadores. A integração não resolve automaticamente kernels polinomiais assintóticos que ainda não tenham sido compilados como fórmulas semialgébricas.

## 9. Correção do backend e base de confiança

Durante o desenvolvimento foi observado um resultado incorreto de `qe :qe_nonlinear true` em Z3 4.13.3 para a sentença verdadeira ∀b,e [(b²=2∧b>0∧e>0)⇒∃x,y (x>0∧y>0∧y²>2∧x+y<b+e)]. A tática retornou UNSAT, embora a construção x=e/4, y=b+e/4 seja testemunha. Não se usa mais essa tática na distribuição. O backend quantificado anterior também foi redirecionado para `(then simplify qe-light nlqsat)`, com fallback `smt`. As consultas sem quantificadores continuam usando `qfnra-nlsat`. A versão conservadora passou nos 52 testes algébricos herdados e reproduziu os 29 trabalhos algébricos anteriores. A tentativa inicial de `nlqsat` sem `qe-light` deixou dois controles legados inconclusivos; a configuração final passou nos 52. Isso não prova correção universal do Z3. O módulo continua dependente de um motor de decisão confiável: não exporta certificados UNSAT independentes, não implementa CAD completa nem formaliza provas em Lean. O isolamento de Sturm, reconstrução de modelos, regras de caminho e as verificações racionais são separados da projeção. A decisão de cada consulta continua no núcleo de confiança externo. Respostas desconhecidas e falha de replay não são aceitas como prova.

## 10. Reprodutibilidade, recursos e dependências

```python
from mobs.automatic_algebraic import automatic_algebraic_optimum
from mobs.exact_real_benchmark import audit_problem
from mobs.verify import verify_job
F, objective = audit_problem()
job = automatic_algebraic_optimum(3, F, objective, timeout_ms=5000)
print(verify_job(job)['value']) # polynomial [1,-8,4], root 1
```

```sh
# Instalar o pacote e, opcionalmente, a projeção simbólica.
python -m pip install '.[projection,algebraic]'
python -m mobs run examples/automatic_algebraic.json --out resultado.json
python -S -m mobs.verify resultado.json
python -S -m mobs.verify reference.json
python -m unittest discover -s tests -p test_automatic_algebraic.py -v
sha256sum -c SHA256SUMS
```

A verificação `-S` requer biblioteca Z3 nativa visível no sistema; não importa SymPy, NumPy ou SciPy. O proponente simbólico exige SymPy opcional, caso contrário recorre aos demais métodos. Limites de entrada herdados: 128 variáveis, grau total 128, 4096 termos e 32 blocos de quantificadores; a projeção é mais restrita (até 13 variáveis incluindo o valor-alvo). Limites ajustáveis: 2048 chamadas lógicas, 128 etapas de bissecção, 512 polinômios ativos de projeção, 120 segundos do subprocesso, 128 de grau de enumeração, 256 de altura e 100000 vetores de coeficientes. Padrões são menores. Interpolação é proposta até seis dimensões; caminhos monomiais até três. Os limites não garantem decisão de todos os problemas nessas dimensões. O teorema de identificação em princípio não significa que essa execução finita encontre todo ótimo algébrico. Um certificado refere-se ao problema racional explicitamente compilado, não ao mecanismo empírico real.

## Referências

- Tarski, A. A Decision Method for Elementary Algebra and Geometry. 1951.
- Basu, S.; Pollack, R.; Roy, M.-F. Algorithms in Real Algebraic Geometry. Springer, 2nd ed., 2006. Capítulos sobre eliminação de quantificadores, subresultantes e raízes em corpos reais fechados.
- Collins, G. E. Quantifier Elimination for Real Closed Fields by Cylindrical Algebraic Decomposition. 1975.
- Jovanović, D.; de Moura, L. Solving Non-Linear Arithmetic. IJCAR, 2012. (NLSAT.)
- Z3, documentação e código: https://github.com/Z3Prover/z3 .
