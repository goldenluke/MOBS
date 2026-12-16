# Geometria algébrica da incerteza — MOBS 1.6.19

## 1. Escopo e contratos

A extensão considera aquisição adaptativa de horizonte finito, estados e observações finitos, estrutura comum das árvores, perdas poliédricas convexas e não negativas. Os parâmetros são persistentes, não escolhidos independentemente a cada história. A natureza pode escolher qualquer parâmetro admissível em cada cenário antes da trajetória. A política não observa o parâmetro, salvo por informação que as observações forneçam.

O domínio é uma região básica fechada

$$\Theta=\{x\in[0,1]^d:g_j(x)\geq 0,\ h_l(x)=0\}.$$

Todos os polinômios de entrada têm coeficientes racionais. Uma igualdade h=0 é representada por h≥0 e -h≥0; por isso os contratos anteriores, que só contêm desigualdades, continuam compatíveis. É exigida pelo menos uma testemunha racional admissível. O programa não decide não vacuidade geral e não substitui a região por sua caixa envolvente.

A família de kernels usa controles de Bernstein ou mistura polinomial assinada de árvores estocásticas de referência. Na mistura assinada, a soma dos pesos é identicamente um e cada entrada final precisa ser certificadamente não negativa em Θ. A nova gramática de provas pode ser utilizada também em `probability_proofs` dos módulos anteriores. Uma prova válida no domínio não precisa ser válida na caixa inteira.

## 2. Identidade de Gram e ideal

Seja A a lista das desigualdades declaradas, seguida dos pares x_i, 1-x_i. Para cada bloco F, seja z_F um vetor de monômios e Q_F uma matriz racional simétrica semidefinida positiva. Um certificado de não negatividade de p é a identidade

$$p(x)=\sum_F z_F(x)^TQ_Fz_F(x)\prod_{j\in F} A_j(x)+\sum_l a_l(x)h_l(x).$$

Os fatores podem repetir-se. As matrizes podem ser densas, singulares e não diagonalmente dominantes. Os multiplicadores a_l são polinômios racionais de sinal livre. Um índice de igualdade somente é aceito se o polinômio oposto está explicitamente presente na lista de restrições. Não se infere que uma desigualdade unilateral seja igualdade.

**Proposição 1 (validade global).** A identidade, a semidefinição de cada Q_F e as hipóteses do domínio implicam p(x)≥0 para todo x∈Θ.

**Prova.** Os fatores A_j são não negativos sobre Θ; cada forma quadrática não é negativa; os termos do ideal desaparecem. A soma é não negativa. A verificação é uma identidade de coeficientes, não uma avaliação em pontos. □

**Proposição 2 (teste racional PSD).** Para matriz racional simétrica A, o algoritmo de complementos de Schur verifica A⪰0. Se o primeiro pivô a é positivo, A é congruente a diag(a,C-bb^T/a); logo basta verificar o complemento de Schur. Se a=0, PSD exige b=0: a forma quadrática restrita a duas coordenadas teria sinal negativo para alguma escolha caso b≠0. Nesse caso resta verificar C. Pivô negativo rejeita a matriz. Por indução, o procedimento é necessário e suficiente. □

O algoritmo não usa autovalores aproximados para aceitar certificados. O custo é O(m³) operações racionais para bloco de dimensão m, sem contabilizar crescimento dos bits.

**Corolário.** Uma prova de U-p≥0 e uma testemunha admissível x* com p(x*)=U estabelecem máximo global exato. Se a testemunha não atinge a cota, ambos os limites continuam válidos. Uma prova de p≥0 pode certificar a validade de uma entrada de kernel.

### Gramática JSON

A alternativa nova ao antigo `terms` (lista de quadrados ponderados) é:

```json
{
  "gram": [
    {"basis": [[0, 1], [1, 0]],
     "matrix": [[4, -2], [-2, 1]], "factors": []}
  ],
  "ideal": []
}
```

Este certificado representa (x-2y)², com base (y,x). Para p=1/4-(x-2y)², prova U=1/4. O certificado é denso, singular, não diagonalmente dominante. Um termo do ideal tem campos `equality` (índice da desigualdade cujo negativo também está presente) e `multiplier` (lista de termos com `powers`, `coefficient`). Os índices de caixa são acrescentados após as restrições explicitadas. Os números racionais são inteiros ou strings de frações.

## 3. Busca de certificados

O problema de encontrar Q_F é uma viabilidade semidefinida com restrições lineares de coeficientes. A implementação não usa um solver SDP completo. Utiliza dois propositores limitados:

1. Uma LP sobre quadrados de monômios, somas e diferenças de pares de monômios, produtos de até dois geradores e multiplicadores livres do ideal. A solução é reconstruída racionalmente em um suporte ativo. Os quadrados são agrupados em blocos de Gram.
2. Uma busca heurística de um bloco de Gram completo com multiplicadores livres do ideal. Alterna projeção numérica sobre matrizes PSD (por autovalores truncados) com correção afim numérica da identidade de coeficientes. Em iterações selecionadas, as variáveis livres são arredondadas e as variáveis pivô são reconstruídas por eliminação racional. A proposta só é aceita depois da verificação exata de PSD e da identidade.

O método completo de projeção não é apresentado como algoritmo SDP convergente: a correção afim opera nas coordenadas dos coeficientes simétricos, não necessariamente na métrica de Frobenius. Falha de uma proposta não demonstra que uma prova não exista, que um limite seja inválido ou que um problema seja inviável. A procura de U por bisseção é heurística, não um certificado de otimalidade do relaxamento.

O parâmetro `order` limita o grau total do dicionário a 2*order (1 a 3). O verificador aceita certificados racionais fornecidos pelo usuário dentro de limites mais amplos de tamanho e expoentes. Não implementa a hierarquia completa de momentos/SOS, decisão de primeira ordem sobre reais, eliminação de quantificadores, bases de Gröbner ou decomposição algébrica cilíndrica.

## 4. Composição com a otimização robusta

Para uma política fixa π, cada risco R_i(π,x) e custo C_i(π,x) é um polinômio. Se os graus individuais do kernel são b_j e a profundidade máxima é H, o grau individual do risco e do custo é no máximo H b_j. Prova: indução retrospectiva na árvore; cada transição multiplica um polinômio pelo kernel e cada soma/mistura preserva o maior grau.

O mestre finito usa testemunhas racionais x^a∈Θ. Como a restrição da natureza a esse conjunto só reduz seu poder, seu certificado dual inferior D vale também para Θ. Se o mestre é inviável por uma testemunha dual, o problema robusto é inviável. O avaliador reconstrói exatamente os polinômios de risco e custo da política candidata. A subdivisão de Bernstein dá um limite superior por caixa; caixas só são descartadas se algum gerador for estritamente negativo em toda a caixa. Um certificado de Gram/ideal pode diminuir a cota superior do mesmo polinômio. Para custos esperados, aceita-se uma política somente se todos os limites superiores de custo respeitam os orçamentos. Se aceita, U é o maior limite superior de risco. Portanto D≤V_Θ≤U. A igualdade certifica optimalidade global; não se exige fechamento do intervalo sob limites de recursos.

Novos parâmetros são propostos pelas avaliações admissíveis do oráculo de Bernstein. A busca de Gram não inventa testemunhas inferiores: ela prova somente limites superiores. A política e as testemunhas são verificadas pelo contrato multidimensional anterior. Os trabalhos produzidos por `algebraic_robust` têm `kind=multidimensional_robust`, de modo que podem ser reutilizados como objetos certificados pelos mecanismos de testemunhas existentes. As perdas suaves e L2 continuam disponíveis na versão consolidada e reconhecem a nova gramática de provas de validade de kernels; o novo modo de busca automática de Gram foi ligado diretamente ao solucionador poliédrico, não à geração de decodificadores suaves/L2.

## 5. Exemplos de controles

- **Variedade parabólica:** em y=x², o polinômio y-x² é zero. A caixa sozinha dá U=1; uma identidade de ideal dá U=0, sem subdivisão.
- **Domínio triangular:** xy≤1/4 para x+y≤1, pela identidade 1/4-xy=(x-y)²/4+(1-x-y)(1+x+y)/4. O ponto (1/2,1/2) é admissível e atinge a cota. Para igualdade x+y=1, o segundo termo é um termo de ideal, de sinal livre fora do domínio.
- **Forma quadrática densa:** max[1/4-(x-2y)²]=1/4, atingido em (1/2,1/4). A cota Bernstein inicial é 5/4. A matriz de Gram racional [[4,-2],[-2,1]] é PSD, singular e não diagonalmente dominante.
- **Forma quártica:** max[1/4-(x²-y²)²]=1/4; a cota Bernstein inicial é 3/4.
- **Região desconexa:** (x-1/4)(x-3/4)≥0; x(1-x)≤3/16 porque a diferença é precisamente o gerador. O ponto x=1/4 atinge a cota; a caixa não restringida fornece limite 1/2 com Bernstein inicial.
- **Máximo irracional:** max(x-x³)=2/(3√3), em x=1/√3. Aritmética racional produz um intervalo rigoroso, não um ponto exato; o teste compara os quadrados com 4/27.
- **Kernel assinado:** p=y-x², q=1-p em y=x². Ambos são estocásticos sobre a variedade; p pode ser negativo fora dela. O programa valida p=h e q=1-h com multiplicadores livres e usa o kernel válido para recuperar o alvo com risco zero.
- **Risco robusto na linha:** evento terminal com probabilidade xy em x+y=1; estimativa 0 é ótima, pois xy≤1/4. A testemunha (1/2,1/2) dá risco inevitável 1/4 para perda absoluta e o certificado dá risco superior 1/4.
- **Orçamento interior:** custo obrigatório x(1-x), orçamento 1/4 factível e orçamento 1/8 inviável; o risco terminal é zero no caso factível.

## 6. Uso e reprodução

```python
from mobs.algebraic import polynomial_bound, algebraic_robust
from mobs.algebraic_benchmark import polynomial_models, robust_models
from mobs.verify import verify_job

p = polynomial_bound(**polynomial_models()['line-variety'])
print(verify_job(p)['bounds'])  # [1/4, 1/4]
job = algebraic_robust(**robust_models()['parabola'])
print(verify_job(job)['bounds']) # [1/4, 1/4]
```

```bash
python -m mobs run examples/algebraic.json --out algebraic_result.json
python -S -m mobs.verify algebraic_result.json
python -m unittest discover -s tests -p test_algebraic.py -v
```

## 7. Limites científicos e computacionais

Até quatro parâmetros, 16 desigualdades (cada igualdade consome duas), 16 sementes racionais, 1024 subdivisões, ordem de busca 1–3, base de Gram até 35 monômios, 64 blocos Gram, 16 termos de ideal, oito fatores por bloco; limites herdados de árvores, cenários e mestres. A LP é limitada a 2400 colunas; o modo Gram completo tem até 700 variáveis e 101 iterações. Certificados explícitos podem ser maiores que os gerados pela busca. A aritmética racional pode ser onerosa; não há garantia de tempo polinomial para a classe geral. O suporte racional exigido pode excluir regiões que só tenham pontos irracionais. A natureza de sinais dos polinômios de entrada é verificada, não inferida por amostragem. O teste de PSD e a identidade são independentes do solver; a rotina de avaliação polinomial é compartilhada com o verificador anterior. Não se atribui prioridade às técnicas clássicas de Gram, SOS, preordenamentos, ideais ou programação linear. As provas e controles ainda não foram revisados externamente. O código é um núcleo abstrato, não uma validação empírica setorial.
