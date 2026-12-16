# Projeção reduzida por restrições equacionais (Core 1.6.56)

## 1. Contrato e escopo

A rota `equational_cad` estende a CAD parcial da versão 1.6.54 (consolidada na 1.6.55). O objetivo é eliminar uma fórmula de primeira ordem sobre os reais, com átomos de sinal de polinômios racionais, preservando as coordenadas livres. A redução ocorre somente na coordenada quantificada mais interna, após eventual reordenação dentro de blocos homogêneos. As demais coordenadas utilizam a projeção completa histórica. Não é uma implementação dos operadores reduzidos multinível de McCallum, nem uma nova demonstração de prioridade científica.

## 2. Guarda lógica

Escreva F(u,y), onde y é a coordenada mais interna. Para ∃y, é suficiente uma guarda polinomial não constante e que dependa de y, com F ⇒ e=0. Para ∀y, exige-se ¬F ⇒ e=0. A primeira condição restringe a busca de testemunhas; a segunda restringe a busca de contraexemplos. A guarda é encontrada sintaticamente: em uma conjunção requerida verdadeira, qualquer guarda de um filho basta; em uma disjunção requerida verdadeira, o produto de uma guarda de cada filho basta. Para falsidade, as regras são duais. Negação inverte a polaridade e implicação é convertida em disjunção. Igualdades positivas e desigualdades != negativas fornecem guardas primitivas. Limites de produto e grau podem impedir a descoberta de uma guarda, sem inferir sua inexistência. Nenhuma implicação é inferida de uma amostra.

**Lema.** As guardas retornadas satisfazem a implicação requerida. Prova: indução estrutural; a união dos conjuntos de zeros dos fatores é o conjunto de zeros do produto. Nas folhas, a igualdade (ou falsidade da desigualdade !=) implica zero.

## 3. Operador conservador reduzido

Se A é o conjunto de fatores polinomiais de nível superior e E ⊆ A é o conjunto de fatores da guarda que dependem de y, a projeção retém:

- todos os coeficientes de todos os fatores de A;
- coeficientes principais de subresultantes de cada truncação de cada fator de E com sua derivada;
- coeficientes principais de subresultantes entre todas as truncações de pares de fatores de A em que pelo menos um pertence a E.

Os fatores de conteúdo da guarda, de nível inferior, são mantidos. Pares exclusivamente fora de E e auto-subresultantes de fatores não equacionais são dispensados. A projeção histórica completa, incluindo fechamento por derivadas, é executada abaixo do nível superior. No nível superior não se pretende construir uma CAD invariante de sinal em todo o espaço: a invariância exigida é apenas nas seções da guarda.

A estratégia é deliberadamente mais redundante do que operadores reduzidos genéricos que exigem hipóteses de boa orientação. A inclusão das truncações é necessária porque o grau efetivo pode cair. Se o coeficiente líder desaparece, os determinantes pertinentes ao grau especializado ainda estão representados.

## 4. Justificativa da invariância relevante

Fixe uma célula conexa C da CAD de base. Como todos os coeficientes têm sinal constante, cada fator tem grau especializado constante ou é identicamente nulo sobre toda a célula. Para os fatores equacionais não nulos, os PSCs com suas derivadas fixam o grau do gcd e, portanto, a quantidade de raízes complexas distintas (grau menos grau do gcd). Pelo argumento usual de continuidade das raízes, sem perda de grau ou colisão de raízes distintas, as raízes reais ordenadas são seções contínuas de C. O número de raízes reais é localmente constante; como C é conexa, é constante. As multiplicidades também são localmente constantes. Os PSCs cruzados mantêm constante o grau do gcd dos pares pertinentes. Uma raiz comum de um fator equacional e de outro fator não pode aparecer ou desaparecer isoladamente sem mudança do grau do gcd: localmente as raízes do fator equacional estão separadas, e as multiplicidades de raízes comuns são semicontínuas superiormente. A constância do grau do gcd impede aumento local sem compensação, e a separação impede a compensação por perda instantânea de outra raiz comum. Assim, a condição de anulação do outro fator em cada seção é constante. Onde não se anula, a avaliação é contínua e seu sinal é constante pela conexidade. Se o fator não equacional é identicamente nulo na fibra, seu sinal é zero. Fatores que não dependem de y já têm sinal constante na base.

Essa argumentação usa os invariantes de grau, gcd e conectividade fornecidos pela CAD completa nas coordenadas inferiores; não pressupõe que os fatores não equacionais sejam delineáveis fora da guarda. Os setores omitidos não precisam ter sinal constante, porque a guarda garante que nenhum deles pode fornecer uma testemunha existencial (ou um contraexemplo universal).

## 5. Nulificação e fallback

A guarda é avaliada sem cancelar conteúdo. Se um fator de conteúdo é zero na célula de base, ou um fator dependente da coordenada interna se especializa no polinômio zero, a fibra equacional pode ser toda a reta. A implementação descarta a tentativa reduzida e reinicia a CAD parcial conservadora. Se `fallback=False`, retorna `unknown`. A ausência de uma guarda sintática também provoca fallback, ou `unknown` se desativado. Um limite de recursos na rota reduzida retorna `unknown`; não se promete que a rota convencional seja mais barata. O trabalho gasto na tentativa descartada está registrado parcialmente em `discarded_attempt` e não integra as contagens de células finais. Comparações de tempo incluem a tentativa descartada.

## 6. Levantamento e verificação

O levantamento nas coordenadas inferiores é o da CAD parcial histórica. Na última coordenada quantificada, são isoladas as raízes de todos os fatores equacionais; as raízes são comparadas exatamente e as duplicatas removidas. Cada seção necessária recebe amostra algébrica exata. Se não houver raízes, ∃ é falso e ∀ é verdadeiro pela guarda. O certificado registra ordem, projeção, células visitadas, guarda, quantificador, setores omitidos, verdade fora da guarda e eventual fallback. O verificador recompõe deterministamente o procedimento e compara os objetos canônicos. Ele não consulta Z3 na rota equacional, mas depende de SymPy para aritmética de polinômios e corpos algébricos. Isso é reprodução de certificado computacional, não uma prova formal independente em Lean.

**Teorema de correção condicional.** Se a projeção e o levantamento completos das coordenadas inferiores satisfazem seus invariantes de sinal e a rota termina sem limites, o resultado reduzido é equivalente à fórmula inicial. Prova: na última fibra, o lema de guarda permite restringir a decisão às seções; a invariância relevante garante que a avaliação por amostra representa a seção inteira. Os quantificadores externos são então avaliados pela indução usual sobre a CAD parcial; todas as células livres são preservadas. O fallback restaura a rota completa em fibras em que a guarda perde sua restrição.

## 7. Interfaces

`equational_cad_eliminate`, `equational_cad_optimize`, `equational_cad_quantified_optimum`, `equational_cad_profile` seguem os contratos da CAD parcial com `fallback` adicional. Opções `strategy`, `pruning`, `ordering`, `limits` mantêm sua semântica. Na otimização a guarda normalmente vem da equação de valor z=f(x). O perfil repete a decisão para cada subfamília. A interface CLI aceita os quatro tipos novos. Exemplo:

```python
from mobs.equational_cad import equational_cad_eliminate
from mobs.exact_real_contract import var, times, plus, atom
from mobs.verify import verify_job
x,y=var(2,0),var(2,1)
job=equational_cad_eliminate(2,atom(plus(times(y,y),x,-1)),free_variables=[0])
assert verify_job(job)['equational']['mode']=='reduced'
```

## 8. Evidência e limitações

42 trabalhos sintéticos novos, 48 registros (45 exatos, 3 inconclusivos). 44 testes específicos, incluindo troca de guarda, projeção, setores e fallback, todos aprovados. 22 controles comparáveis concluídos têm concordância exata com a CAD parcial, incluindo equivalência de fórmulas livres pela refutação da diferença simétrica quando necessário. Um controle adicional teve a rota convencional interrompida por limite de projeção, enquanto a reduzida decidiu a fórmula. As células finais dos 22 controles caíram de 736 para 240; os polinômios projetados, de 100 para 78. A comparação não é uma estimativa universal de ganho temporal; o custo de uma tentativa descartada e as diferentes especializações algébricas podem tornar a redução mais lenta. O controle de obstrução irracional permanece exatamente 1−√3/2; a nova rota não reduz o número de células desse controle além da CAD parcial já existente. Consulte os registros JSON para as medidas e o script de reprodução.

Não há garantia de resolução sob limites finitos. A complexidade de pior caso da eliminação de quantificadores não é eliminada. Permanecem pendentes a propagação multinível de restrições equacionais, a projeção local adaptativa, o covering incremental, uma análise formal de complexidade da implementação e a formalização em Lean.

## Referências de fundamentação

- Collins, G. E. (1975). Quantifier elimination for real closed fields by cylindrical algebraic decomposition. *Automata Theory and Formal Languages*, LNCS 33, 134–183.
- Collins, G. E.; Hong, H. (1991). Partial cylindrical algebraic decomposition for quantifier elimination. *Journal of Symbolic Computation*, 12(3), 299–328.
- McCallum, S. (1999). On projection in CAD-based quantifier elimination with equational constraints. *Proceedings of ISSAC 1999*, 145–149.
- England, M.; Bradford, R.; Davenport, J. H. (2020). Cylindrical algebraic decomposition with equational constraints. *Journal of Symbolic Computation*, 100, 38–71.
