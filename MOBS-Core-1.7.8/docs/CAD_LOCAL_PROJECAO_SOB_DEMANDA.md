# CAD local e projeção sob demanda — MOBS Core 1.6.57

## 1. Contrato e motivação

O objetivo é eliminar quantificadores de fórmulas semialgébricas racionais evitando projetar polinômios de subproblemas que não precisam ser resolvidos em conjunto. A rota é opcional e preserva os contratos de CAD integral, parcial e equacional. A referência conceitual é CAD com projeções locais; a implementação aqui é **localização lógica/por guardas e projeção de subproblemas**, não uma implementação integral dos operadores de projeção pontuais de LPCAD de Strzeboński. A união das fórmulas locais pode não constituir uma única CAD global invariante em sinais.

Entrada: uma fórmula de primeira ordem em forma prenexa, matriz booleana de condições de sinal de polinômios de coeficientes racionais, até 12 coordenadas, lista ordenada de variáveis livres e blocos existenciais/universais. A saída exata é uma fórmula sem quantificadores nessa ordem de coordenadas livres, ou um Booleano para consultas fechadas. Um resultado `unknown` não é uma prova de incompatibilidade.

## 2. Normalização exata

Empurra-se a negação para os átomos: `eq`/`ne`, `gt`/`le` e `ge`/`lt` são pares complementares. Implicações são reescritas por disjunção. Elimina-se duplicação, constantes e pares de literais complementares em um mesmo conectivo. Os coeficientes podem ser normalizados pelo coeficiente líder, invertendo o sentido da desigualdade se o escalar for negativo. Quando essa normalização ultrapassaria a cota do tamanho dos coeficientes, mantém-se a representação original. Nenhuma operação de ponto flutuante é usada.

## 3. Lemas de localização

**Lema 1 (vacuidade).** Se $x$ não ocorre livremente em $F$, então $QxF\equiv F$ para $Q\in\{\exists,\forall\}$, pois o domínio real é não vazio. Uma coordenada sem ocorrência é retirada antes de projetar.

**Lema 2 (componentes).** Seja $F=\bigcirc_i F_i$, onde $\bigcirc$ é conjunção ou disjunção, e sejam os conjuntos de coordenadas vinculadas que ocorrem nos componentes dois a dois disjuntos. Para um prefixo arbitrário $\mathcal Q$,

$$\mathcal Q F\equiv \bigcirc_i(\mathcal Q|_{\operatorname{supp}F_i} F_i).$$

Prova: para cada variável, apenas um componente depende dela; todos os outros termos são constantes em relação à variável. Tanto $Qx(A\wedge B)=(QxA)\wedge B$ quanto $Qx(A\vee B)=(QxA)\vee B$ valem quando $B$ não depende de $x$ e o domínio é não vazio. Aplique as identidades do último quantificador ao primeiro. Isso não troca quantificadores alternados. Parâmetros livres podem ser compartilhados. A implementação agrupa os filhos de um conectivo por interseção transitiva do suporte vinculado; nenhuma hipótese de independência probabilística é usada.

**Lema 3 (distribuição e demanda).** $\exists x(\vee_i F_i)=\vee_i\exists xF_i$ e $\forall x(\wedge_i F_i)=\wedge_i\forall xF_i$. Para um bloco homogêneo, pode-se portanto resolver alternativas uma a uma. Um verdadeiro determina a disjunção; um falso determina a conjunção. Um ramo `unknown` não é tratado como verdadeiro ou falso; outro ramo conclusivo só pode mascará-lo segundo essas mesmas identidades. Não se distribui um existencial sobre conjunções que compartilham variáveis vinculadas, nem um universal sobre disjunções compartilhadas.

**Lema 4 (guarda local).** Para um bloco $Qy$ e um predicado $G$ independente de $y$, substitua as ocorrências de $G$ e de seu complemento por constantes, produzindo $F_+$ e $F_-$. Então

$$QyF \equiv (G\wedge QyF_+)\vee(\neg G\wedge QyF_-).$$

Prova: para qualquer atribuição das coordenadas retidas, exatamente um dos dois predicados complementares vale. Naquela região a matriz simplificada é equivalente à matriz original para toda atribuição de $y$. Isso inclui a fronteira $g=0$ (as relações são complementares exatas, não testes numéricos). O predicado pode envolver coordenadas quantificadas externamente, pois elas ainda são livres durante a eliminação do bloco interno. A equivalência é preservada pela aplicação posterior desses quantificadores. Não se presume que uma amostra de uma região representa toda a região. O método calcula cada fórmula simplificada por CAD completa local (ou EC-CAD), e só então a restringe pela guarda.

**Lema 5 (DNF sob demanda).** Depois de normalizar a matriz, o existencial de uma DNF é a união das projeções existenciais de suas conjunções. A DNF é gerada preguiçosamente, por uma pilha de escolhas, e apenas os ramos solicitados são materializados. Uma conjunção com literais contraditórios pode ser rejeitada antes de enumerar o restante. Para um bloco universal, usa-se a dualidade $\forall y F=\neg\exists y\neg F$. Se um ramo não for decidido e nenhum outro der resposta absorvente, o resultado não é concluído.

## 4. Algoritmo

1. Valide o contrato e normalize a matriz. Retire variáveis vinculadas vacuamente.
2. Separe componentes independentes de um conectivo. Resolva-os conforme a ordem original, com encerramento lógico seguro.
3. Se todo o prefixo é homogêneo e o conectivo permite distribuição, distribua o prefixo sem gerar projeções desnecessárias.
4. Caso contrário, considere o último bloco homogêneo. Particione por um predicado de sinal que não depende do bloco, quando disponível e dentro do orçamento de regiões; simplifique as matrizes locais e aplique recursivamente os passos anteriores.
5. Sem outra localização disponível, gere cláusulas da DNF (ou da negação, para universais). Para cada cláusula necessária, preserve apenas as coordenadas de seu suporte; renumere-as, mantendo a ordem relativa dos quantificadores. Aplique a CAD equacional da 1.6.56, com sua rota conservadora de nulificação, ou a CAD parcial da 1.6.54, conforme a opção `backend`.
6. Reuse a projeção se a representação canônica do subproblema compacto (matriz, prefixo, coordenadas livres e limites) for idêntica à de uma consulta anterior. Renomeie a fórmula resultante de volta para as coordenadas do problema original. A equivalência por renomeação preserva a estrutura quantificada.
7. Recomponha os conectivos e guardas. Elimine os blocos externos sobre a fórmula resultante; devolva a fórmula na ordem de variáveis livres indicada na entrada.
8. Em caso de limite ou subproblema inconclusivo, `fallback=True` tenta a CAD parcial conservadora sobre o problema original, separadamente; `fallback=False` retorna `unknown`. A tentativa incompleta permanece no certificado. Não se infere inviabilidade por ausência de prova.

A terminação matemática da estratégia sem limites decorre de redução do número de variáveis vinculadas, diminuição da estrutura booleana para as regras de decomposição, número finito de guardas e cláusulas por bloco, e terminação do backend CAD. A implementação possui limites explícitos, de modo que esta afirmação não é garantia de conclusão prática.

**Teorema de correção (relativo à CAD subjacente).** Se cada subconsulta exata devolve uma fórmula equivalente ao seu problema, a recomposição local concluída é equivalente à fórmula original. Demonstração por indução nas regras acima: cada redução é uma identidade lógica sobre os reais; a renomeação é bijetiva sobre as coordenadas ativas; a eliminação de bloco interno preserva equivalência sob quantificadores externos. Nenhum ramo decisivo é substituído por um palpite. Quando a rota conservadora de fallback conclui, aplica-se a correção de seu próprio contrato. Assim os cortes são justificados independentemente de regularidade adicional das variedades algébricas.

## 5. Especialização exata de fibras

`local_cad_fiber` aceita uma lista de pares `{variable, value}`, em que `variable` deve pertencer às variáveis livres e cada `value` é um racional exato (inteiro, string racional ou Fraction). Não aceita floats. A substituição de um conjunto de coordenadas livres $x_I=b$ é feita por avaliação polinomial racional, antes da projeção. O resultado é a fórmula para as coordenadas livres restantes, na ordem original. Quando nenhuma coordenada resta, obtém-se uma decisão fechada. Não há conclusão sobre outras fibras por extrapolação.

Exemplo: $\exists y:y^2=x$. Com $x=-1$, falso; $x=0$, verdadeiro; $x=1/2$, verdadeiro. Em $\exists c:c^2=a+b$, fixando $a=1/2$ sobra a condição $b\ge-1/2$. A nulificação é preservada pela substituição exata.

## 6. Otimização e perfis

`local_cad_optimize` utiliza a compilação algébrica anterior para representar o conjunto de valores $V(z)=\exists x(F(x)\wedge z=f(x))$. `local_cad_quantified_optimum` aceita diretamente uma fórmula prenexa com uma coordenada de valor livre. A eliminação local gera a descrição sem quantificadores; somente depois é construída uma CAD unidimensional para classificar a extremidade do conjunto de valores. Isso distingue `optimal/attained`, `optimal/not_attained`, `unbounded`, `infeasible` e `unknown`. O polinômio algébrico e o índice da raiz são identificados sem candidato fornecido.

`local_cad_profile` resolve as subfamílias de até sete restrições. Cada nível é incompatível se ao menos uma subfamília é refutada; compatível se todas são factíveis; senão inconclusivo. Uma ordem crítica só é emitida se os níveis anteriores forem certificados compatíveis.

Para problemas fortemente acoplados, a etapa extra de CAD unidimensional e a recomposição lógica podem tornar essa estratégia mais cara que a CAD equacional direta. A nova interface não substitui automaticamente as rotas anteriores.

## 7. Certificado e base de confiança

O certificado registra as regras de decomposição, remoção de variáveis vacuamente vinculadas, guardas e cláusulas consideradas, coordenadas e contrato de cada projeção, certificado da CAD local, referências de reutilização e cortes lógicos. O verificador recompõe deterministicamente toda a execução e compara a conclusão e o certificado serializados canonicamente. No caso de fallback, guarda-se também a prova conservadora. O certificado de otimização possui a prova local e a prova unidimensional final; fibras armazenam o problema especializado.

Trata-se de verificação por reprodução algorítmica, não de prova Lean ou verificador independente de toda a CAD. A rota local não chama Z3; depende de SymPy para operações algébricas elementares. Os trabalhos históricos continuam sujeitos às dependências originais. O cache é restrito à execução de uma consulta, não é um cache persistente compartilhado entre sessões.

## 8. Limites

- Dimensão original até 12; limites de grau, termos, projeção, células e trabalho da CAD são aplicados por subproblema. A compilação de objetivos pode introduzir uma coordenada auxiliar, sujeita ao mesmo limite.
- `max_subproblems=128` (máx. 1024), `max_clauses=256` (máx. 4096), `max_regions=32` (máx. 256), `max_nodes=4096` (máx. 4096), profundidade de fórmula 64; no máximo 20000 eventos de prova. Os orçamentos não são limites de segundos nem limites agregados de custo simbólico de toda a consulta; o fallback tem seu próprio orçamento CAD.
- A expansão DNF e os conjuntos de projeção ainda podem crescer combinatoriamente. A complexidade duplamente exponencial de pior caso da CAD não é removida. A CAD clássica por projeção local em pontos, a cobertura cilíndrica incremental e a seleção adaptativa de um portfólio de solvers permanecem futuras extensões.
- Os parâmetros especializados de fibras são racionais, não números algébricos arbitrários. O backend, entretanto, mantém as amostras algébricas exatas durante o levantamento.
- A ausência de ganho de desempenho não invalida a correção matemática. A quantidade de polinômios e células reportadas não inclui trabalho descartado em tentativas internas de EC-CAD interrompidas por nulificação; tempos dependem da máquina e do aquecimento das bibliotecas.

## 9. Reprodução

```bash
python -m pip install '.[cad]'
python -m unittest discover -s tests -p test_local_cad.py -v
python -m unittest discover -s tests -p 'test_*cad.py' -v
python -m mobs.verify release/artifacts/reports/local_cad_reference.json
python -m tools.local_cad_validation
python -m mobs run examples/local_cad.json --out ../local-cad-results.json
python -m mobs.verify ../local-cad-results.json
```

```python
from mobs.local_cad import local_cad_eliminate, local_cad_fiber
from mobs.local_cad_benchmark import branches
from mobs.verify import verify_job
job = local_cad_eliminate(6, branches(5), free_variables=[0])
r = verify_job(job)
assert r['statistics']['local_projections'] == 1
assert r['statistics']['cache_hits'] == 4
```

A fórmula resultante é equivalente a $x\ge0$. Os cinco subproblemas de raiz quadrada compartilham um parâmetro livre, mas possuem coordenadas vinculadas distintas. Uma projeção bidimensional basta após renomeação.

## 10. Referências conceituais

- STRZEBOŃSKI, Adam. *Cylindrical algebraic decomposition using local projections*. Journal of Symbolic Computation, v. 76, p. 36–64, 2016. https://arxiv.org/abs/1405.4925 . O método aqui implementado não é a reprodução integral do algoritmo desse artigo.
- COLLINS, George E.; HONG, Hoon. *Partial cylindrical algebraic decomposition for quantifier elimination*. Journal of Symbolic Computation, v. 12, 1991.
- Consulte também os contratos internos `docs/ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md`, `docs/CAD_PARCIAL_ALTA_EFICIENCIA.md` e `docs/PROJECAO_REDUZIDA_RESTRICOES_EQUACIONAIS.md`.

## 11. Evidências da release

Foram gerados 47 trabalhos (53 registros, 50 exatos). A referência integral contém 1.462 trabalhos, 10.190 registros e 9.824 exatos. Os 63 testes novos e a regressão CAD de 189 testes passaram. O total histórico de 2.383 testes distintos inclui 2.320 aprovados na 1.6.56, dos quais 126 foram repetidos na regressão CAD atual. Não houve uma nova execução integral dos testes históricos. A referência inteira foi reproduzida no código-fonte e no wheel.

Nos 26 controles pareados concluídos, houve concordância exata; as células reportadas totalizaram 397 (equacional) e 500 (local), com 120 polinômios de projeção em ambas. Um 27º controle foi inconclusivo na equacional e concluído na local. Nos controles separáveis, observaram-se reduções de 20 para 5 e de 11 para 1 célula. Na obstrução coletiva, a localização aumentou o total de 117 para 205 células. Não há ganho agregado de eficiência neste conjunto; a localização é vantajosa em estruturas específicas. Consulte `release/artifacts/reports/local_cad_validation.json` e `release/artifacts/reports/local_cad_statistics.json`.
