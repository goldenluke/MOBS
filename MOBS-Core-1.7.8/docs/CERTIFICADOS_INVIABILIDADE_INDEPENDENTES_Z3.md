# Certificados de inviabilidade independentes do Z3

## 1. Objetivo e contrato

O MOBS distingue uma afirmação de inviabilidade produzida por um solucionador de uma prova verificável dessa afirmação. Esta extensão acrescenta duas rotas independentes do motor Z3: identidades polinomiais racionais verificadas coeficiente a coeficiente e reprodução da CAD própria da versão anterior. A primeira rota não precisa de NumPy, SciPy, SymPy, Z3 ou de uma decisão algébrica externa para verificar a prova. A segunda utiliza SymPy para operações algébricas elementares e reconstitui a CAD; não é uma prova formal em Lean. Os trabalhos históricos que utilizavam Z3 permanecem inalterados.

As entradas são fórmulas polinomiais com coeficientes racionais, usando o formato de `mobs.exact_real_contract`: polinômios esparsos, relações eq/ne/ge/gt/le/lt, conectivos true/false/not/and/or/implies e prefixo fechado de quantificadores. A ausência de prefixo significa quantificação existencial de todas as variáveis reais. O domínio não é implicitamente limitado a [0,1]; inclua as restrições apropriadas. Não se pressupõe convexidade, compacidade nem existência de testemunhas racionais.

## 2. Teorema de refutação algébrica

Seja S = {x : g_i(x) >= 0, h_j(x) = 0}. Uma identidade de Positivstellensatz

    -1 = sum_k a_k s_k(x)^2 prod_{i in I_k} g_i(x)
         + sum_j q_j(x) h_j(x),     a_k >= 0

é um certificado de que S é vazio. Todos os polinômios e pesos fornecidos são racionais. A primeira soma é não negativa em S e a segunda é nula; avaliar em qualquer ponto de S implicaria -1 >= 0. As listas de fatores podem conter índices repetidos, o que continua válido. Produtos livres de quadrados bastam para o preordenamento completo, porque potências pares podem ser absorvidas nos quadrados. Os pesos racionais não negativos representam elementos não negativos do corpo base; também podem ser decompostos em somas de quadrados racionais.

A existência de uma identidade desse tipo para conjuntos semialgébricos básicos vazios é a alternativa algébrica de Krivine–Stengle. Sobre Q, a versão de preordenamento em anéis implica a alternativa: se -1 não pertence ao preordenamento no quociente pelo ideal, existe uma ordenação em um corpo residual; passando ao seu fecho real obtemos uma solução das restrições. Pela transferência em corpos reais fechados, a existência dessa solução é equivalente à existência sobre R. Isso contradiz a hipótese de vazio. Assim, a prova pode ser racional, mesmo se o domínio envolve pontos algébricos irracionais. O teorema não fornece um limite prático de grau ou tamanho.

Caso linear (Farkas): basta uma combinação não negativa de desigualdades afins e uma combinação livre das igualdades afins, quando a classe linear fechada é inviável. Caso algébrico puro: se o ideal contém 1, a identidade de Nullstellensatz basta; no caso real, somas de quadrados permitem refutar sistemas que ainda possuem soluções complexas. Exemplo x^2+1=0: -1=x^2-(x^2+1).

## 3. Relações estritas e desigualdades de não igualdade

O compilador reconstrói todas as restrições originais. Relações <= e < são transformadas por troca de sinal. Para cada g>0 introduz uma variável real nova s com g*s^2-1=0. A equivalência existencial é exata: se g>0, s=1/sqrt(g); se g*s^2=1, g>0. Para g!=0 introduz s com g*s-1=0. Cada ocorrência recebe uma variável distinta. Isso evita substituir estrito por não estrito ou adotar epsilon arbitrário. Por exemplo, x>0, -x>=0: h=x*s^2-1, g=-x, e -1=s^2*g+h.

## 4. Fórmulas booleanas, cobertura e quantificadores

Para prefixo inteiramente existencial, o compilador transforma a matriz booleana em forma normal disjuntiva (DNF), empurrando negações para as relações atômicas e distribuindo conjunções. Uma refutação exige uma identidade válida para cada ramo, na ordem reconstruída pelo verificador. Um ramo não refutado impede concluir que a fórmula é falsa. A disjunção vazia é falsa; a conjunção vazia é verdadeira.

Para prefixo inteiramente universal, aplica-se o procedimento à negação da matriz. Refutar todos os contraexemplos certifica a validade universal. Uma testemunha racional verifica a verdade de uma fórmula existencial ou refuta uma fórmula universal, avaliando a matriz original em aritmética exata.

Para alternância de quantificadores, não se pode simplesmente transformar todos os quantificadores em existenciais, nem escolher uma testemunha que ignore sua dependência. A rota `cad` recompõe a fórmula fechada, verifica a correspondência de todos os quantificadores e reexecuta a decomposição cilíndrica da versão anterior. O resultado pode ser verdadeiro, falso ou `unknown` se houver limite de recursos. A prova CAD é reprodução algorítmica com SymPy, e não uma identidade SOS portátil. Uma decisão de inviabilidade não é inferida de `unknown`.

## 5. Certificados de Gram

Uma soma de quadrados pode ser fornecida na forma b(x)^T M b(x), com matriz racional simétrica M semidefinida positiva. O verificador realiza complementos de Schur racionais: para pivô positivo v, atualiza o bloco remanescente por S <- S - uu^T/v. Pivô negativo é rejeitado. Pivô zero exige que toda a parte remanescente da linha seja zero; caso contrário o formulário é indefinido. Por indução, esse critério é equivalente a M ser PSD. Não se utilizam autovalores aproximados. O polinômio é expandido exatamente e participa da mesma identidade. Exemplo (x+y)^2+1=0 usa M=[[1,1],[1,1]], b=(x,y), e multiplicador de igualdade -1.

Formato de prova por ramo:

    {"sos": [{"weight": "1/2", "square": <polinômio>, "factors": [0,2]}],
     "gram": [{"gram": {"basis": [<polinômio>, ...], "matrix": [[...], ...]}, "factors": []}],
     "ideal": [{"index": 0, "multiplier": <polinômio>}]}

Os índices referem-se às listas G e H reconstruídas após normalização. `gram`, `sos` e `ideal` devem estar presentes mesmo se vazios. Uma prova não é aceita com identidade aproximada, peso negativo, Gram indefinida, índice inválido ou ramo omitido.

## 6. Descoberta de certificados

O gerador enumera graus crescentes. Para cada grau D, inclui múltiplos monomiais positivos e negativos das igualdades e produtos de desigualdades multiplicados por quadrados de polinômios de grau admissível. O dicionário padrão contém monômios e somas/diferenças de dois monômios; `square_height` e `square_terms` ampliam o conjunto de quadrados inteiros primitivos. A identidade procurada transforma-se no sistema de equações C*w=-e_0, w>=0. Cada coluna representa uma contribuição polinomial; e_0 é o coeficiente constante.

`search='numeric'` usa programação linear HiGHS via SciPy para propor o suporte. A solução racional é reconstruída sobre as colunas propostas por eliminação de Gauss–Jordan, com variáveis livres fixadas em zero. Só são aceitos pesos não negativos e a identidade exata. O resultado numérico de inviabilidade do LP auxiliar nunca é utilizado como prova da factibilidade do problema original.

`search='rational'` enumera suportes de até min(número de linhas, número de colunas) colunas, resolvendo cada sistema por Gauss–Jordan racional. Se C*w=b,w>=0 é factível, há uma solução com suporte linearmente independente: caso contrário uma dependência linear permite deslocar os pesos mantendo o vetor b e eliminar uma coluna. Portanto, sem limite de bases, a busca é completa para o dicionário finito. O limite de bases pode interrompê-la. Essa rota não importa SciPy nem NumPy.

Em teoria, uma enumeração justa de graus, alturas, tamanhos de suporte e orçamentos de busca contém cada certificado racional finito de Positivstellensatz: multiplicadores de igualdades são combinações de monômios e quadrados racionais podem ser convertidos em quadrados inteiros primitivos com peso racional positivo. Logo, sem os limites computacionais e com enumeração justa, existe uma semidecisão construtiva de toda inviabilidade existencial racional. A implementação atual tem limites fixos e não promete descobrir todas as provas; nem a busca numérica nem a busca limitada de bases constitui um procedimento universal. A rota CAD complementa a busca.

## 7. Limites de otimização e perfis

Para certificar inf_D f >= b, basta refutar D AND f<b. Para sup_D f <= b, refuta-se D AND f>b. Com `strict=True`, refuta-se também a igualdade, o que garante desigualdade estrita em cada ponto factível (não necessariamente uma distância uniforme do extremo). A afirmação é condicional à factibilidade; um domínio vazio satisfaz a desigualdade universal de forma vacuamente verdadeira, não demonstra que existe um ótimo. O certificado de inviabilidade de uma região melhor deve ser combinado com uma prova de atingimento ou de aproximação para certificar um extremo exato.

Um limite algébrico é representado por {"polynomial": [...], "root": k}, com coeficientes em ordem crescente e índice de raiz real distinta. O verificador calcula por Sturm um intervalo racional isolante, introduz uma coordenada b, exige p(b)=0 e b dentro do intervalo, e refuta a violação. Raízes racionais identificadas pontualmente são substituídas. Não se converte o limite em ponto decimal; o índice correto é parte do contrato. Exemplo: D={x>=0,x^2>=2}; a refutação de D AND x<sqrt(2) usa a CAD própria.

Para perfis, cada subfamília de restrições é examinada, conservando o domínio base. O nível k é `incompatible` se alguma subfamília de tamanho k é refutada; `compatible` se todas são factíveis; `unknown` nos demais casos. A ordem crítica é certificada somente se todos os níveis anteriores forem compatíveis. No controle de independência latente, h1=p-1/2, h2=q-1/2, h3=p*q; a identidade 2*h1+4*p*h2-4*h3=-1 refuta a família completa. As subfamílias menores possuem testemunhas racionais. O perfil é (compatível, compatível, incompatível). Para o problema quantitativo de tolerância, o programa encontrou uma identidade que refuta t<1/8 e certifica S>=1/8; isso é uma cota inferior racional, não a identificação exata de S=1-sqrt(3)/2.

A função `infeasibility_dynamic` recompila um modelo causal dinâmico finito, suas fontes fatoradas e suas restrições em polinômios pelo compilador anterior; o verificador realiza a mesma compilação e vincula a prova ao modelo, em vez de confiar em uma fórmula solta fornecida pelo usuário.

## 8. Interfaces e reprodução

```python
from mobs.infeasibility import infeasibility_certificate
from mobs.exact_real_contract import var, const, times, plus, atom
from mobs.verify import verify_job
x = var(1, 0)
job = infeasibility_certificate(1, atom(plus(times(x,x),const(1,1))),
                                method='identity', search='rational')
assert verify_job(job)['truth'] is False
```

Outras interfaces: `infeasibility_bound`, `infeasibility_profile`, `infeasibility_dynamic`. `method='identity'` não recorre à CAD; `method='cad'` utiliza somente CAD; `method='auto'` tenta testemunha racional, identidade e, se necessário e admissível, CAD. `certificate=` permite fornecer uma prova diretamente, sem busca. O verificador ignora qualquer afirmação numérica do proponente e reconstrói a conclusão.

```sh
python -m mobs run examples/infeasibility.json --out resultado.json
python -m mobs.verify resultado.json
python -S -m mobs.verify release/artifacts/reports/infeasibility_portable.json
python -m mobs.verify release/artifacts/reports/infeasibility_migration.json
python -m mobs.verify reference.json
sha256sum -c SHA256SUMS
```

O pacote portátil contém apenas trabalhos verificáveis por aritmética padrão do Python, inclusive perfis e compilação causal. O pacote de migração recompila os 11 trabalhos históricos de topo `exact_real_decision` sem tomar suas decisões anteriores como premissas. As estatísticas de migração são separadas e não são somadas à referência acumulada. A referência histórica integral ainda depende das bibliotecas exigidas pelas versões anteriores.

## 9. Limites e confiança

Até 32 variáveis originais, 64 após introdução de auxiliares, 128 ramos DNF, 128 átomos por ramo, matrizes Gram de ordem até 64 e 4096 termos de prova. A busca admite grau até 12, até 20.000 colunas, até 200.000 bases, altura de coeficientes inteiros até 4 e até 6 monômios em cada quadrado. A CAD conserva seus limites próprios (12 coordenadas e limites de projeção/levantamento). Entradas que excedem o contrato podem ser rejeitadas. Orçamentos de busca insuficientes produzem `unknown` se não existir outra prova decidida. Não há síntese geral de Gram por SDP; Gram fornecida é verificada exatamente. A parte racional não depende de Z3, mas depende da correção da implementação Python; não há formalização em um núcleo de prova independente. A migração cobre decisões de topo e não todos os subproblemas algébricos históricos. Não há reivindicação de prioridade científica nem validação externa.

## Referências

- Stengle, G. (1974). A Nullstellensatz and a Positivstellensatz in semialgebraic geometry. Mathematische Annalen 207, 87–97. DOI: 10.1007/BF01362149.
- Bochnak, J.; Coste, M.; Roy, M.-F. (1998). Real Algebraic Geometry. Springer.
- Parrilo, P. A. (2003). The Positivstellensatz. MIT course notes: https://www.mit.edu/~parrilo/ecc03_course/06_positivstellensatz.pdf
- Blekherman, G.; Parrilo, P. A.; Thomas, R. R. (eds.) (2013). Semidefinite Optimization and Convex Algebraic Geometry. SIAM.
- Collins, G. E. (1975). Quantifier elimination for real closed fields by cylindrical algebraic decomposition. LNCS 33.
