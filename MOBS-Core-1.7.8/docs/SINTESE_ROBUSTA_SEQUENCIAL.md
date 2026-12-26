# Síntese robusta sequencial — MOBS Core 1.6.64

## Contrato e objetivo

Cada cenário físico i tem um catálogo não vazio de modelos conjuntos (K,l). K é uma distribuição racional sobre um alfabeto finito comum de vetores completos de respostas às consultas; l é um vetor não negativo de perdas terminais esperadas, uma por algoritmo. Um modelo é escolhido pela natureza antes de a política aleatorizar e permanece fixo até a decisão terminal. As respostas podem ser correlacionadas entre consultas: K é a lei conjunta, não um produto de marginais. A perda terminal esperada depende somente de cenário, modelo e ação, não da resposta condicional. As consultas são slots utilizados no máximo uma vez (repetições exigem slots distintos); custos não negativos e orçamento rígido por trajetória. Não há transição do estado subjacente induzida pela consulta ou pelo algoritmo.

Para cada árvore determinística T, cada vetor completo y determina uma trajetória, uma ação a_T(y) e um custo c_T(y) <= B. A perda no modelo h do cenário i é

    M[(i,h),T] = sum_y K[i,h](y) [d_l(a_T(y)) + eta*c_T(y)]
    d_l(a) = l[a] - min_b l[b]    (regret=True)
    d_l(a) = l[a]                 (regret=False).

Uma distribuição p sobre árvores é uma política aleatorizada comum, não uma família de políticas com acesso à identidade do modelo. Toda regra sequencial aleatorizada neste contrato finito pode ser representada por uma distribuição sobre árvores determinísticas (sortear previamente sua aleatoriedade). Uma árvore que consulta uma resposta constante no suporte da união dos modelos pode omitir essa consulta sem aumento do custo ou violação de orçamento. Vetores de perda idênticos podem ser representados por uma só árvore. Essas duas reduções não alteram o valor ótimo, embora possam descartar políticas equivalentes.

## Teorema 1 — catálogo finito e certificado

A síntese equivale ao jogo matricial `min_{p in simplex} max_(i,h) (M p)[i,h]`. O dual é `max_{lambda in simplex} min_T sum_(i,h) lambda[i,h] M[(i,h),T]`. Compacidade e bilinearidade dão igualdade minimax. Cada p e lambda viáveis fornecem limites U e D com D <= V <= U. O solucionador numérico somente propõe as duas distribuições; a verificação racional reconstrói o catálogo de árvores, recalcula M, verifica as distribuições e todos os campos derivados. Fechamento exato somente quando D=U; caso contrário, a saída é um intervalo. O identificador [i,h] é a posição de um modelo, não uma variável observada pela política.

## Teorema 2 — caixa contínua produto

Por cenário, admita K em `{p: sum p=1, K_lower <= p <= K_upper}`, e l em `[loss_lower, loss_upper]`, variando independentemente. O conjunto do kernel é um politopo: em um vértice, no máximo uma coordenada não está em um extremo, pois duas coordenadas estritamente interiores admitem perturbações opostas que preservam a soma. Enumerar uma coordenada livre e todos os extremos das demais, descartar inviáveis e deduplicar produz todos os vértices. Para qualquer política fixa e l fixo, a perda esperada é linear em K, logo o supremo ocorre em um vértice.

Para qualquer K e política, escreva p_a = P(ação terminal=a) e C = custo esperado. No caso de regret,

    sup_l [sum_a p_a l_a - min_b l_b + eta*C]
      = max_b sup_l [sum_a (p_a - 1[a=b]) l_a + eta*C].

Como p_a >= 0 e p_b <= 1, para cada b basta tomar l_b em seu extremo inferior e todos os demais em seus extremos superiores. Portanto bastam q vetores de perda por vértice do kernel (ou menos após deduplicação). Para perda absoluta, basta o vetor superior. A redução é exata para todas as políticas, logo preserva também a minimização. Este resultado não justifica usar apenas os pares de vértices de um conjunto conjunto acoplado arbitrário de (K,l): a expressão é bilinear em K e l para cada ação comparadora e pode ter máximo no interior de um segmento acoplado. Catálogos conjuntos finitos, por sua vez, são tratados sem relaxar o acoplamento.

## Teorema 3 — garantia estatística para a política robusta

Com n cenários, m respostas conjuntas e q ações, utilizam-se amostras categóricas iid por cenário para K e amostras iid limitadas em [0,L] por cenário/ação para as perdas esperadas. Os tamanhos amostrais e os estratos são fixados antes da coleta. Não se exige independência entre estratos. A lei categórica conjunta deve ser medida como tal, não inferida por multiplicação de frequências marginais. A expectativa terminal é assumida invariante às respostas condicionada a cenário/modelo.

Escolhe-se inteiro h tal que 2*n*(m+q)/2^h <= alpha. Para N observações normalizadas em [0,1], o raio é ceil(grid*sqrt(h/(2*N)))/grid, limitado a 1. Hoeffding e união dão cobertura simultânea de pelo menos 1-alpha. O cálculo inteiro evita arredondamento para baixo. A interseção com o simplex fornece uma caixa de kernel não vazia; a caixa de perdas é intersectada com [0,L].

No evento de cobertura, a política robusta sintetizada dos próprios dados tem risco verdadeiro <= U_rob, pois o modelo verdadeiro está no conjunto simultâneo. Não é necessário um teste independente para esta garantia matemática condicional; a hipótese de amostragem é indispensável. Ela não é garantia de generalização para cenários novos, de cobertura sob parada opcional, nem de superioridade empírica em CAD.

O risco ótimo verdadeiro também recebe limite inferior. Para cenário i, sejam t_i = min(1, (1/2)*sum_y max(Khat_y-Klo_y,Khi_y-Khat_y)) e delta_i = max_a max(lhat_a-llo_a,lhi_a-lhat_a). Para toda política viável, a mudança de kernel é limitada por t_i*(L+eta*B) via variação total; a mudança de regret terminal é limitada por 2*delta_i (ou delta_i para perda absoluta). Assim, com E=max_i [t_i*(L+eta*B)+2*delta_i], o valor ótimo verdadeiro pertence a [max(0,D_nom-E), U_rob]. O preço da incerteza (diferença entre valores robusto e nominal estimado) pertence a [max(0,D_rob-U_nom), U_rob-D_nom]. O preço não é um intervalo de confiança para a diferença entre o ótimo robusto e o ótimo verdadeiro.

## API

```python
from mobs.selection_robust_sequential import (
    robust_acquisition, verify_robust_acquisition,
    robust_box_acquisition, verify_robust_box_acquisition,
    robust_confidence_acquisition, verify_robust_confidence_acquisition,
    simplex_box_vertices, box_models, confidence_boxes,
)

outcomes = [[0], [1]]
models = [
    [{'kernel': ['3/4','1/4'], 'losses': [0,1]},
     {'kernel': ['1/4','3/4'], 'losses': [0,1]}],
    [{'kernel': ['1/4','3/4'], 'losses': [1,0]},
     {'kernel': ['3/4','1/4'], 'losses': [1,0]}],
]
r = robust_acquisition(outcomes, models, [0], budget=0)
assert r['certificate']['exact']
verify_robust_acquisition(outcomes, models, [0], r, budget=0)
```

Parâmetros: `eta=1`, `regret=True`, `max_trees=20000`, `max_models=10000`; limites de enumeração são rejeições explícitas, nunca truncamento silencioso. O módulo usa a enumeração já existente em `selection_sequential` e seu limite d<=12. Na modalidade caixa, cada objeto em `boxes` tem `kernel_lower`, `kernel_upper`, `loss_lower`, `loss_upper`. Na modalidade estatística, `counts[i][y]` são contagens da resposta conjunta e `samples[i][a]` é a lista de perdas terminais observadas (racionais e limitadas por `bound`). Os campos `support`, `nature_support` e `worst_models` registram, respectivamente, árvores com massa, modelos com massa dual e modelos ativos na cota superior.

CLI: `python -m mobs.cli selection examples/robust_sequential.json --out /tmp/robust.json` e `python -S -m mobs.verify /tmp/robust.json`. Para reproduzir todos os 11 controles novos, executar `python -m tools.robust_sequential_controls` em cópia sem o arquivo de saída preexistente. O wheel pode ser usado como PYTHONPATH fora da raiz de código-fonte.

## Controles sintéticos e fronteiras

Risco nominal 1/4, sinal de orientação desconhecida 1/2, caixas simultâneas 1/3, custo de aquisição 3/8, orçamento zero 1/2, repetição perfeitamente correlacionada 1/4, perda incerta 1/2 e perda absoluta robusta 2. Controle adaptativo com três consultas possíveis e duas permitidas: custo total minimax 2, com segunda consulta dependente da primeira; perdas alternativas 50 e 100. Em amostras sintéticas com 4000 observações de kernel e 1000 por ação/cenário, limite robusto 709/2500 e intervalo do ótimo verdadeiro [411/5000,709/2500] a 95%; com uma observação por ação, [0,1/2]. Todos são controles de contrato, não resultados em CAD real. A síntese não muda o verificador CAD nem se conecta automaticamente ao portfólio; oferece políticas candidatas para integração futura.

Não são resolvidos conjuntos contínuos acoplados gerais, natureza adaptativa a cada consulta, ações que modificam o estado, dependência da perda terminal em respostas observadas, horizonte infinito, parada estatística adaptativa, ou orçamento global de tempo/memória CAD. Complexidade potencialmente exponencial na enumeração de árvores e vértices. Certificação racional é do jogo declarado, não dos mecanismos reais; ainda não há validação prospectiva externa independente.

## Auditoria cruzada adicional

`tools/robust_sequential_crosscheck.py` usa um enumerador exaustivo separado de árvores binárias, sem as reduções do enumerador de produção, e para caixas binárias enumera todos os extremos das perdas. Os 48 casos sintéticos com semente 164 fecharam em igualdade racional e concordaram com o módulo de produção. O gerador de árvores e a avaliação dos caminhos são distintos, mas o proponente LP e o verificador matricial racional são compartilhados; não é uma avaliação externa independente.
