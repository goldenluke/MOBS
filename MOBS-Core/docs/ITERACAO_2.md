# Iteração 02 — geometria convexa vetorial (MOBS 1.2.0)

## Contrato
K é estocástico finito; g_i em Q^r; s_i>0. A perda normalizada é L_i(a)=sum_v K_iv f_i(a_v)/s_i, onde
f_i(x)=max_h [u_ih·(x-g_i)+b_ih], com coeficientes racionais, b_ih<=0 e uma faceta identicamente zero. Assim f_i>=0 e f_i(g_i)=0. O domínio das ações é R^r, sem impor caixa coordenada (que não é justificável para toda perda poliédrica). O risco global e o perfil são definidos como na versão escalar. A classe admite normas L1, Linf e normas poliédricas customizadas max_j |u_j·(x-g_i)| com direções que geram R^r, bem como perdas assimétricas, dobradiças e seminormas por linha. Não implementa a norma euclidiana exata, perdas suaves gerais ou otimização não convexa.

## LP e prova racional
Para cada (i,v) com K_iv>0, introduza d_iv e imponha d_iv>=u_ih·(a_v-g_i)+b_ih para toda faceta h. Minimize t, com sum_v K_iv d_iv/s_i<=t para toda linha. A faceta zero implica d_iv>=0. O problema é viável e limitado inferiormente, logo um ótimo de LP existe. Um certificado fornece a, p no simplex e z_ivh>=0, com

- sum_h z_ivh = p_i K_iv/s_i;
- sum_i,h z_ivh u_ih = 0 para cada v.

Então D=sum_ivh z_ivh (b_ih-u_ih·g_i) <= S <= U=max_i L_i(a). De fato, o máximo de facetas majoriza a média ponderada por z; o termo em a cancela por balanceamento; a média por p não supera o máximo. Igualdade D=U prova ótimo e complementaridade. O solver usa HiGHS e tenta reconstruir propostas racionais; o verificador recalcula todos os valores e equações sem solver. Se nenhuma reconstrução dual for viável, usa a faceta zero com prior uniforme (D=0); nunca aceita balanço aproximado. Não há garantia de fechar gap em todo problema. O núcleo LP usa ponto flutuante apenas como proponente e pode falhar em entradas mal escaladas.

## Decomposição certificada
Para cada coluna, w_i=sum_h z_ivh e h_i=sum_h z_ivh u_ih/w_i quando w_i>0. Os h_i são subgradientes em a_v quando D=U, pois todas as facetas com peso positivo são ativas. A soma w_i h_i=0. Seja q_v=rank{h_i}; o politopo de pesos não negativos de massa 1 com média h zero tem vértices com suporte <=q_v+1<=r+1. O algoritmo de eliminação racional encontra uma dependência entre (1,h_i), move os pesos até zerar uma coordenada e extrai uma parcela proporcional, repetindo até esgotar a massa original. Distribui cada parcela de w_i pelas facetas na mesma proporção. Para cada componente, o balanceamento mantém seu valor c=sum z(b-u·g), não negativo por complementaridade com a ação comum. O verificador não repete a eliminação: verifica conservação de cada peso z, balanceamento, valor, não negatividade e suporte pelo posto local recomputado por eliminação de Gauss. Componentes de peso zero são conservadas no certificado, mas omitidas das densidades.

## Envelope hipergáfico e lei binomial
Para um prior p ótimo de uma subfamília, agregue os c positivos pelo suporte T, formando W_T. Para todo subconjunto A de seu suporte, a parte interna do dual continua viável depois de completar a massa ausente por facetas zero e dividir por p(A). Portanto B(p|A)>=sum_{T⊆A} W_T/p(A). Essa densidade é <=O_|A|; a densidade de todo o suporte atinge o valor de Bayes original. Escolher um prior ótimo de cada ordem e tomar o máximo dos hipergrafos reproduz exatamente o perfil. O verificador enumera todas as restrições e verifica a identidade. O envelope é uma família finita de hipergrafos, não necessariamente um único hipergrafo.

Para h=|supp p|>k, escolher uniformemente A de tamanho k. A massa esperada é k/h e uma hiperaresta de tamanho d sobrevive com probabilidade C(k,d)/C(h,d). Logo

O_k >= sum_T W_T C(k-1,|T|-1)/C(h-1,|T|-1),

usando zero quando |T|>k. Para k>=h, o valor completo é testemunhado. Em particular, se p atinge O_l e h<=l, para r+1<=k<=l,

O_k >= C(k-1,r)/C(l-1,r) O_l.

A cota adaptativa por tamanho efetivo é computada de cada decomposição, e o posto local é conferido. Para L1, que é separável por coordenadas, o argumento escalar aplica-se a cada contribuição coordenada e fornece a lei mais forte (k-1)/(l-1) para k>=2, também testada quando o contrato de facetas é reconhecido. Para perdas gerais não separáveis, essa lei escalar não é universal.

## Realização de hipergrafos uniformes ponderados
Dado um hipergrafo (r+1)-uniforme com pesos de aresta c_T>=0 e vértices w_i>0, use índices distintos i=0,...,n-1, a ação x como coeficientes de um polinômio de grau <r, u_i=(1,i,...,i^(r-1)), alvo g_i=(i^r,0,...,0), perda f_i(x)=|u_i·x-i^r|. Para T de tamanho r+1, defina b_i^T=1/prod_{j∈T,j≠i}(i-j). A diferença dividida dá sum b_i^T u_i=0 e sum b_i^T i^r=1. Uma saída por hiperaresta tem massas K_iT=c_T|b_i^T|/B, com B>=1 e B>=máxima soma incidente, e escalas s_i=w_i/B. Complete as linhas com uma saída privada. Para uma aresta, qualquer residual e_i satisfaz sum b_i^T e_i=-1; pode-se concentrar o residual em qualquer i (interpolação dos demais r pontos). Portanto sua contribuição de Bayes é c_T min_{i∈T}(p_i/w_i). Uma aresta incompleta é interpolável e não contribui. Pela integração em camadas dos conjuntos de nível de p_i/w_i, a soma dessas contribuições é uma média ponderada das densidades sum_{T⊆A}c_T/sum_{i∈A}w_i. O prior proporcional a w_i no melhor A atinge a densidade. Assim O_k é exatamente o máximo dessas densidades para |A|<=k.

A construção usa perdas poliédricas por histórico (seminormas de avaliação), não demonstra optimalidade da constante para toda norma comum particular. O verificador reconstrói o kernel, as escalas e as perdas a partir do hipergrafo e calcula a densidade por enumeração independente dos LPs. Para hipergrafo completo com pesos unitários, O_k=C(k-1,r)/(r+1), inclusive zero para k<=r. Isso satura a lei simultaneamente. A realização suporta hipergrafos uniformes; tamanhos mistos são permitidos no envelope, mas a realização inversa geral de hipergrafos mistos não foi implementada.

## Resultados e regressão
50 trabalhos (38 anteriores, 12 novos); 711 certificados primários D=U (435 anteriores e 276 vetoriais); 50 testes (34 anteriores e 16 novos). Nos novos trabalhos: 299 componentes verificadas, 146 cotas adaptativas, 16 desigualdades binomiais e 3 separáveis; 25 níveis confrontados com densidades exatas (5 hipergrafos). Quatro completos extremais em dimensões 1–4; um hipergrafo ponderado não uniforme nos pesos; três normas; uma perda de dobradiça; três kernels pseudoaleatórios Linf com semente 1200. Essas são verificações de instâncias abstratas, não prova universal por amostragem nem evidência externa. As provas acima e no tratado fundamentam as propriedades universais.

## Escopo da interface
`vector`: K,g vetorial; s opcional; norm=l1/linf/polyhedral; directions para polyhedral; ou facets por histórico (cada faceta [u,b]); mode=global/full; threshold. `hypergraph`: n,r,edges (lista [T,c] com índices ordenados e únicos), vertex_weights opcional. Dimensão r<=8; L1 r<=6; até 65 facetas por linha; até 100000 incidências positivas linha/coluna/faceta; limites anteriores de K preservados. Perfil completo n<=10. O modo global não gera envelope. Em caso de intervalo em alguma subfamília, reporta intervalos e testes binomiais confirmados/inconclusivos, sem alegar envelope exato. As interfaces escalares, temporais, estatísticas e de aquisição anteriores permanecem escalares; esta versão não estende automaticamente todos os módulos ao caso vetorial.
