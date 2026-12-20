# Núcleo geral de MOBS 1.0.1

## 1. Contrato matemático

Históricos/contextos I, saídas X, matriz estocástica K, alvo escalar g_i e escala s_i>0. L_i(a)=sum_x K_ix |a_x-g_i|/s_i. O risco S_J=min_a max_{i in J}L_i(a). O perfil O_k=max_{1<=|J|<=k} S_J; excesso coletivo S_I-O_2; ordem crítica kappa=min{k:O_k=S_I}. D(lambda) é soma de mínimos de Bayes por saída e U(a) é maior risco do decodificador. D<=S<=U. Aritmética racional verifica os limites, independentemente da proposta numérica. Quando D<U, preservar intervalo. O suporte de um prior ótimo testemunha o risco global, mas não necessariamente tem cardinalidade mínima.

Para perda absoluta escalar, O_k >= (k-1)/(l-1) O_l para 2<=k<=l<=n. O programa verifica as consequências quando as cotas fecham; não substitui as provas. Em perfil completo, cada ordem recebe [max D_J,max U_J]. Kappa_delta recebe intervalo: primeiro k cujo limite superior pode alcançar D_global-delta, e primeiro k cujo limite inferior alcança U_global-delta (n como limite superior trivial). A ordem exata só é exibida quando todo perfil fecha. O risco global pode ser computado sem perfil.

## 2. Tempo e fases

Cada fase t tem K_t sobre o mesmo alfabeto, com mesmos alvos e escalas. B(T)=min_a max_t(R_t(a)-S_t). Localmente D_t<=S_t<=U_t. Resolver dois problemas deslocados com offsets U_t e D_t produz, respectivamente, limite inferior e superior para B. Cada deslocado tem certificado D'=D(lambda)-sum lambda_i offset_i, U'=max_i(L_i(a)-offset_i). Clamp inferior de B a zero. Isso continua válido quando os LPs locais não fecham. Um decodificador compartilhado tem significado somente quando saídas estão semanticamente alinhadas.

## 3. Capacidade compartilhada e multifuncional

Um codificador estocástico E comum às fases induz K_t E; calcular para cada função separadamente, tomar máximo dos riscos locais e dos B. D(K,E) é a maior degradação local. Uma candidata é admissível se limites superiores provam D<=alpha e max S_cod<=beta; excluída se limites inferiores contradizem; caso contrário inconclusiva. B_cod+D>=B_orig. A cota universal para qualquer codificador admissível é max(0,max_phi B_orig,phi-alpha), usando limites inferiores. Cada orçamento b limita estados a 2^b. O melhor catálogo tem limite inferior mínimo dos candidatos não excluídos e limite superior mínimo dos comprovadamente admissíveis. Null denota ausência do limite correspondente na lista; não implica inviabilidade global. Um limite superior do catálogo é também limite superior global quando há candidata admissível. A comparação de dois catálogos não demonstra separação global sem cota global suficiente. Não confundir dimensão de ação com estados de código.

## 4. Discordância e amostragem

Para tau>=0: discordância se O_2<=tau<S_I. Com intervalos, certificar se U_2<=tau<D_I; excluir se D_2>tau ou U_I<=tau; caso contrário, inconclusivo. Excesso [max(0,D_I-U_2),U_I-D_2]. O controle abstrato compara dois kernels com risco pareado 1/3 e riscos globais 1/3 e 1/2. Para tau=2/5, apenas o segundo certifica discordância.

TV_i entre linha empírica e população, com perda limitada ao intervalo dos alvos, implica eta=max_i((g_max-g_min)/s_i * TV_i). O risco de cada subfamília varia no máximo eta; o excesso, 2 eta. O limite de confiança simultâneo deriva da união sobre linhas e subconjuntos de um alfabeto fixo, com Hoeffding unilateral. Seja b o menor inteiro com 2^b>=n/alpha; raio por linha min(1,sqrt((m+b)/(2N_i))), arredondado para cima a 10^-9. Usa ln 2<=1. Metadados de iid/alvo fixo são hipóteses, não fatos comprovados pelo certificado. Uma cota de risco robusta pode permanecer larga mesmo com gap de otimização zero.

## 5. Otimização e transferência

Priors de outras representações continuam viáveis quando os históricos e escalas estão alinhados. D>=incumbente U permite descartar uma candidata sem perder a possibilidade de obter um mínimo (empates podem ser descartados). O benchmark screen resolve candidatos descartados posteriormente apenas como referência independente de auditoria. Catalog seleciona por U em desenvolvimento e avalia a ação congelada no teste. A mesma coluna deve ter a mesma semântica entre desenvolvimento e teste.

## 6. Contrato JSON de entrada

`jobs` é um objeto com IDs de trabalhos e objetos de parâmetros. Tipos numéricos: inteiro ou string racional/decimal, preferir strings para frações. Todos os alfabetos são posicionais. Exemplos:

| kind | campos obrigatórios | opcionais |
| --- | --- | --- |
| audit | K, g | s, mode (global/pairs/full), threshold, epsilon, tol |
| temporal | phases (lista de matrizes), g | s |
| capacity | phases, functions (lista de vetores g), encoders (nome -> E) | alpha, beta |
| sampling | counts (inteiros), g | s, alpha, mode, threshold |
| catalog | development, test (nome -> [K,g,s]) | — |
| screen | candidates (nome -> K), g | s |

`epsilon` em audit é uma cota de perturbação de risco externamente justificada; não é calculada do kernel automaticamente. `alpha` em capacity é tolerância de degradação; em sampling é probabilidade de falha do intervalo. `tol` é tolerância da ordem crítica aproximada, não limiar de discordância. Os campos têm significados diferentes.

## 7. Separação de níveis científicos

Teorema sob hipóteses; certificado da instância; resultado de teste congelado; inferência externa; uso operacional. Não substituir um nível pelo outro. Este release unifica o modelo e os certificados computacionais e executa controles sintéticos.

## Extensão 1.2.0
Perdas vetoriais convexas poliédricas, normas racionais, certificados de facetas, decomposição balanceada e envelopes hipergáficos: ver `ITERACAO_2.md`. Os contratos anteriores permanecem válidos.
