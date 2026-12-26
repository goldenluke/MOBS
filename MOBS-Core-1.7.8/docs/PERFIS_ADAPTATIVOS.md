# MOBS 1.6.4 — Perfis cardinais adaptativos completos

## 1. Contrato

O cenário i é uma distribuição inicial sobre o mesmo espaço de estados ocultos X. Todos os cenários partilham a árvore ou o processo, os alvos, as escalas, os custos e as regras de admissibilidade estrutural. Restringir a J retém somente as distribuições iniciais de J (e as restrições de custo esperado correspondentes); não remove estados ocultos, resultados de probabilidade zero, ações ou caminhos. Em particular, estados inicialmente ausentes podem ser alcançados mais tarde. Um problema estático pode ser embutido por `lift_static` com transições identidade.

Seja R_i(pi) a perda esperada terminal (eventualmente mais penalização de custo), ou a perda acumulada descontada. Para custo esperado isolado, considere C_i(pi)<=B_i para cada i de J. Defina V(J)=inf_pi max_{i in J} R_i(pi) no espaço admissível correspondente a J. Por convenção V(J)=+infinito se este espaço é vazio. Perfil A_k=max_{0<|J|<=k} V(J). Para sequência fixa use F(J) e F_k, com mistura privada de sequências admissíveis e decodificação condicionada às observações. Esta comparação está disponível para o modelo finito `dynamic` com orçamento rígido, não para o custo esperado ou infinito.

Se J está contido em H, uma política admissível em H também é admissível em J; logo V(J)<=V(H). Assim o máximo por cardinalidade <=k equivale a exatamente k. Não se exige V({i})=0: o alvo pode mudar após a observação, ou o próprio cenário pode ser uma mistura inicial. As cotas de cada subproblema podem ser transferidas por inclusão: L(J)=max_{H subset J} D(H) e U'(J)=min_{H superset J} U(H). Um certificado de inviabilidade de H implica inviabilidade de qualquer superconjunto. Limite inferior de um perfil é o máximo dos limites inferiores; limite superior é o máximo dos superiores. Se algum candidato está provadamente inviável, o nível é +infinito; se há candidato sem incumbente mas não provado inviável, o superior pode ser desconhecido. JSON usa status `infeasible` com `bounds:null` ou `unresolved` com `[D,null]`, respectivamente.

## 2. Ordens e decisões

Se o ótimo global é finito, kappa=min{k:A_k=A_n}; kappa_e=min{k:A_n-A_k<=e}. Dados intervalos [L_k,U_k], a menor ordem possível é o primeiro k com U_k>=L_n-e (U desconhecido tratado como infinito); a menor ordem garantida é o primeiro k com L_k>=U_n-e, ou n se nenhuma anterior satisfaz. A própria ordem n sempre atinge o global. Se não existe superior global certificado, não se atribui ordem crítica. Se o global é inviável, a ordem de inviabilidade recebe cota inferior do primeiro nível sem superior finito e cota superior do primeiro nível comprovadamente inviável. Inviabilidade não é tratada como risco numérico grande.

A ordem de ultrapassagem do limiar t é o primeiro k com A_k>t; n+1 denota que não ocorre ultrapassagem. Cotas possíveis e garantidas vêm dos superiores e inferiores, respectivamente. A discordância pareado/global é certificada se A_2<=t<A_n (para n>=2), inclusive quando o global é inviável. Para n<=2 é impossível. Reportam-se ainda os intervalos dos excessos A_n-A_1 e A_n-A_min(2,n), quando definidos. Testemunhas `lower_witnesses` alcançam a cota inferior do nível; não são necessariamente maximizadores reais se o intervalo não fechou.

## 3. Prêmio de adaptatividade

Para o mesmo J e orçamento, A(J)=F(J)-V(J)>=0 quando ambos factíveis. A diferença dos perfis por nível F_k-A_k também é não negativa; em geral não coincide com max_{|J|<=k} A(J), pois os maximizadores podem diferir. O programa retorna as três quantidades: `profile_gain`, `subfamily_gain` e `max_subfamily_gain`, com intervalos seguros. Se um ótimo é inviável, a diferença é deixada indefinida (`null`); nenhuma subtração de infinitos é feita. Quando um superior não é conhecido, a cota superior da diferença pode permanecer desconhecida. Para cotas finitas vale [max(0,D_F-U_V), U_F-D_V].

## 4. Testemunhas por suporte dual

Um prior lambda e, quando presentes, multiplicadores mu de custo produzem a cota inferior

D = inf_pi [sum_i lambda_i R_i(pi)+sum_i mu_i C_i(pi)] - sum_i mu_i B_i.

As avaliações de Bellman dos módulos anteriores computam o infimo no modelo finito; para desconto infinito computam uma cota inferior do mesmo. Se S=supp(lambda) union supp(mu), a mesma expressão (inclusive a cota de cauda, que depende do processo e das massas totais) é válida no problema restrito a S. O espaço estrutural de políticas não depende do conjunto de cenários, e os pesos excluídos são zero. Assim D(J) é também cota inferior de V(S). A prova de inviabilidade com lambda=0 e mu de soma 1 transfere-se igualmente a seu suporte. O verificador aplica a transferência e depois a monotonicidade. Se o certificado global é exato e finito, V(S)=V(I), de modo que kappa<=|S|. Este limite depende do testemunho, não garante suporte mínimo. Em horizonte infinito, um gap positivo não prova igualdade, mesmo que o suporte seja pequeno. Para sequência fixa o argumento vale porque as sequências admissíveis são definidas estruturalmente, não pela probabilidade dos cenários.

## 5. Contraexemplo à lei binomial estática sob otimização da aquisição

Para n=2q, considere n estados fixos distintos com alvos alternados 0,1 e escalas 1. Há q experimentos de custo 1, e orçamento 1. O experimento j torna indistinguíveis apenas os dois estados do par (2j,2j+1); distingue perfeitamente todos os outros. Parar sem aquisição é permitido. As probabilidades de observação são determinísticas. Para qualquer J próprio, um estado está ausente; escolha o experimento cujo par contém esse estado. Todos os estados em J ficam distinguíveis, portanto V(J)=0.

Para a família inteira, sob prior uniforme, cada experimento tem perda de Bayes 1/n: somente um par conflita, com pesos 1/n e alvos 0,1. Parar tem risco de Bayes 1/2>=1/n. Toda mistura dos experimentos também tem risco de Bayes >=1/n. Por outro lado, a política que escolhe cada experimento com probabilidade 1/q e estima 1/2 no par indistinguível apresenta perda (1/q)*(1/2)=1/n para cada estado. Portanto:

A_1=...=A_(n-1)=0, A_n=1/n, kappa=n.

A construção funciona sem dependência da segunda decisão a observações (há somente uma aquisição), e também no problema de sequência fixa aleatorizada. Assim a falha não é exclusiva da adaptatividade sequencial: decorre de otimizar a aquisição por subfamília. Não contradiz a lei estática para um kernel fixado. Se apenas um experimento é admissível, com transições identidade, sem penalização e com parada após a observação, o perfil se reduz ao problema estático de perda absoluta. Testado em n=3. Os casos n=4 e n=6 da família acima foram verificados integralmente.

## 6. Incompatibilidade de recursos

Dois estados pontuais, dois experimentos iniciais A,B de custo zero revelam o estado. Em A, somente o estado 1 obriga uma segunda aquisição de custo 1; em B, somente o estado 0 a obriga. O orçamento esperado é zero em ambos os cenários, e parada não é permitida antes de cumprir a aquisição obrigatória. Cada cenário sozinho escolhe a ação gratuita e recupera exatamente o estado. Na família completa, se A é selecionada com probabilidade p, os custos são (1-p,p). Não há p que zere ambos. Com mu=(1/2,1/2), a cota de inviabilidade é 1/2. Portanto A_1=0 e A_2=+infinito. A distinção entre inviabilidade e erro positivo é essencial.

## 7. Implementação e reprodução

`adaptive_profile(model,compare_open_loop=False,threshold=0,tol=0)` aceita `model.kind` em `dynamic`, `infinite`, `expected_cost`, `expected_discounted_cost`. O gerador executa os 2^n-1 subproblemas; o verificador confirma a cobertura exata e compara cada contrato ao modelo original com restrição apenas das distribuições iniciais e orçamentos. Verifica os certificados por Bellman racional e pelos verificadores herdados. Depois recompõe transferências, agregados, ordens e decisões. Não usa bibliotecas de otimização para verificar.

```python
from mobs.adaptive_profile import adaptive_profile
from mobs.profile_benchmark import collision
from mobs.verify import verify_job
job=adaptive_profile(dict(kind='dynamic',tree=collision(6),g=[0,1]*3,budget=1),compare_open_loop=True,threshold=0)
print(verify_job(job)['critical_order']) # [6,6]
```

`python -m mobs run examples/adaptive_profile.json --out perfil.json` e `python -S -m mobs.verify perfil.json`.

## 8. Referência e limites

12 trabalhos novos, 136 subfamílias (incluindo as dos modelos com restrição), 257 registros de certificado: 255 igualdades, um intervalo de horizonte infinito e uma prova dual de inviabilidade. Há 35 níveis adaptativos e 27 níveis de referência fixa; 11 transferências de suporte dual. Os 143 trabalhos anteriores e relatórios foram regenerados com igualdade dos objetos JSON. 219 testes aprovados (26 novos). Os resultados são controles abstratos, não experimentos independentes nem revisão externa. A prioridade bibliográfica não foi estabelecida.

Limite atual de oito cenários iniciais (255 subfamílias não vazias), além dos limites herdados dos módulos. Enumeração exponencial; não há garantia de fechar os gaps numéricos. Não implementa comparação de sequência fixa para modelos de custo esperado ou horizonte infinito. Não integra perda vetorial, incerteza sobre transições, custo médio, horizonte infinito sem desconto nem Lean. Cada subproblema reotimiza a política: não se trata da auditoria de uma única política congelada. A reconstrução racional pode deixar superiores desconhecidos. Os certificados são relativos aos contratos matemáticos fornecidos, não a sistemas externos.
