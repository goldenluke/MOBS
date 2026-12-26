# Persistência explícita do estado algébrico — 1.7.1

## Contrato

O motor `mobs.cad_state` oferece continuação determinística de eliminação de quantificadores em CAD integral, parcial e equacional convencionais. O modelo de entrada é normalizado pelo contrato da 1.7, restringindo as rotas suportadas. Configurações de aquisição instrumentada e rota local são rejeitadas explicitamente. Essas rotas continuam disponíveis no motor `mobs.cad_checkpoint`, com reconstrução da lógica de controle por diário. O motor legado não foi modificado.

## Estado e transições

O estado JSON contém fase (`atoms`, `projection`, `lifting`, `finished`), número de transições, átomos e cursor, níveis de polinômios em representação esparsa racional, nível de projeção ativo, truncamentos, pares PSC deduplicados e cursor, frames de levantamento (coordenadas, assinaturas, índice da célula pai, raízes, ordem dos filhos, cursor, valores dos filhos e assinaturas visitadas), células concluídas ou em avaliação, células livres, resposta, contadores e informações de EC. As raízes algébricas usam polinômio inteiro e índice da raiz, sem `pickle` ou avaliação de código.

Cada transição conclui uma unidade de trabalho: inserir um átomo; fechar derivadas de um nível; processar um truncamento; construir a lista de pares; calcular um PSC; iniciar uma pilha de filhos; construir uma célula; concluir um frame; produzir a resposta. Uma transição pode abranger várias operações algébricas e não é preemptível internamente. Não há limite temporal rígido por transição. A redução EC usa o mesmo guard sintático e os mesmos pares obrigatórios do contrato anterior; no levantamento visita apenas as seções quando aplicável. Nulificação dispara fallback integralmente parcial quando permitido, com registro dos contadores da tentativa descartada. Não há reaproveitamento cruzado do estado descartado, nem orçamento global de trabalho entre tentativas.

O motor parcial mantém as regras de verdade parcial e poda por filho decisivo. A projeção inicial inclui todos os átomos, mesmo quando uma simplificação booleana poderia removê-los. Por isso não se promete identidade de decomposições, trabalho ou fórmula sintática com o motor legado para toda instância. Controles concretos com concordância estão na evidência de release.

## Invariante de continuação

Se E_0 é o estado inicial do modelo M e T_M uma transição determinística, E_k = T_M^k(E_0). Se a serialização S e a desserialização D preservam a informação relevante de E_k, então T_M^j(D(S(E_k))) = T_M^(k+j)(E_0), até um estado terminal. Os testes comparam estados finais completos, não apenas a resposta. Caches de primitivas que alteram a contagem lógica de trabalho são desabilitados; campos numéricos e caches de isolamento são transitórios e podem ser reconstruídos. Os contadores não são comparáveis diretamente aos do motor convencional. Polinômios e raízes são reconstruídos como objetos SymPy a partir da representação exata, sem repetir projeções ou levantamento concluídos. Testes bloqueiam chamadas de projeção e raízes após os respectivos pontos de retomada.

## Verificação

O SHA-256 protege a integridade acidental, mas não autentica a origem nem prova correção. `verify_state` reconstrói o estado inicial e reexecuta o número de transições declarado, comparando o estado canônico completo. Um atacante que modifique a resposta, a fronteira ou o contador e recalcule o hash não obtém um certificado válido. `state_resume(..., verify_prefix=True)` exige replay antes de retomar; por padrão a retomada é especulativa, sem aceitar matematicamente um estado não verificado. `state_job` e `verify_state_job` exigem estado terminal e replay integral. Resultado `unknown` continua inexato. O verificador compartilha as primitivas CAD e a máquina de estados, não é uma formalização independente em assistente de provas.

## API

```python
from mobs.cad_state import state_model, state_start, state_resume, save_state, load_state, verify_state, state_job
m = state_model(2, formula, free_variables=[0], route='equational')
s = state_start(m, max_steps=3)
save_state('state.json', s)
s = load_state('state.json')
while s['state']['phase'] != 'finished':
    s = state_resume(s, max_steps=5)
    save_state('state.json', s)
verify_state(s)
job = state_job(s)
```

Gravação atômica com arquivo temporário, fsync e substituição. O formato é vinculado à versão da máquina de estados e do SymPy. Não é compatível com JSON de diário da 1.7. Os limites de arquivo e transições são explícitos. Não é recomendado aceitar arquivos não confiáveis sem isolamento de processo e verificação. O motor não oferece proteção contra escritor concorrente nem recuperação de uma transição interrompida dentro de uma operação indivisível; a última gravação atômica permanece a unidade de recuperação.

## Fronteiras

Persistência do planejador local (árvore booleana, gerador DNF, cache de subproblemas), dos controladores de aquisição/aprendizagem, de caches algébricos internos e do progresso dentro de operações atômicas permanece pendente. A implementação é de eliminação, não de retomada direta de otimização, perfis ou síntese de políticas. Não há comprovação de ganho líquido após serialização e verificação, orçamento rígido temporal/memória ou validação por outro motor independente.
