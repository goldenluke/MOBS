# MOBS 1.7.8 — motor de decisão empírico certificado

O Core 1.7.7 foi preservado. A 1.7.8 integra as quatro frentes antes planejadas como 1.8.0 (integração empírica), 1.8.2 (obstrução coletiva), 1.8.3 (representações) e 1.8.4 (seletor adaptativo). O contrato matemático e os comandos completos estão no [documento técnico em inglês](EMPIRICAL_DECISION_1_7_8.md).

## Fluxo
1. **Treino:** aprende encoders discretos e modelos candidatos.
2. **Kernel:** estima as matrizes de contagens em partição independente e invoca o Core para emitir certificados racionais.
3. **Validação:** seleciona representações e políticas pela cota superior do risco ou regret minimax, incluindo custos declarados.
4. **Congelamento:** gera compromisso SHA-256 do artefato; IDs/grupos entre partições são disjuntos.
5. **Teste:** aplica os decodificadores e a política congelados; os ótimos retrospectivos são diagnósticos, nunca reescolhem a política.
6. **Verificação:** recalcula símbolos, contagens, limites, perfis, custos, escolha, riscos e relatórios sem solucionador.

O usuário declara cenários, alvos escalares, escalas, dados numéricos, contexto observável, custo, orçamento de estados e partições a priori. O alvo deve ser constante por cenário. Cada partição contém todos os cenários. Nenhum dado faltante é imputado automaticamente.

## Comandos
A partir de `MOBS-Core-1.7.8/`:

```bash
python -m pip install '.[empirical,test]'
E=release/evidence/empirical_1.7.8
python -m mobs empirical-fit "$E/example_fit_input.json" --out /tmp/fit.json
python -S -m mobs empirical-verify-fit /tmp/fit.json
python -m mobs empirical-evaluate /tmp/fit.json "$E/example_test_input.json" --out /tmp/resultado.json
python -S -m mobs.verify /tmp/resultado.json
python -m unittest discover -s tests -p test_empirical.py -v
```

O CLI aceita previsão de linhas sem rótulos via `empirical-predict`, compressão exata de matrizes de contagem via `empirical-counts` e conversão de CSV já particionado pelo script `tools/prepare_empirical_csv.py`.

## Limites científicos
- Certificados racionais delimitam o problema finito declarado; não provam a qualidade de dados, causalidade ou segurança.
- Intervalos simultâneos assumem amostragem IID por cenário, alfabeto e alvos fixados, catálogo congelado e separação honesta. Série temporal ou agrupamento exige uma justificativa específica de inferência.
- PCA, autoencoder, KMeans supervisionado/não supervisionado, ridge, árvore, boosting e MLP produzem propostas; as suas representações e predições racionalizadas são as efetivamente avaliadas. Não há prova de otimalidade global de treinamento.
- A escolha é em catálogo finito determinístico, não entre todas as representações ou políticas possíveis. Contexto observável não é cenário oculto.
- Obstrução coletiva é trivial quando há dois cenários; com três ou mais o perfil informa incompatibilidades além dos pares.
- A compressão por colunas proporcionais é exata no kernel empírico fornecido. É proibido interpretar a redução pós-amostragem como redução automática da dimensão estatística.
- Os artefatos carregam dados de entrada para replay. Não publicar dados pessoais/sensíveis.
- A licença anterior PolyForm Noncommercial 1.0.0 foi preservada.

Consultar [relatório de release](../release/evidence/empirical_1.7.8/RELEASE_REPORT.md), [evidências](../release/evidence/empirical_1.7.8/) e README principal.
