# Evidências congeladas

Cada subdiretório registra uma família de controles e deve ser tratado como
imutável. Os arquivos podem ser reexecutados em uma cópia de trabalho, mas a
saída deve ser comparada ou gravada em outro diretório para não alterar a
proveniência publicada.

Os artefatos de auditoria consolidados na raiz (`reference.json`,
`verification.json`, `wheel_verification.json` e `SHA256SUMS`) continuam na
raiz por compatibilidade com `mobs.release_audit`. Isso é intencional e não
indica que sejam módulos de produção.
