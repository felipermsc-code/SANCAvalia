# Paradigma: avaliação de imóveis

Gere o programa com `node build.js` (o arquivo gerado não fica no repositório). Depois abra `paradigma.html` com duplo clique (Chrome, Edge, Firefox ou Safari atuais). Não precisa instalar nem de internet; sem internet, apenas a fonte do texto muda. Os dados ficam no navegador; use "Salvar arquivo" para ter cópia.

## O que faz
- Regressão linear múltipla com 14 transformações, pesquisa padrão, ampla, completa, escolhida ou dirigida, e os 50 melhores modelos.
- Tratamento por fatores, com saneamento por desvio padrão, média, Chauvenet ou Arley.
- Variáveis numéricas, qualitativas, dicotômicas, datas, textos e equações.
- Testes do Infer 32 e mais: Shapiro-Wilk, Breusch-Pagan, VIF, erros robustos HC3, validação cruzada, Durbin-Watson exato e Moran.
- Graus de fundamentação e precisão da NBR 14653-2:2011, extrapolação, micronumerosidade e campo de arbítrio.
- Importa XLSX e CSV; gera laudo em Word, HTML ou PDF (pela impressão).

## Desenvolvimento
- `src/engine.js`: cálculos, sem dependências. `src/files.js`: XLSX, CSV e DOCX. `src/charts.js`: gráficos. `src/app.js`: interface.
- `node build.js` gera `paradigma.html`.
- `node test/engine.test.js` confere o motor com os dois relatórios do Infer 32.
- `python3 test/ref.py > ref.json && node test/engine.test.js ref.json` confere também com scipy e statsmodels.

## Limites
- Os critérios da norma estão em `NORMA`, em `src/engine.js`. Vieram de fontes secundárias e devem ser conferidos com o texto oficial da ABNT.
- Imóveis rurais seguem a NBR 14653-3, cujo enquadramento não está implementado.
- Não lê arquivos `.iw3` do Infer. Exporte do Infer em texto e importe aqui.
