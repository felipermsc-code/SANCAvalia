# SANCAvalia: avaliação de imóveis

`node build.js` gera a pasta `dist/` (fora do repositório): `index.html` é a página de entrada e `app.html` é o programa inteiro em um arquivo, que também abre com duplo clique e sem internet. Os dados ficam no navegador; use "Salvar" para ter cópia.

O site é montado e enviado ao GitHub Pages por `.github/workflows/pages.yml` a cada envio para a `main`. É preciso ativar uma vez em Settings > Pages > Source: GitHub Actions.

## O que faz
- Regressão linear múltipla com 14 transformações, pesquisa padrão, ampla, completa, escolhida ou dirigida, e os 50 melhores modelos.
- Tratamento por fatores, com saneamento por desvio padrão, média, Chauvenet ou Arley.
- Variáveis numéricas, qualitativas, dicotômicas, datas, textos e equações.
- Testes do Infer 32 e mais: Shapiro-Wilk, Breusch-Pagan, VIF, erros robustos HC3, validação cruzada, Durbin-Watson exato e Moran.
- Graus de fundamentação e precisão da NBR 14653-2:2011 e, na regressão, da NBR 14653-3:2019 (imóveis rurais), extrapolação, micronumerosidade e campo de arbítrio.
- Indenização por servidão de linha de transmissão: faixa e remanescente, com percentual informado ou pela equação de Alves.
- Sugestões: simula modelos alternativos e a retirada de dados suspeitos, compara antes e depois e mostra o que falta para o próximo grau. O valor estimado não entra no critério.
- Importa XLSX e CSV; gera laudo em Word, HTML ou PDF (pela impressão).

## Desenvolvimento
- `src/engine.js`: cálculos, sem dependências. `src/files.js`: XLSX, CSV e DOCX. `src/charts.js`: gráficos. `src/app.js`: interface.
- `site/`: página de entrada e imagens. `node build.js` gera `dist/`.
- `node test/engine.test.js` confere o motor com os dois relatórios do Infer 32.
- `python3 test/ref.py > ref.json && node test/engine.test.js ref.json` confere também com scipy e statsmodels.

## Limites
- Os critérios da norma estão em `NORMA`, em `src/engine.js`. Vieram de fontes secundárias e devem ser conferidos com o texto oficial da ABNT.
- A tabela da NBR 14653-3 e a equação de Alves foram transcritas de um laudo. A transcrição não traz o percentual de extrapolação do Grau I; o programa usa 20%, o mesmo do Grau II. O tratamento por fatores segue só a parte 2.
- Não lê arquivos `.iw3` do Infer. Exporte do Infer em texto e importe aqui.
