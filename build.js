/* Junta src/* em um único arquivo que abre com duplo clique: node build.js */
const fs = require('fs'), r = f => fs.readFileSync(__dirname + '/src/' + f, 'utf8');
const js = ['engine.js', 'files.js', 'charts.js', 'exemplos.js', 'app.js'].map(r).join('\n').replace(/<\/script/g, '<\\/script');
fs.writeFileSync(__dirname + '/paradigma.html', r('index.html').replace('/*CSS*/', () => r('style.css')).replace('/*JS*/', () => js));
