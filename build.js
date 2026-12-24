/* node build.js gera dist/: index.html (página de entrada), app.html (o programa, em um único arquivo) e img/ */
const fs = require('fs'), path = require('path'), D = path.join(__dirname, 'dist'), r = f => fs.readFileSync(path.join(__dirname, 'src', f), 'utf8');
const js = ['engine.js', 'files.js', 'charts.js', 'exemplos.js', 'app.js'].map(r).join('\n').replace(/<\/script/g, '<\\/script');
fs.mkdirSync(D, { recursive: true });
fs.cpSync(path.join(__dirname, 'site'), D, { recursive: true });
fs.writeFileSync(path.join(D, 'app.html'), r('index.html').replace('/*CSS*/', () => r('style.css')).replace('/*JS*/', () => js));
