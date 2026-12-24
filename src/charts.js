/* SANCAvalia: gráficos SVG. Cores por variável CSS; Charts.solid() fixa a paleta clara para exportar. */
const Charts = (() => {
  'use strict';
  const W = 460, H = 300, esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]);
  const nf = (x, d) => x.toLocaleString('pt-BR', { minimumFractionDigits: d, maximumFractionDigits: d });
  const ab = (x, st) => { const a = Math.abs(x); if (!a) return '0'; if (a >= 1e7) return nf(x / 1e6, st < 1e6 ? 1 : 0) + ' mi'; if (a < 1e-3) return x.toExponential(1).replace('.', ','); return nf(x, Math.max(0, Math.min(6, -Math.floor(Math.log10(st) + 1e-9)))); };
  function ticks(a, b, n = 5) { if (!(b > a)) { a -= 1; b += 1; } const r = (b - a) / n, p = 10 ** Math.floor(Math.log10(r)), s = [1, 2, 2.5, 5, 10].find(k => k * p >= r) * p, t = []; for (let v = Math.ceil(a / s - 1e-9) * s; v <= b + s * 1e-6; v += s) t.push(Math.abs(v) < s * 1e-9 ? 0 : v); return { t, s: s === 2.5 * p ? s / 10 : s }; }
  function frame(o) {
    let [x0, x1] = o.x, [y0, y1] = o.y; const px = (x1 - x0 || 1) * .04, py = (y1 - y0 || 1) * .06; if (!o.tight) { x0 -= px; x1 += px; if (!(o.zero && y0 === 0)) y0 -= py; y1 += py; }
    const ty = ticks(y0, y1), L = 16 + 7 * Math.max(...ty.t.map(v => ab(v, ty.s).length)) + (o.yl ? 14 : 0), R = 12, Tp = 12, B = o.xl ? 42 : 26, X = v => L + (v - x0) / (x1 - x0) * (W - L - R), Y = v => H - B - (v - y0) / (y1 - y0) * (H - B - Tp);
    const tx = o.cats ? { t: o.cats.map(c => c[0]), s: 1 } : ticks(x0, x1); let g = '';
    for (const v of ty.t) g += `<path d="M${L} ${Y(v)}H${W - R}" stroke="var(--grid)"/><text x="${L - 6}" y="${Y(v) + 4}" text-anchor="end">${ab(v, ty.s)}</text>`;
    for (const v of tx.t) g += `<text x="${X(v)}" y="${H - B + 16}" text-anchor="middle">${esc(o.cats ? o.cats.find(c => c[0] === v)[1] : ab(v, tx.s))}</text>`;
    g += `<path d="M${L} ${H - B}H${W - R}" stroke="var(--axis)"/>`; if (o.xl) g += `<text x="${(L + W - R) / 2}" y="${H - 6}" text-anchor="middle">${esc(o.xl)}</text>`; if (o.yl) g += `<text transform="translate(12 ${(H - B + Tp) / 2}) rotate(-90)" text-anchor="middle">${esc(o.yl)}</text>`;
    return { g, X, Y, L, R, B, Tp, x0, x1, y0, y1 };
  }
  const svg = (b, t, h = H) => `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${h}" role="img" aria-label="${esc(t)}" font-family="-apple-system,Inter,Arial,sans-serif" font-size="12" fill="var(--mute)">${b}</svg>`;
  const ext = a => [Math.min(...a), Math.max(...a)];
  /** pts: [{x,y,id,t,hot}]; o.lines: [{p:[[x,y]..],c,d}], o.band: [[x,lo,hi]] */
  function scatter(pts, o) {
    const xs = [...pts.map(p => p.x), ...(o.lines || []).flatMap(l => l.p.map(q => q[0])), ...(o.mark ? [o.mark.x] : [])], ys = [...pts.map(p => p.y), ...(o.lines || []).flatMap(l => l.p.map(q => q[1])), ...(o.band || []).flatMap(b => [b[1], b[2]]), ...(o.mark ? [o.mark.y] : [])].filter(isFinite);
    const f = frame({ x: o.xr || ext(xs), y: o.yr || ext(ys), ...o }), P = a => a.filter(q => isFinite(q[1])).map((q, i) => (i ? 'L' : 'M') + f.X(q[0]).toFixed(1) + ' ' + f.Y(q[1]).toFixed(1)).join('');
    let b = f.g; if (o.band) b += `<path d="${P(o.band.map(q => [q[0], q[2]]))}${P([...o.band].reverse().map(q => [q[0], q[1]])).replace('M', 'L')}Z" fill="var(--c1)" opacity=".16"/>`;
    for (const l of o.lines || []) b += `<path d="${P(l.p)}" fill="none" stroke="${l.c || 'var(--c1)'}" stroke-width="2"${l.d ? ' stroke-dasharray="5 4"' : ''}/>`;
    for (const p of pts) { const x = f.X(p.x).toFixed(1), y = f.Y(p.y).toFixed(1); b += `<g class="pt" data-t="${esc(p.t)}"${p.id !== undefined ? ` data-row="${esc(p.id)}"` : ''}><circle cx="${x}" cy="${y}" r="11" fill="transparent"/><circle cx="${x}" cy="${y}" r="4.5" fill="${p.hot ? 'var(--hot)' : o.pc || 'var(--c1)'}" stroke="var(--bg)" stroke-width="1.5"/>${p.hot ? `<text x="${x}" y="${y - 9}" text-anchor="middle" fill="var(--ink)" font-weight="700">${esc(p.lab)}</text>` : ''}</g>`; }
    if (o.mark) b += `<path d="M${f.X(o.mark.x)} ${f.Y(o.mark.y) - 8}l7 8-7 8-7-8z" fill="var(--hot)" stroke="var(--bg)" stroke-width="1.5" data-t="${esc(o.mark.t)}"/>`;
    return svg(b, o.title);
  }
  function bars(v, o) { // v: [{l,y,t,hot,id}]
    const f = frame({ x: [-.5, v.length - .5], y: [Math.min(0, ...v.map(q => q.y)), Math.max(...v.map(q => q.y), o.ref ?? 0)], tight: 0, zero: 1, cats: v.map((q, i) => [i, v.length > 24 && i % Math.ceil(v.length / 20) ? '' : q.l]), ...o }), w = Math.min(o.wide ? 1e3 : 24, (f.X(1) - f.X(0)) - 2); let b = f.g;
    v.forEach((q, i) => { const y = f.Y(Math.max(q.y, 0)), h = Math.abs(f.Y(q.y) - f.Y(0)), r = Math.min(4, h, w / 2), x = f.X(i) - w / 2; b += `<g class="pt" data-t="${esc(q.t)}"${q.id !== undefined ? ` data-row="${esc(q.id)}"` : ''}><rect x="${x}" y="${f.Tp}" width="${w}" height="${H - f.B - f.Tp}" fill="transparent"/><path d="M${x} ${y + h}v${-(h - r)}q0 ${-r} ${r} ${-r}h${w - 2 * r}q${r} 0 ${r} ${r}v${h - r}z" fill="${q.hot ? 'var(--hot)' : 'var(--c1)'}"/></g>`; });
    if (o.ref !== undefined) b += `<path d="M${f.L} ${f.Y(o.ref)}H${W - f.R}" stroke="var(--hot)" stroke-dasharray="5 4"/>`;
    if (o.curve) b += `<path d="${o.curve.map((q, i) => (i ? 'L' : 'M') + f.X(q[0]).toFixed(1) + ' ' + f.Y(q[1]).toFixed(1)).join('')}" fill="none" stroke="var(--hot)" stroke-width="2"/>`;
    return svg(b, o.title);
  }
  const RAMP = ['#cce3fd', '#b6d5f8', '#9dc8f7', '#84b9f3', '#6aabf1', '#519ced', '#338ced', '#257de0', '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e'];
  function heat(z, xs, ys, o) { // z[iy][ix]
    const all = z.flat().filter(isFinite), lo = Math.min(...all), hi = Math.max(...all), f = frame({ x: [xs[0], xs[xs.length - 1]], y: [ys[0], ys[ys.length - 1]], tight: 1, xl: o.xl, yl: o.yl }), cw = (W - f.L - f.R) / xs.length, ch = (H - f.B - f.Tp) / ys.length; let b = '';
    z.forEach((r, i) => r.forEach((v, j) => { if (isFinite(v)) b += `<rect x="${(f.L + j * cw).toFixed(1)}" y="${(H - f.B - (i + 1) * ch).toFixed(1)}" width="${(cw + .4).toFixed(1)}" height="${(ch + .4).toFixed(1)}" fill="${RAMP[Math.min(12, Math.floor((v - lo) / (hi - lo || 1) * 13))]}" data-t="${esc(o.tip(xs[j], ys[i], v))}"/>`; }));
    let l = `<text x="${f.L}" y="${H + 16}">${esc(o.fmt(lo))}</text><text x="${W - f.R}" y="${H + 16}" text-anchor="end">${esc(o.fmt(hi))}</text>`; RAMP.forEach((c, i) => l += `<rect x="${f.L + i * (W - f.L - f.R) / 13}" y="${H + 22}" width="${(W - f.L - f.R) / 13 + .3}" height="9" fill="${c}"/>`);
    const m = o.mark ? `<path d="M${f.X(o.mark[0])} ${f.Y(o.mark[1]) - 8}l7 8-7 8-7-8z" fill="var(--hot)" stroke="#fff" stroke-width="1.5"/>` : ''; return svg(f.g + b + m + l, o.title, H + 36);
  }
  function corr(R, names) { // divergente azul–vermelho, meio neutro
    const n = names.length, L = 110, s = Math.min(58, (W - L - 6) / n), h = 26 + n * s; let b = ''; const mix = r => `color-mix(in srgb, var(${r < 0 ? '--neg' : '--c1'}) ${Math.round(Math.abs(r) * 85)}%, var(--mid))`;
    R.forEach((r, i) => { b += `<text x="${L - 8}" y="${26 + (i + .5) * s + 4}" text-anchor="end" fill="var(--ink)">${esc(names[i].slice(0, 15))}</text><text x="${L + (i + .5) * s}" y="18" text-anchor="middle" fill="var(--ink)">${esc(names[i].slice(0, Math.floor(s / 7)))}</text>`; r.forEach((v, j) => b += `<g data-t="${esc(`${names[i]} × ${names[j]}: ${nf(v, 4)}`)}"><rect x="${L + j * s + 1}" y="${26 + i * s + 1}" width="${s - 2}" height="${s - 2}" fill="${mix(v)}"/>${s > 32 ? `<text x="${L + (j + .5) * s}" y="${26 + (i + .5) * s + 4}" text-anchor="middle" fill="${Math.abs(v) > .62 ? '#fff' : 'var(--ink)'}">${nf(v, 2)}</text>` : ''}</g>`); }); return svg(b, 'Matriz de correlações', h);
  }
  function map(p, o) { // p: [{lat,lon,e,id,t}]; resíduo por cor (sinal) e tamanho (módulo)
    const la = ext([...p.map(q => q.lat), ...(o.mark ? [o.mark[0]] : [])]), lo = ext([...p.map(q => q.lon), ...(o.mark ? [o.mark[1]] : [])]), k = Math.cos((la[0] + la[1]) / 2 * Math.PI / 180), HH = 380, sp = Math.max((lo[1] - lo[0]) * k / (W - 60), (la[1] - la[0]) / (HH - 60), 1e-7), cx = (lo[0] + lo[1]) / 2, cy = (la[0] + la[1]) / 2, X = v => W / 2 + (v - cx) * k / sp, Y = v => HH / 2 - (v - cy) / sp; const mx = Math.max(...p.map(q => Math.abs(q.e))) || 1; let b = `<rect width="${W}" height="${HH}" fill="var(--soft)"/>`;
    [...p].sort((a, c) => Math.abs(c.e) - Math.abs(a.e)).forEach(q => b += `<circle class="pt" data-row="${esc(q.id)}" data-t="${esc(q.t)}" cx="${X(q.lon).toFixed(1)}" cy="${Y(q.lat).toFixed(1)}" r="${(5 + 9 * Math.abs(q.e) / mx).toFixed(1)}" fill="var(${q.e < 0 ? '--neg' : '--c1'})" fill-opacity=".78" stroke="var(--bg)" stroke-width="1.5"/>`); if (o.mark) b += `<path d="M${X(o.mark[1])} ${Y(o.mark[0]) - 10}l9 10-9 10-9-10z" fill="var(--hot)" stroke="var(--bg)" stroke-width="2" data-t="Imóvel avaliando"/>`;
    const km = sp * (W / 4) * 111.32, st = [.1, .2, .5, 1, 2, 5, 10, 20, 50, 100, 500].filter(v => v <= km).pop() || .05, px = st / 111.32 / sp; b += `<path d="M16 ${HH - 16}h${px}" stroke="var(--ink)" stroke-width="2"/><text x="16" y="${HH - 22}" fill="var(--ink)">${ab(st, st)} km</text><text x="${W - 22}" y="22" fill="var(--ink)" font-weight="700">N</text><path d="M${W - 18} 28v14m-4-10 4-5 4 5" stroke="var(--ink)" fill="none"/>`; return svg(b, 'Mapa dos resíduos', HH);
  }
  const LIGHT = { '--bg': '#ffffff', '--ink': '#1d1d1f', '--mute': '#6e6e73', '--grid': '#e8e8ed', '--axis': '#a1a1a6', '--c1': '#257de0', '--hot': '#d10f59', '--neg': '#ec4647', '--mid': '#efefef', '--soft': '#f5f5f7' };
  const hex = h => [1, 3, 5].map(i => parseInt(h.substr(i, 2), 16));
  function solid(s) {
    s = s.replace(/var\((--[a-z0-9]+)\)/g, (_, k) => LIGHT[k] || '#000').replace(/color-mix\(in srgb, (#\w{6}) (\d+)%, (#\w{6})\)/g, (_, a, p, b) => { const A = hex(a), B = hex(b); return 'rgb(' + A.map((v, i) => Math.round(v * p / 100 + B[i] * (1 - p / 100))) + ')'; });
    const [, w, h] = s.match(/viewBox="0 0 (\S+) ([^"]+)"/); return { svg: s.replace('<svg ', `<svg width="${w * 2}" height="${h * 2}" `), w: +w, h: +h };
  }
  return { scatter, bars, heat, corr, map, solid, esc, nf };
})();
