/* Confere o motor contra os dois relatórios de exemplo do Infer 32. node test/engine.test.js */
const E = require('../src/engine.js'); let ok = 0, bad = 0;
const eq = (n, a, b, tol) => { const t = tol ?? Math.abs(b) * 1e-6 + 1e-9; if (Math.abs(a - b) <= t) ok++; else { bad++; console.log('FALHOU', n, a, 'esperado', b); } };
const is = (n, a, b) => { if (a === b) ok++; else { bad++; console.log('FALHOU', n, a, 'esperado', b); } };
const D = [[1, 179.38, 26620, 0, 1, 0], [2, 245.45, 22000, 1, 1, 0], [3, 403.32, 6025, 1, 1, 1], [4, 350, 3600, 0, 1, 0], [5, 135, 6000, 0, 0, 0], [6, 176.86, 27000, 0, 1, 0], [8, 230, 2000, 0, 0, 0], [9, 331.25, 10000, 0, 1, 1], [11, 200, 3000, 0, 0, 0], [12, 360, 5000, 1, 1, 0], [13, 207, 5000, 1, 0, 0], [14, 341.46, 5535, 1, 1, 0]];
const base = { y: D.map(r => r[1]), X: D.map(r => r.slice(2)), names: ['ÁREA', 'BR', 'BNR', 'ACESSO'], ids: D.map(r => r[0]) };
const M = E.fit({ ...base, ty: 'x', tx: ['ln', 'x', 'x', 'x'] });
eq('r', M.r, .9979, 5e-5); eq('r2', M.r2, .9958, 5e-5); eq('r2a', M.r2a, .9934, 5e-5); eq('F', M.F, 411.9146, 1e-3); eq('s', M.s, 7.241909322); eq('ssr', M.ssr, 86411.87304); eq('sse', M.sse, 367.1167544);
[-80.96738514, 42.35667969, 159.3883003, 65.11501351].forEach((v, i) => eq('b' + i, M.reg[i].b, v)); [3.200459538, 4.435198603, 6.030745528, 6.006060756].forEach((v, i) => eq('se' + i, M.reg[i].se, v)); [-25.30, 9.55, 26.43, 10.84].forEach((v, i) => eq('t' + i, M.reg[i].t, v, 6e-3)); eq('b0', M.b0, 846.83, .005);
eq('b lo', M.reg[0].lo, -85.49579192, 1e-5); eq('sig ÁREA %', 100 * M.reg[0].p, 3.8e-6, 6e-8); eq('sig ACESSO %', 100 * M.reg[3].p, 1.3e-3, 6e-5); eq('Fp%', 100 * M.Fp, 2.2e-6, 6e-8);
eq('res14', M.e[11], -9.268234628); eq('stud1', M.stud[0], -.319567019); eq('del1', M.del[0], -2.932300787); eq('s2i', M.s2i[0], 60.29348065); eq('rstud14', M.rstud[11], -1.765975882);
eq('cook4', M.cook[3], .471510215); eq('h3', M.h[2], .594328739); eq('KS D', M.ks.D, .152470664); eq('KS crit', M.ks.crit, .338, 5e-4); eq('DW', M.dw, 2.6754, 5e-5); eq('corr', M.R[0][1], -.2630, 5e-5); eq('tcrit', E.tInv2(.1, 7), 1.895, 5e-4); eq('tcrit30', E.tInv2(.3, 7), 1.1192, 5e-5); eq('Ftab', E.fInv(.05, 4, 7), 4.12, 5e-3); eq('F001', E.fInv(.001, 5, 7), 16.21, 5e-3); is('runs', M.runs.r, 7);
const x0 = [2763.64, 0, 0, 0], p = E.predict(M, x0); eq('VU', p.v, 205.22, .005); eq('min', p.ci[0], 199.65, .005); eq('max', p.ci[1], 210.79, .005); eq('prec', p.prec, 5.42, .011); const S = E.sens(M, x0); eq('dy/dx', S[0].dy, -.029297370, 1e-7); eq('dy%', S[0].el, -.394542179*0+(-0.3926), .003);
// pesquisa padrão: mesmo ranking dos 50 modelos do Infer
const g = E.search({ ...base, ty: E.PADRAO, tx: base.names.map(() => ['', ...E.PADRAO]), sort: 'r', keep: 50 }); let r; do r = g.next(); while (!r.done); const top = r.value.top;
const inf = [[.9979, .9934, 411.9146, 4, 4], [.9841, .9506, 53.8827, 4, 4], [.9841, .9503, 53.5693, 4, 4], [.9735, .9280, 48.2747, 3, 3], [.9704, .9199, 43.0886, 3, 3], [.9703, .9079, 28.1105, 4, 4], [.9699, .9184, 42.2641, 3, 3], [.9656, .8936, 24.0961, 4, 4], [.9619, .9086, 55.6706, 2, 2], [.9616, .8965, 32.7633, 3, 3]];
inf.forEach((q, i) => { eq('rank r ' + i, top[i].r, q[0], 6e-5); eq('rank r2a ' + i, top[i].r2a, q[1], 6e-5); eq('rank F ' + i, top[i].F, q[2], 1e-3); is('rank sig ' + i, top[i].nsig, q[3]); is('rank k ' + i, top[i].k, q[4]); });
// Modelo 24: o Infer conta 3 regressores, mas BR tem p = 30,6% (> 30%) e ACESSO 52%; o correto pelo teste t é 2
eq('50º r', top[49].r, .6837, 6e-5); eq('24º r', top[23].r, .9104, 6e-5); is('24º sig', top[23].nsig, 2); eq('28º', top[27].F, 10.5964, 1e-3);
// o Infer divide a amplitude pelo ponto médio do intervalo; o programa divide pelo valor estimado (NBR 14653-2, Tabela 5)
const chk = (i, v, a, b, pr) => { const t = top[i], u = t.tx.map((k, j) => k ? j : -1).filter(j => j >= 0), m = E.fit({ y: base.y, X: base.X.map(q => u.map(j => q[j])), names: u.map(j => base.names[j]), ty: t.ty, tx: u.map(j => t.tx[j]) }), q = E.predict(m, u.map(j => x0[j])); eq('mod' + (i + 1), q.v, v, .006); eq('lo', q.ci[0], a, .006); eq('hi', q.ci[1], b, .006); eq('pr', 200 * (q.ci[1] - q.ci[0]) / (q.ci[1] + q.ci[0]), pr, .011); };
chk(2, 198.48, 186.89, 210.79, 12.01); chk(10, 194.34, 179.95, 211.22, 15.98); chk(49, 210.51, 177.64, 258.32, 37.01);
// descritiva
const R = E.fatores({ v: [50, 50, 40, 70, 35, 60, 54, 46], F: [[2.5, 1.0432, .9], [2, 1.056, .9], [2, 1.0452, 1], [4, 1.053, .9], [2.5, 1.0452, .9], [2, 1.056, .9], [2.5, 1.0452, 1], [2, 1.0432, .9]] }, { crit: 'dp', lim: 2, conf: .8, alphaKS: .2 });
is('n', R.n, 7); is('elim', R.elim[0].i, 3); eq('média', R.mean, 102.8371428, .002); eq('dp', R.sd, 22.07178796, .002); eq('IC', R.ci[0], 90.83, .006); eq('IC', R.ci[1], 114.85, .006); eq('cv', R.cv, 21.46, .006); eq('KS', R.ks.D, .209482816, 1e-4); eq('KSc', R.ks.crit, .381, 6e-4); eq('g1', R.mom.g1, .666568313, 1e-4);
// referências externas: ver test/ref.py
const f = process.argv[2]; if (f) { const j = JSON.parse(require('fs').readFileSync(f)); eq('SW', M.sw.W, j.W, 1e-4); eq('SWp', M.sw.p, j.Wp, 1e-3); eq('BP', M.bp.lm, j.bp, 1e-4); eq('BPp', M.bp.p, j.bpp, 1e-5); j.hc3.forEach((v, i) => eq('hc3' + i, M.reg[i].seh, v, 1e-6)); j.vif.forEach((v, i) => eq('vif' + i, M.reg[i].vif, v, 1e-6)); eq('dwp', M.dwp(), j.dwp, .004); eq('SW30', E.shapiro(j.x).W, j.xW, 1e-4); eq('SW30p', E.shapiro(j.x).p, j.xp, 1e-3); eq('jb', M.mom.jb, j.jb, 1e-6); eq('dffits', M.dffits[2], j.dffits, 1e-6); }
// arley (tabela clássica a 5%: n=3 → 1,409; n=5 → 1,757), equações
eq('eq', E.compile('[Área]/[Frente]^(1/2) - 2*3,5').f(v => ({ 'Área': 100, Frente: 25 })[v]), 13); eq('eq2', E.compile('-2^2+MAX(1;3)').f(() => 0), -1); let thr = 0; try { E.compile('constructor(1)'); } catch { thr = 1; } is('eq segura', thr, 1);
console.log(ok + ' conferências corretas, ' + bad + ' falhas'); process.exit(bad ? 1 : 0);
