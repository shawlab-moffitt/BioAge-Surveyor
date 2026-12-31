// The statistics engine against R (survival, survminer and base stats), and against cases worked out by hand.
'use strict';
const test = require('node:test'), assert = require('node:assert/strict'), { E, near, nearP, example, pageFns } = require('./helpers.js');
const ref = require('./reference.json'), X = example(), SETS = Object.keys(ref).filter(k => k.startsWith('HALLMARK_'));
const pick = (a, I) => I.map(i => a[i]), and = (a, b) => a.map((v, i) => v * b[i]);

function cox(cols, t, e, r, what) {
  const f = E.cox(cols, t, e);
  near(f.coef, r.coef, 1e-6, what + ' coefficients'); near(f.se, r.se, 1e-6, what + ' standard errors'); near(f.loglik, r.loglik, 1e-9, what + ' log likelihood');
  for (const k of ['lrt', 'wald', 'score']) near(f[k], r[k], 1e-6, `${what} ${k} test`);
  near(f.concordance, r.concordance, 1e-9, what + ' concordance'); near(f.martingale, r.martingale, 1e-6, what + ' martingale residuals');
  near(f.deviance, r.deviance, 1e-5, what + ' deviance residuals'); near(f.schoenfeld.map(q => q.r), r.schoenfeld, 1e-5, what + ' Schoenfeld residuals');
  const k = cols.length, z = r.zph.length === k + 1 ? r.zph : [r.zph[0]];
  z.forEach((q, i) => { const g = f.zphTest(i < k ? [i] : cols.map((_, j) => j)); near([g].flat(), q, 1e-5, what + ' proportional hazards test'); });
}

test('the reference and the example describe the same patients', () => { assert.equal(X.samples.length, 36); assert.equal(X.event.reduce((a, b) => a + b), 18); assert.equal(SETS.length, 3); });

for (const n of SETS) test(`survival statistics match R: ${n}`, async t => {
  const r = ref[n], s = r.ssgsea, { time, event } = X, med = E.split(s, 'median').g;
  await t.test('optimal cut-point (survminer)', () => { const c = E.cutpoint(s, time, event, .01); near([c.cut, c.stat], [r.cutpoint.cut, r.cutpoint.stat], 1e-7); });
  for (const how of ['median', 'quartile', 'topbottom']) await t.test(`log-rank and Cox, ${how} split`, () => {
    const S = E.split(s, how, .25), I = [...s.keys()].filter(i => S.g[i] >= 0), g = pick(S.g, I), tt = pick(time, I), ee = pick(event, I), l = E.logrank(tt, ee, g, S.lev.length);
    near([l.chisq, l.p], r.split[how].logrank, 1e-7, 'log-rank'); cox(S.lev.slice(1).map((_, k) => g.map(x => +(x === k + 1))), tt, ee, r.split[how].cox, how);
  });
  await t.test('Cox: continuous, adjusted and interaction models', () => {
    cox([s], time, event, r.continuous, 'continuous'); cox([med, X.age, X.late, X.male], time, event, r.adjusted, 'adjusted'); cox([med, X.male, and(med, X.male)], time, event, r.interaction, 'interaction');
    const L = (...c) => E.cox(c, time, event).loglik[1], a = L(med), b = L(med, X.late), c = L(med, X.late, and(med, X.late)); near([E.pchisq(2 * (b - a), 1), E.pchisq(2 * (c - b), 1)], r.anova, 1e-6, 'model comparison');
  });
  await t.test('tied event times (Efron)', () => { const tt = time.map(v => Math.ceil(v / 200)); cox([med, X.age], tt, event, r.ties, 'ties'); near(E.logrank(tt, event, med, 2).chisq, r.ties_logrank, 1e-7); });
  await t.test('Kaplan-Meier curves, medians and confidence limits', () => {
    const K = [0, 1].map(g => { const I = [...med.keys()].filter(i => med[i] === g); return E.km(pick(time, I), pick(event, I)); }), P = K.flatMap(k => k.pts);
    for (const k of ['median', 'lo', 'hi']) near(K.map(a => a[k]), r.km[k], 1e-9, k); near(P.map(a => a.s), r.km.surv, 1e-9); near(P.map(a => a.lo), r.km.low, 1e-7); near(P.map(a => a.hi), r.km.up, 1e-7);
  });
  await t.test('group comparisons and correlation', () => {
    const by = (g, L) => L.map(l => s.filter((_, i) => g[i] === l)), [a, b] = by(X.male, [0, 1]), q = r.tests, c = E.pearson(s, X.age);
    nearP(E.wilcox(a, b), q.wilcoxon); nearP(E.ttest(a, b), q.welch); nearP(E.kruskal(by(E.split(s, 'quartile').g, [0, 1, 2, 3])), q.kruskal); nearP(E.anova(by(X.stage, [...new Set(X.stage)])), q.anova);
    near([c.r, c.p], q.pearson, 1e-7); nearP(E.pearson([...E.ranks(s)], [...E.ranks(X.age)]).p, q.spearman); near(E.density(s).bw, q.bandwidth, 1e-9);
  });
});

test('Benjamini-Hochberg matches p.adjust and skips missing values', () => { near(E.bh(ref.bh.p), ref.bh.q, 1e-9); near(E.bh([.01, NaN, .04]), [.02, NaN, .04], 1e-12); });
test('hierarchical clustering heights match hclust (ward.D2)', () => { const { M, at, sets } = X, g = sets.get('HALLMARK_ANGIOGENESIS').filter(q => at.has(q)).map(q => Array.from(M.v.slice(at.get(q) * M.n, (at.get(q) + 1) * M.n))), h = E.hclust(g); near(h.height, ref.hclust, 1e-9); assert.deepEqual([...h.order].sort((a, b) => a - b), g.map((_, i) => i)); });
test('distributions at known points', () => { near([E.pchisq(3.841458820694124, 1), E.pnorm2(1.959963984540054), E.pnorm(0), E.pt2(2.2281388519649385, 10), E.pf(4.964602743730711, 1, 10)], [.05, .05, .5, .05, .05], 1e-9); assert.equal(E.pchisq(-1, 1), 1); assert.ok(Number.isNaN(E.pchisq(1, 0))); });

test('Kaplan-Meier by hand: 5 patients', () => { const k = E.km([1, 2, 3, 4, 5], [1, 0, 1, 0, 1]); near(k.pts.map(p => p.s), [.8, .8, .8 * 2 / 3, .8 * 2 / 3, 0], 1e-12); assert.equal(k.median, 5); assert.equal(k.events, 3); });
test('median survival is missing when fewer than half have died', () => assert.ok(Number.isNaN(E.km([1, 2, 3, 4], [1, 0, 0, 0]).median)));
test('ranks share ties', () => assert.deepEqual([...E.ranks([10, 20, 20, 5])], [2, 3.5, 3.5, 1]));
test('splits follow the Shiny app at the boundaries', () => {
  assert.deepEqual(E.split([1, 2, 3], 'median').g, [0, 0, 1], 'a value equal to the median is low');
  assert.deepEqual(E.split([1, 2, 3, 4, 5], 'quartile').g, [0, 0, 1, 2, 3]);
  assert.deepEqual(E.split([1, 2, 3, 4, 5], 'topbottom', .25).g, [0, 0, -1, 1, 1], 'the middle is left out');
});
test('swapping the groups inverts the hazard ratio', () => { const g = E.split(ref[SETS[0]].ssgsea, 'median').g, a = E.cox([g], X.time, X.event), b = E.cox([g.map(v => 1 - v)], X.time, X.event); near(a.hr[0] * b.hr[0], 1, 1e-9); near(a.lrt, b.lrt, 1e-9); });
test('Cox reports what it cannot fit', () => {
  assert.equal(E.cox([[0, 1, 0, 1]], [1, 2, 3, 4], [0, 0, 0, 0]), null, 'no events');
  assert.match(E.cox([[1, 1, 1, 1]], [1, 2, 3, 4], [1, 1, 0, 1]).fail, /never varies/);
  const g = [0, 1, 0, 1, 1, 0]; assert.ok(E.cox([g, g], [1, 2, 3, 4, 5, 6], [1, 1, 1, 0, 1, 1]).fail, 'the same variable twice');
  assert.equal(E.cox([[1, 1, 1, 1, 0, 0, 0, 0]], [1, 2, 3, 4, 10, 11, 12, 13], [1, 1, 1, 1, 0, 0, 0, 0]).infinite[0], true, 'all deaths in one group');
});
test('the corrected p of an optimal cut is repeatable and larger than the uncorrected one', () => {
  const s = ref[SETS[0]].ssgsea, a = E.cutpoint(s, X.time, X.event, .01, 500), b = E.cutpoint(s, X.time, X.event, .01, 500); assert.equal(a.p, b.p);
  assert.ok(a.p > E.cox([E.split(s, 'optimal', a.cut).g], X.time, X.event).lrt[2]); assert.ok(a.p > 0 && a.p <= 1);
});
test('a cut that rests on few patients or few events is flagged', () => {
  const g = (a, b) => [...Array(a).fill(0), ...Array(b).fill(1)], e = (a, x, b, y) => [...Array(a).keys()].map(i => +(i < x)).concat([...Array(b).keys()].map(i => +(i < y)));
  assert.deepEqual(E.few(g(95, 5), e(95, 40, 5, 5)), { k: 1, n: 5, N: 100, ev: 5 }, 'under 10% of patients');
  assert.deepEqual(E.few(g(50, 50), e(50, 4, 50, 30)), { k: 0, n: 50, N: 100, ev: 4 }, 'under 5 events');
  assert.equal(E.few(g(90, 10), e(90, 40, 10, 5)), null, 'exactly 10% and 5 events is enough');
});
test('combined hazard ratios match metafor (REML, Hartung-Knapp)', () => { for (const c of require('./reference_meta.json').cases) { const m = E.meta(c.y, c.se); near([m.mu, m.se, m.lo, m.hi, m.p, m.tau2, m.Q, m.Qp, m.I2, m.plo, m.phi], c.r, 1e-7); near(m.w.reduce((a, b) => a + b), 100, 1e-9); } assert.equal(E.meta([.1], [.1]), null); });

test('a follow-up limit censors at the limit, and Cox then matches R', () => {
  const { cmpCap } = pageFns(['cmpCap']), y = 365.25, h = cmpCap([100, 2 * y, 2 * y + 1, 3000], [1, 1, 1, 0], 2);
  assert.deepEqual(h, { t: [100, 2 * y, 2 * y, 2 * y], e: [1, 1, 0, 0] }, 'an event exactly at the limit still counts'); assert.deepEqual(cmpCap([5], [1], 0), { t: [5], e: [1] }, 'no limit');
  // coxph(Surv(pmin(time, 730.5), ifelse(time > 730.5, 0, ev)) ~ (s > median(s))) with the ssGSEA score of hypoxia
  const { t, e } = cmpCap(X.time, X.event, 2), f = E.cox([E.split(ref.HALLMARK_HYPOXIA.ssgsea, 'median').g], t, e); assert.equal(e.reduce((a, b) => a + b), 13); near([f.hr[0], f.lo[0], f.hi[0], f.lrt[2]], [3.36099018447, 1.02072679939, 11.0668741399, 0.0362316015664], 1e-6);
});
