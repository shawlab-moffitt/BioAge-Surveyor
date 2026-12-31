// Pathway scores, RNA age, cell types, purity adjustment and enrichment, run through the page's own worker and compared with R.
'use strict';
const test = require('node:test'), assert = require('node:assert/strict'), { E, near, nearP, example, worker, packs, text, buf } = require('./helpers.js');
const ref = require('./reference.json'), more = require('./reference_age_cells.json'), X = example(), { cols } = X, call = worker();
const SETS = Object.keys(ref).filter(k => k.startsWith('HALLMARK_')), json = (f, k) => JSON.parse(text(packs(f)[k]));
const load = o => call('load', { s64: X.P.ex_expr, ...o });
test.beforeEach(() => load());

test('the example loads with its genes and samples', async () => { const r = await load(); assert.equal(r.genes.length, X.M.p); assert.deepEqual(r.samples.map(s => s.trim()), X.samples); assert.equal(r.bad, 0); });
for (const method of ['ssgsea', 'gsva', 'zscore']) test(`${method} matches the GSVA package`, async () => { for (const n of SETS) {
  const r = await call('score', { set: X.sets.get(n), method, cols }); near(r.x, ref[n][method], 1e-6, n); } });
// the sign of a PLAGE score is arbitrary in R. The page turns it so that a high score goes with high expression
test('plage matches the GSVA package, and points the same way as the genes', async () => { for (const n of SETS) {
  const { x } = await call('score', { set: X.sets.get(n), method: 'plage', cols }), flip = Math.sign(E.pearson(x, ref[n].plage).r); near(x.map(v => v * flip), ref[n].plage, 1e-6, n); assert.ok(E.pearson(x, ref[n].zscore).r > 0, n); } });
test('ranking the 50 Hallmark pathways gives the hazard ratios and p-values of R', async () => {
  for (const q of ref.scan) { const { x } = await call('score', { set: X.sets.get(q.name), method: 'ssgsea', cols }), f = E.cox([E.split(x, 'median').g], X.time, X.event); near(f.hr[0], q.hr, 1e-6, q.name); nearP(f.lrt[2], q.p, 1e-6, q.name); }
  const r = await call('rankSets', { sets: ref.scan.map(q => [q.name, ...X.sets.get(q.name)]), method: 'ssgsea', cols, t: X.time, e: X.event, how: 'median' }); assert.equal(r.length, 50);
});
test('a set with no genes in the cohort gives no score', async () => { const r = await call('score', { set: ['NOTAGENE'], method: 'ssgsea', cols }); assert.equal(r.x, null); assert.equal(r.found, 0); });

// within 0.00001: the page stores the model coefficients with 8 digits
test('RNA age matches RNAAgeCalc, one model and all models at once', async () => {
  await call('setLens', { s64: packs('rnaage_len').age_len }); const A = { all: json('rnaage_all', 'age_all'), caucasian: json('rnaage_cau', 'age_cau') };
  for (const q of more.rna_age) { const what = [q.tissue, q.signature, q.donors, q.unit].join(' '), model = A[q.donors][q.tissue][q.signature], { x } = await call('rnaage', { model, unit: q.unit, cols });
    near(x, q.age, 1e-5, what); const f = E.pearson(X.age, x); near(x.map((v, i) => v - f.icpt - f.slope * X.age[i]), q.acceleration, 1e-5, what + ' acceleration');
    const [all] = await call('rnaageAll', { models: [model], unit: q.unit, cols }); near(all.x ?? all, x, 1e-6, what + ', all models'); }
});
test('ESTIMATE and MCP-counter match R', async () => {
  const d = await call('deconv', json('deconv', 'deconv')), o = more.samples.map(s => X.samples.indexOf(s)), by = a => o.map(i => a[i]);
  near(by(d.est.stromal), more.estimate.stromal, 1e-6, 'stromal'); near(by(d.est.immune), more.estimate.immune, 1e-6, 'immune'); near(by(d.est.score), more.estimate.estimate, 1e-6, 'ESTIMATE'); near(by(d.est.purity), more.estimate.purity, 1e-6, 'purity');
  assert.deepEqual(Object.keys(d.mcp).sort(), Object.keys(more.mcp).sort()); for (const k in more.mcp) near(by(d.mcp[k]), more.mcp[k], 1e-6, k);
});
test('purity adjustment matches the Shiny app', async () => {
  const at = new Map(more.samples.map((s, i) => [s, i])), purity = X.samples.map(s => more.estimate.purity[at.get(s)] ?? NaN), keep = more.samples.filter((_, i) => more.estimate.purity[i] != null), use = keep.map(s => X.samples.indexOf(s));
  for (const q of more.adjusted_cd8a) { await load({ purity, mode: q.mode, log: q.log }); near(await call('gene', { g: 'CD8A', cols: use }), q.values, 1e-6, q.mode + (q.log ? ' log2' : '')); }
});

test('correlation with age matches R', async () => { const r = await call('ageRank', { cols, age: X.age, meth: 'spearman', cov: [], norm: true }), at = new Map(r.g.map((g, i) => [g, i])); assert.equal(r.g.length, ref.age.tested); near(ref.age.genes.map(g => r.r[at.get(g)]), ref.age.r, 1e-6); });
test('enrichment scores match fgsea', async () => {
  await call('ageRank', { cols, age: X.age, meth: 'pearson', cov: [], norm: true }); await call('agePrep', { sets: ref.age.es.map(q => [q.name, ...X.sets.get(q.name)]), min: 1, max: 1e4 });
  await call('agePerm', { count: 40, kind: 'gene', total: 40 }); const { rows } = await call('ageDone', { kind: 'gene' }), by = new Map(rows.map(r => [r.name, r]));
  for (const q of ref.age.es) { const r = by.get(q.name); assert.equal(r.n, q.n, q.name); near(r.es, q.es, 1e-5, q.name); assert.ok(r.p > 0 && r.p <= 1); assert.equal(Math.sign(r.nes), Math.sign(r.es)); }
});
test('adjusting for a covariate removes it', async () => { const r = await call('ageRank', { cols, age: X.age, meth: 'pearson', cov: [X.male], norm: true }), x = await call('ageGene', { g: 'XIST' }), z = v => { const m = [0, 1].map(k => E.mean(v.filter((_, i) => X.male[i] === k))); return v.map((q, i) => q - m[X.male[i]]); }; near(r.r[r.g.indexOf('XIST')], E.pearson(z(x), z(X.age)).r, 1e-5); });

test('Pathway genes: four cut-points agree with separate Cox models', async () => {
  const list = ['TP53', 'CD8A', 'NOTAGENE', 'MKI67'], r = await call('geneCuts', { list, cols, t: X.time, e: X.event }); assert.deepEqual(r.map(q => q.g), ['TP53', 'CD8A', 'MKI67']);
  for (const q of r) { const x = await call('gene', { g: q.g, cols }), f = E.cox([E.split(x, 'median').g], X.time, X.event); near([q.c[0].hr, q.c[0].lo, q.c[0].hi, q.c[0].p], [f.hr[0], f.lo[0], f.hi[0], f.lrt[2]], 1e-9, q.g);
    near(q.m, E.mean(x), 1e-9); if (q.c[1]) assert.ok(q.c[1].p >= q.c[1].raw, 'the optimal cut carries the corrected p'); }
  near(r.map(q => q.c[0].q), E.bh(r.map(q => q.c[0].p)), 1e-12);
});

const tsv = l => ({ s64: undefined, buf: buf(l.join('\n')) });
test('expression files: quotes, commas, Windows line ends and a missing corner cell', async () => {
  for (const [name, l] of [['tab', ['Gene\tS1\tS2', 'TP53\t1\t2', 'EGFR\t3\t4']], ['csv with quotes', ['"Gene","S1","S2"', '"TP53","1","2"', '"EGFR","3","4"']], ['Windows', ['Gene\tS1\tS2\r', 'TP53\t1\t2\r', 'EGFR\t3\t4\r']], ['R write.table', ['S1\tS2', 'TP53\t1\t2', 'EGFR\t3\t4']]]) {
    const r = await load(tsv(l)); assert.deepEqual(r.samples, ['S1', 'S2'], name); assert.deepEqual(r.genes, ['EGFR', 'TP53'], name); assert.deepEqual([...await call('gene', { g: 'TP53', cols: [0, 1] })], [1, 2], name); }
});
test('expression files: genes changed to dates by Excel, and rows that are not numbers', async () => { const r = await load(tsv(['Gene\tS1\tS2', '7-Mar\t1\t2', '2-Sep\t3\t4', 'BAD\tx\t4', 'TP53\t5\t6'])); assert.deepEqual(r.genes, ['MARCH7', 'SEPT2', 'TP53']); assert.equal(r.bad, 1); });
test('expression files without gene rows are refused with a reason', async () => { await assert.rejects(load(tsv(['a,b', 'c,d'])), /No numeric gene rows/); await assert.rejects(load(tsv([''])), /empty|No numeric/); });
