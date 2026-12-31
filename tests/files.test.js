// The files that make up the site: scripts, data, links and references.
'use strict';
const test = require('node:test'), assert = require('node:assert/strict'), fs = require('fs'), path = require('path'), vm = require('vm');
const { ROOT, HTML, file, read, pageData, pageFns, worker, packs, text, rows, embedded } = require('./helpers.js');

test('every script parses', () => { const S = [...HTML.matchAll(/<script>([\s\S]*?)<\/script>/g)]; assert.ok(S.length); S.forEach((m, i) => new vm.Script(m[1], { filename: `index.html script ${i + 1}` })); for (const f of ['chat.js', 'refs.js']) new vm.Script(read(f), { filename: f }); });
test('files that the page and README link to are in the repository', () => {
  const L = [...HTML.matchAll(/\b(?:src|href|poster)="((?:media|tools|data)\/[^"$]+|(?:chat|refs)\.js)"/g), ...read('README.md').matchAll(/\]\((?!https?:|#|mailto:)([^)#\s]+)/g)].map(m => m[1]); assert.ok(L.includes('chat.js') && L.includes('refs.js'));
  for (const f of new Set(L)) assert.ok(fs.existsSync(file(f)), `${f} is linked but missing`);
});
test('no element id is used twice', () => { const I = [...HTML.replace(/<script>[\s\S]*?<\/script>/g, '').matchAll(/\sid="([^"]+)"/g)].map(m => m[1]), d = I.filter((x, i) => I.indexOf(x) !== i); assert.deepEqual(d, []); });

test('gene set collections hold the number of sets that the page states', () => { for (const [id, label, n] of pageData('MAN')) { const r = rows(text(['hallmark', 'immune'].includes(id) ? embedded(id) : packs(id)[id])); assert.equal(r.length, n, label); assert.ok(r.every(q => q.length > 1), label); } });
test('built-in cohorts have the patients and deaths that the page states', { timeout: 300000 }, async () => {
  const { evt, parseTab } = pageFns(['isNA', 'evt', 'parseTab']), call = worker();
  for (const c of pageData('BC')) { const P = packs(c.file), ex = P[c.key + '_expr'], r = await call('load', { s64: ex, packed: c.key !== 'ex' }); assert.equal(r.samples.length, c.n, c.name + ' patients'); assert.ok(r.genes.length > 5000, c.name);
    const [h, ...R] = parseTab(text(P[c.key + '_clin'])), k = h.findIndex(q => /^OS([._ ]?(status|event))?$/i.test(q)), S = new Set(r.samples.map(s => s.trim())), id = h.findIndex((_, i) => R.some(q => S.has(q[i])));
    assert.ok(k >= 0 && id >= 0, c.name + ' clinical columns'); const M = R.filter(q => S.has(q[id])); assert.equal(M.length, c.n, c.name + ' clinical rows'); assert.equal(M.filter(q => evt(q[k]) === 1).length, c.ev, c.name + ' deaths'); }
});
test('pathway diagrams and the gene ID table are readable', () => { const P = packs('wikipathways'), W = JSON.parse(text(P.wikipathways)); assert.ok(W.length > 900); for (const o of W) { assert.match(o.id, /^WP\d+$/); assert.ok(o.t && o.n.length && o.e.every(e => [0, 1, 2, 4].includes(e[1])), o.id); }
  const id = new Map(rows(text(P.entrez)).map(r => { const q = r[0].split(' '); return [q[0], q.slice(1)]; })); assert.ok(id.get('7157').includes('TP53')); });

test('references are complete, and only three papers and one data set have no PMID', () => { const R = pageData('REFS'); for (const [k, r] of Object.entries(R)) { for (const f of ['a', 't', 'j', 'y', 'd']) assert.ok(r[f], `${k} has no ${f}`); if (r.p) assert.match(r.p, /^\d{7,8}$/, k); assert.match(r.d, /^10\.\d{4,}\//, k); }
  assert.deepEqual(Object.values(R).filter(r => !r.p).map(r => r.a.split(' ')[0]).sort(), ['Benjamini', 'Grambsch', 'Hothorn', 'Shaw']); const p = Object.values(R).map(r => r.p).filter(Boolean); assert.equal(new Set(p).size, p.length, 'a PMID is used twice'); });
test('no KEGG files and no keys are in the site', () => {
  const walk = d => fs.readdirSync(d, { withFileTypes: true }).flatMap(e => /^(\.git|AML_cohort|node_modules|tests|media|data)$/.test(e.name) ? [] : e.isDirectory() ? walk(path.join(d, e.name)) : [path.join(d, e.name)]);
  for (const f of walk(ROOT)) { const n = path.relative(ROOT, f); assert.ok(!/\.kgml$/i.test(f), n); if (fs.statSync(f).size > 5e6) continue; const s = fs.readFileSync(f, 'latin1'); assert.ok(!/<pathway name="path:/.test(s), `${n} holds a KEGG map`); assert.ok(!/\b(sk-ant-[\w-]{20,}|sk-(proj-)?[A-Za-z0-9]{32,}|AIza[\w-]{35}|gh[pousr]_[A-Za-z0-9]{36})/.test(s), `${n} seems to hold a key`); }
});

test('the copy of EASY-Pickings has a card for every set', () => {
  const { epGmt, epCards } = pageFns(['epGmt', 'epCards']), P = packs('easypickings'), R = epGmt(text(P.ep_gmt)), C = epCards(text(P.ep_cards)); assert.ok(R.length >= 14); assert.match(text(P.ep_version).trim(), /^\d+(\.\d+)+$/);
  for (const [n, ...g] of R) { assert.ok(g.length >= 5, n); assert.ok(g.every(x => /^[A-Z0-9][\w.-]*$/i.test(x)), n + ' gene symbols'); const c = C.get(n); for (const k of ['id', 'means', 'other_causes', 'cannot_tell', 'status', 'measured_in']) assert.ok(c?.[k], `${n} has no ${k}`); assert.equal(c.species, 'human', n); }
});

test('the chat has its citation checker', () => { const c = vm.createContext({}); vm.runInContext(read('refs.js') + ';this.R=Refs', c); const f = c.R.find('Tan et al. 2017 (PMID 28285833) agrees. Smith et al. (2020) does not.'); assert.equal(f.ids[0].id, '28285833'); assert.equal(f.bare[0].name, 'Smith'); });
test('paper search in the chat fills the list that citations are checked against', () => { const c = read('chat.js'); assert.match(c, /const papers = new Map\(\)/); assert.ok(c.indexOf('const papers') < c.indexOf('papers.set(')); });
