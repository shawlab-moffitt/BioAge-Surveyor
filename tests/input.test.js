// What people give the page: clinical tables, web addresses and KEGG files. The KEGG map here is invented, not taken from KEGG.
'use strict';
const test = require('node:test'), assert = require('node:assert/strict'), zlib = require('zlib'), { pageFns, buf } = require('./helpers.js');
const at = (href, names, env) => pageFns(names, { location: new URL(href), ...env });

test('clinical tables: tabs, commas inside quotes, comments and a byte order mark', () => {
  const { parseTab } = pageFns(['parseTab']); assert.deepEqual(parseTab('\uFEFF#note\nid\tage\r\nA\t61\r\n\r\n'), [['id', 'age'], ['A', '61']]);
  assert.deepEqual(parseTab('id,site\nA,"Tampa, FL"\nB,x'), [['id', 'site'], ['A', 'Tampa, FL'], ['B', 'x']]);
});
test('events and missing values are read from the usual spellings', () => {
  const { evt, isNA } = pageFns(['isNA', 'evt']);
  for (const v of ['1', '1.0', 'Dead', 'DECEASED', '1:DECEASED', 'yes', 'TRUE']) assert.equal(evt(v), 1, v);
  for (const v of ['0', 'Alive', 'LIVING', '0:LIVING', 'No', 'censored']) assert.equal(evt(v), 0, v);
  for (const v of ['', 'NA', 'n/a', 'Unknown', '[Not Available]', '2', 'maybe', null]) assert.ok(Number.isNaN(evt(v)), String(v));
  assert.equal(isNA('0'), false);
});
test('sample, time and event columns are recognized', () => {
  const { guess } = pageFns(['isNA', 'evt', 'guess']), h = ['age_at_diagnosis', 'Patient', 'OS_MONTHS', 'OS_STATUS', 'TP53_mutation'], r = [['61', 'A', '10.5', '1:DECEASED', '0'], ['50', 'B', '20', '0:LIVING', '1'], ['44', 'C', '7', '0:LIVING', '1']];
  const q = guess(h, r, ['A', 'B', 'C']); assert.equal(q.sample, 'Patient'); assert.deepEqual(q.time, ['OS_MONTHS']); assert.deepEqual(q.event, ['OS_STATUS']); assert.deepEqual(q.feat, ['age_at_diagnosis', 'TP53_mutation']);
});
test('GitHub, Google Sheets and Dropbox links become direct file addresses', () => {
  const { fixUrl } = at('https://shawlab-moffitt.github.io/BioAge-Surveyor/', ['fixUrl']);
  assert.equal(fixUrl('https://github.com/lab/repo/blob/main/data/x.txt'), 'https://raw.githubusercontent.com/lab/repo/main/data/x.txt');
  assert.equal(fixUrl('https://docs.google.com/spreadsheets/d/abc_1/edit#gid=42'), 'https://docs.google.com/spreadsheets/d/abc_1/export?format=tsv&gid=42');
  assert.equal(fixUrl('https://www.dropbox.com/s/k/x.txt?dl=0'), 'https://dl.dropboxusercontent.com/s/k/x.txt');
  assert.equal(fixUrl('data/x.txt'), 'https://shawlab-moffitt.github.io/BioAge-Surveyor/data/x.txt');
  assert.throws(() => fixUrl('http://example.org/x.txt'), /https/); assert.throws(() => fixUrl('javascript:alert(1)'), /https/); assert.throws(() => fixUrl('ftp://example.org/x'), /https/);
});

// just enough of the browser's XML reader for a KEGG file
class DOMParser { parseFromString(s) {
  const mk = (n, a) => ({ localName: n, children: [], getAttribute: k => a[k] ?? null }), top = mk('#', {}), st = [top]; let bad = false;
  for (const [, end, n, a, self] of s.matchAll(/<(\/?)([A-Za-z]\w*)((?:\s+\w+="[^"]*")*)\s*(\/?)>/g)) { if (end) { if (st.pop()?.localName !== n) bad = true; continue; }
    const e = mk(n, Object.fromEntries([...a.matchAll(/(\w+)="([^"]*)"/g)].map(m => [m[1], m[2]]))); st.at(-1)?.children.push(e); if (!self) st.push(e); }
  if (st.length !== 1 || top.children.length !== 1) bad = true; return { documentElement: top.children[0] || mk('none', {}), querySelector: () => bad ? {} : null };
} }
const box = (id, name, type, label, x, y, extra = '') => `<entry id="${id}" name="${name}" type="${type}"><graphics name="${label}" x="${x}" y="${y}" type="${type === 'compound' ? 'circle' : 'rectangle'}" width="46" height="17"/>${extra}</entry>`;
const link = (a, b, ...t) => `<relation entry1="${a}" entry2="${b}" type="PPrel">${t.map(n => `<subtype name="${n}" value="x"/>`).join('')}</relation>`;
const KGML = `<?xml version="1.0"?>\n<!DOCTYPE pathway SYSTEM "x">\n<!-- Creation date: Mar 3, 2021 10:00:00 +0900 (GMT+9) -->\n<pathway name="path:hsa99999" org="hsa" number="99999" title="Invented map">${
  box(1, 'hsa:1 hsa:2', 'gene', 'AAA, X1...', 100, 100) + box(2, 'hsa:3', 'gene', 'OLDC', 200, 100) + box(3, 'hsa:4', 'gene', 'DDD', 300, 100) + box(4, 'cpd:C00001', 'compound', 'C00001', 100, 200) + box(5, 'path:hsa00001', 'map', 'Next', 300, 200) + box(6, 'path:hsa99999', 'map', 'TITLE:Invented map', 50, 20)
  }<entry id="7" name="undefined" type="group"><graphics x="0" y="0" type="rectangle"/><component id="2"/><component id="3"/></entry>${
  link(1, 2, 'activation', 'phosphorylation') + link(2, 3, 'inhibition') + link(1, 3, 'phosphorylation') + link(1, 7, 'binding/association')}</pathway>`;
const Z = { id: new Map([['1', ['AAA']], ['2', ['BBB']], ['3', ['NEWC', 'OLDC']], ['4', ['DDD']]]), alt: new Map() };
const parser = have => pageFns(['kgParse', 'kgRep'], { DOMParser, S: { gset: new Set(have) } });

test('a KEGG map is read into boxes, groups and arrows', () => {
  const { kgParse } = parser(['AAA', 'BBB', 'NEWC', 'DDD']), o = kgParse(KGML, Z); assert.deepEqual([o.id, o.t, o.org, o.yr], ['hsa99999', 'Invented map', 'hsa', '2021']);
  assert.deepEqual(o.n.map(n => [n[0], n[6]]), [['AAA', 1], ['OLDC', 1], ['DDD', 1], ['C00001', 4], ['Next', 2]], 'the title box is left out'); assert.deepEqual(o.n[0][7], ['AAA', 'BBB']); assert.equal(o.g.length, 1);
  assert.deepEqual(o.e.map(e => e[1]), [1, 2, 4, 0], 'activates, inhibits, modifies, binds');
});
test('older gene symbols are used when the cohort has them', () => { assert.equal(parser(['OLDC']).kgParse(KGML, Z).n[1][1], 'OLDC'); assert.equal(parser(['NEWC']).kgParse(KGML, Z).n[1][1], 'NEWC'); });
test('a box with several genes shows the one with the highest average expression', () => { const { kgParse, kgRep } = parser(['AAA', 'BBB']), n = kgRep(kgParse(KGML, Z), new Map([['AAA', { g: 'AAA', m: 2 }], ['BBB', { g: 'BBB', m: 9 }]])).n[0]; assert.equal(n[1], 'BBB'); assert.deepEqual(n[8], ['AAA']); });
test('a cut-off KEGG file is refused', () => assert.throws(() => parser([]).kgParse(KGML.slice(0, -300), Z), /not a complete KEGG map/));

function zip(files) { const L = [], C = []; let at = 0; for (const [name, body, pack] of files) { const n = Buffer.from(name), raw = Buffer.from(body), d = pack ? zlib.deflateRawSync(raw) : raw, h = Buffer.alloc(30), c = Buffer.alloc(46);
  h.writeUInt32LE(0x04034b50, 0); h.writeUInt16LE(pack ? 8 : 0, 8); h.writeUInt32LE(d.length, 18); h.writeUInt32LE(raw.length, 22); h.writeUInt16LE(n.length, 26);
  c.writeUInt32LE(0x02014b50, 0); c.writeUInt16LE(pack ? 8 : 0, 10); c.writeUInt32LE(d.length, 20); c.writeUInt32LE(raw.length, 24); c.writeUInt16LE(n.length, 28); c.writeUInt32LE(at, 42); L.push(h, n, d); C.push(c, n); at += 30 + n.length + d.length; }
  const c = Buffer.concat(C), e = Buffer.alloc(22); e.writeUInt32LE(0x06054b50, 0); e.writeUInt16LE(files.length, 8); e.writeUInt16LE(files.length, 10); e.writeUInt32LE(c.length, 12); e.writeUInt32LE(at, 16); return Buffer.concat([...L, c, e]); }
test('maps are taken out of a zip, compressed or not, and other files are skipped', async () => {
  const { unzipMaps } = pageFns(['unzipMaps']), f = b => ({ name: 'maps.zip', arrayBuffer: async () => buf(b) });
  const r = await unzipMaps(f(zip([['m/a.xml', KGML, true], ['m/b.kgml', KGML, false], ['readme.txt', 'x', false], ['__MACOSX/m/._a.xml', 'x', false]]))); assert.deepEqual(r.map(q => q[0]), ['a.xml', 'b.kgml']); assert.ok(r.every(q => q[1] === KGML));
  await assert.rejects(unzipMaps(f(Buffer.alloc(100))), /not a complete zip/);
});

const loader = () => pageFns(['isNA', 'evt', 'parseTab', 'guess', 'mateOf', 'unitOf', 'joinClin', 'EPS', 'outOf', 'outRows', 'pairUp', 'cmpNorm'], { S: { roles: { event: [] } } });
test('clinical rows are joined to samples, once each, even when separators differ', () => {
  const { joinClin } = loader(), t = 'id\tOS_MONTHS\tOS_STATUS\nP-1\t10\t1\nP-1\t99\t0\nP-3\t7\t0\nP-2\t5\t1\nP-9\t6\t1', J = joinClin(t, null, ['P.3', 'P.1', 'P.2']);
  assert.deepEqual(J.names, ['P-1', 'P-3', 'P-2']); assert.deepEqual(J.col, [1, 0, 2]); assert.throws(() => joinClin(t, null, ['X', 'Y']), /No sample names match/); assert.throws(() => joinClin('id\tage\nA\t5', null, ['A']), /survival time and event/);
});
test('outcomes are chosen by kind, with their unit, and rows without one are dropped', () => {
  const { joinClin, outOf, outRows } = loader(), J = joinClin('id\tPFS_MONTHS\tPFS_STATUS\tOS_MONTHS\tOS_STATUS\tsite\nA\t2\t1\t10\t1\tx\nB\t3\t0\tNA\t0\ty\nC\t4\t1\t12\t0\ty\nD\t6\t0\t20\t1\tx', null, ['A', 'B', 'C', 'D']);
  assert.deepEqual(outOf(J.roles, 'OS'), { t: 'OS_MONTHS', e: 'OS_STATUS', u: '30.4375' }); assert.equal(outOf(J.roles, 'own').t, 'PFS_MONTHS'); assert.equal(outOf(J.roles, 'DSS'), null);
  assert.deepEqual(outRows(J, outOf(J.roles, 'OS')), { i: [0, 2, 3], t: [304.375, 365.25, 608.75], e: [1, 0, 1] }); assert.deepEqual(outRows(J, { ...outOf(J.roles, 'PFS'), f: 'site', v: 'y' }).i, [1, 2]);
});
test('several files are paired by the samples they share', () => {
  const { pairUp } = loader(), a = [['id', 'OS_time', 'OS'], ['S1', '4', '1'], ['S2', '5', '0']], b = [['x', 'pid'], ['1', 'T.1'], ['2', 'T.2']], par = [['id', 'SampleName'], ['OS_time', 'SurvivalTime'], ['OS', 'SurvivalID']];
  assert.deepEqual(pairUp([['Gene', 'T-1', 'T-2'], ['Gene', 'S1', 'S2'], ['Gene', 'Q1']], [a, b], [par]), [{ clin: 1, par: -1 }, { clin: 0, par: 0 }, { clin: -1, par: -1 }]);
});
test('TCGA barcodes of one patient are recognized as the same', () => { const { cmpNorm } = loader(); assert.equal(cmpNorm('TCGA-AB-2803-03A'), cmpNorm('TCGA.AB.2803')); assert.notEqual(cmpNorm('TCGA-AB-2803'), cmpNorm('TCGA-AB-2804')); assert.equal(cmpNorm('GSM-1'), 'GSM1'); });

const bea = () => pageFns(['zBlocks', 'zRow', 'zFix']);
test('BEACON: a gene is looked for in the right part of a sorted file, then beside it', () => {
  const { zBlocks, zRow } = bea(), ix = '7A5|BAX|CD8A|KRT5'; assert.deepEqual(zBlocks(ix, 'CD4', 'x'), [1, 2, 0]); assert.deepEqual(zBlocks(ix, 'CD8A', 'x'), [2, 3, 1]); assert.deepEqual(zBlocks(ix, 'ZZZ3', 'x'), [3, 2]);
  assert.deepEqual(zRow('8\t9\n"CD4"\t1.5\t2\r\n"CD40"\t3\t4', 'CD4', false), [1.5, 2]); assert.equal(zRow('CD4\t1\nCD40\t3', 'CD4', false), null, 'the first line of a part may be cut'); assert.deepEqual(zRow('CD4\t1\nCD40\t3', 'CD4', true), [1]);
});
test('BEACON: a survival event coded the wrong way round is corrected, and a right one is left alone', () => {
  const { zFix } = bea(), make = (a, b, w) => [['OrigMetaID_JD', 'OS', 'DSS', 'OS.time_Days', 'clinical_outcome_JD'], ...Array.from({ length: 12 }, (_, i) => ['S' + i, i % 3 ? a : b, i % 3 ? a : i === 3 ? a : b, String(100 + i), i % 3 ? w[0] : w[1]])], ev = o => o.clin.split('\n').slice(1).map(l => l.split('\t')[1]).join('');
  for (const w of [['alive w/o disease', 'dead from disease'], ['Censored', 'Uncensored']]) { const wrong = zFix(make('1', '0', w)), right = zFix(make('0', '1', w)); assert.equal(wrong.flip, true); assert.equal(right.flip, false); assert.equal(ev(wrong), ev(right)); assert.equal(ev(right), '100100100100'); }
  const o = zFix(make('0', '1', ['NA', 'NA'])); assert.equal(o.flip, false, 'no description, no change'); assert.match(o.par, /DSS\.time_Days\tSurvivalTime/);
});
test('BEACON: the index covers each file', () => { const S = require('./helpers.js').pageData('ZS'), n = { GSE13507: 199, GSE31684: 72, GSE32894: 174, GSE48075: 116, GSE48276: 55, GSE69795: 14, GSE70691: 11, IMvigor210: 194, BCAN: 53 }; for (const z of S) assert.equal(z.ix.split('|').length, n[z.id], z.id); });

test('EASY-Pickings: sets, cards and direction', () => {
  const { epGmt, epCards, epDown, epShort } = pageFns(['epGmt', 'epCards', 'epDown', 'epShort']);
  assert.deepEqual(epGmt('A_UP\tEP-H-1 v1 draft; what?\tIL2\tMYC\tMYC\r\n\nB_DN\tabout\n<html>\tx\ty\n'), [['A_UP', 'IL2', 'MYC']], 'the description is not a gene, and other text is ignored');
  const c = epCards('name\tid\tmeans\nA_UP\tEP-H-1\tMore of A\n'); assert.equal(c.get('A_UP').means, 'More of A'); assert.equal(c.get('A_UP').id, 'EP-H-1');
  for (const [n, d] of [['X_8H_DN_FROM_MOUSE', 1], ['X_8H_UP', 0], ['X_TIME_0hr_2hrNC_8hrDN_16hrNC', 1], ['X_TIME_0hr_2hrUP_8hrDN', 0], ['X_TIME_GRADUAL_DN_FROM_MOUSE', 1], ['X_DNA_REPAIR', 0]]) assert.equal(epDown(n), !!d, n);
  const L = ['TAN2017_TCELL_ACTIVATION_8H_UP_FROM_MOUSE', 'TAN2017_TCELL_TIME_0hr_2hrNC_8hrUP_16hrUP_FROM_MOUSE']; assert.deepEqual(L.map(n => epShort(n, L)), ['ACTIVATION 8H UP', '2hrNC 8hrUP 16hrUP']); assert.equal(epShort(L[0], [...L, 'LEE2020_BCELL_X_UP']), 'TCELL ACTIVATION 8H UP');
});

test('the links of a diagram are read as words for the chat', () => {
  const { wpLinks } = pageFns(['wpLinks']), n = (l, x, y, k = 1) => [l, k === 1 ? l : '', x, y, 40, 20, k];
  const o = { n: [n('A', 0, 0), n('B1', 200, 0), n('B2', 200, 30), n('Drug', 0, 200, 3)], g: [[170, -20, 60, 70, 0], [900, 900, 10, 10, 0]], e: [[[20, 0, 170, 15], 1, 0, 0, 0], [[0, 190, 0, 10], 2, 0, 1, 0], [[180, 30, 20, 0], 0, 1, 0, 0], [[500, 500, 600, 600], 1, 0, 0, 0]] };
  assert.deepEqual([...wpLinks(o)], ['A activates B1/B2', 'Drug inhibits A (indirect)', 'A activates B2'], 'groups, dashes, reversed arrows, and lines that touch nothing');
});
test('a chat answer becomes report paragraphs', () => { const { ansParas } = pageFns(['ansParas']); assert.deepEqual(ansParas('## Result\n\n**SOS2** is lower.\n- HR 0.50\n1. next'), [['h', 'Result'], ['p', 'SOS2 is lower.'], ['li', 'HR 0.50'], ['li', '1. next']]); });
