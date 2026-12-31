// Shared by the tests. The code under test is read out of index.html, so the tests check the page that people open.
'use strict';
const fs = require('fs'), path = require('path'), zlib = require('zlib'), assert = require('node:assert/strict');
const ROOT = path.join(__dirname, '..'), file = (...p) => path.join(ROOT, ...p), read = (...p) => fs.readFileSync(file(...p), 'utf8');
const HTML = read('index.html'), LINES = HTML.split('\n');

// a top-level definition in the page: its first line, and the indented lines that follow
function source(name) {
  const i = LINES.findIndex(l => l.startsWith(`const ${name}=`) || l.startsWith(`function ${name}(`));
  assert.ok(i >= 0, `index.html no longer defines ${name} at the start of a line. Update tests/helpers.js or the test.`);
  if (LINES[i].startsWith('function')) { let j = i; while (!/^(return E)?\}$/.test(LINES[j])) j++; return LINES.slice(i, j + 1).join('\n'); }
  let j = i + 1; while (LINES[j]?.startsWith(' ')) j++;
  return LINES.slice(i, j).join('\n');
}
// page functions by name, with stand-ins for whatever they use from the browser
const pageFns = (names, env = {}) => new Function(...Object.keys(env), names.map(source).join('\n') + `\nreturn{${names.join()}}`)(...Object.values(env));
// a table written into the page as JSON, such as the list of cohorts
function pageData(name) {
  const s = source(name).replace(/^const \w+=/, ''); let depth = 0, quoted = false;
  for (let i = 0; i < s.length; i++) { const c = s[i]; if (quoted) { if (c === '\\') i++; else if (c === '"') quoted = false; continue; }
    if (c === '"') quoted = true; else if (c === '[' || c === '{') depth++; else if ((c === ']' || c === '}') && !--depth) return JSON.parse(s.slice(0, i + 1)); }
  throw Error(`${name} in index.html is not a complete table`);
}

const E = new Function(source('ENGINE') + '\nreturn ENGINE()')();
// the page's background worker, run here directly. call() has the same meaning as on the page
function worker() {
  const wait = new Map(); let id = 0;
  const post = m => { const w = wait.get(m.id); if (!w) return; wait.delete(m.id); m.err ? w[1](Error(m.err)) : w[0](m.ok); };
  const send = new Function('E', 'postMessage', 'let onmessage;' + source('WORKER') + '\nWORKER();return onmessage')(E, post);
  return (fn, arg) => new Promise((a, b) => { wait.set(++id, [a, b]); send({ data: { id, fn, arg } }); });
}

// data files: PACK("name","<gzip as base64>")
const packs = f => { const o = {}; new Function('PACK', read('data', f + '.js'))((k, s) => { o[k] = s; }); return o; };
const text = s => zlib.gunzipSync(Buffer.from(s, 'base64')).toString();
const rows = s => s.replace(/\r/g, '').trim().split('\n').map(l => l.split('\t'));
const embedded = k => new RegExp(`"${k}": "([A-Za-z0-9+/=]{1000,})"`).exec(HTML)[1];
const buf = s => { const b = Buffer.from(s); return b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength); };

// largest difference allowed is relative for numbers above 1 and absolute below
function near(got, want, tol = 1e-6, what = '') {
  const a = [got].flat(9), b = [want].flat(9).map(x => x == null ? NaN : +x);
  assert.equal(a.length, b.length, `${what}: ${a.length} values, expected ${b.length}`);
  a.forEach((x, i) => { if (x == null) x = NaN; if (Number.isNaN(x) && Number.isNaN(b[i])) return;
    const d = Math.abs(x - b[i]) / Math.max(1, Math.abs(b[i])); assert.ok(d <= tol, `${what || 'value'} [${i}] is ${x}, expected ${b[i]}`); });
}
// p-values can be tiny, so compare them relative to their own size
const nearP = (got, want, tol = 1e-5, what = 'p') => [got].flat().forEach((x, i) => { const y = [want].flat()[i]; assert.ok(Math.abs(x - y) <= tol * Math.max(y, 1e-12), `${what} [${i}] is ${x}, expected ${y}`); });

// the bile duct example, with genes in the page's order
let ex; const example = () => ex ||= (() => {
  const P = packs('example_tcga_chol'), T = rows(text(P.ex_expr)), samples = T[0].slice(1).map(s => s.trim()), n = samples.length;
  const R = T.slice(1).sort((a, b) => a[0] < b[0] ? -1 : 1), v = new Float64Array(R.length * n), at = new Map();
  R.forEach((r, i) => { at.set(r[0], i); for (let j = 0; j < n; j++) v[i * n + j] = +r[j + 1]; });
  const C = rows(text(P.ex_clin)), by = new Map(C.slice(1).map(r => [r[0], r])), col = k => samples.map(s => by.get(s)[C[0].indexOf(k)]);
  const sets = new Map(rows(text(embedded('hallmark'))).map(r => [r[0], r.slice(1)]));
  return { P, samples, at, sets, cols: samples.map((_, i) => i), M: { v, n, p: R.length }, time: col('OS.time').map(Number), event: col('OS').map(Number), age: col('age_at_initial_pathologic_diagnosis').map(Number),
    male: col('gender').map(x => +(x === 'MALE')), late: col('ajcc_path_tumor_stage_simplified_v2').map(x => +(x === 'Stage_III/IV')), stage: col('ajcc_path_tumor_stage_simplified') };
})();
module.exports = { ROOT, HTML, LINES, E, file, read, source, pageFns, pageData, worker, packs, text, rows, embedded, buf, near, nearP, example };
