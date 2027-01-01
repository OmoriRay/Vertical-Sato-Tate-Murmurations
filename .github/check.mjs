import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { existsSync, readFileSync, readdirSync, statSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const version = '5.0.0';
const date = '2027-01-01';
const authors = ['omoriray'];
const read = path => readFileSync(path, 'utf8');
const problems = /warning:|(?:LaTeX|Package \S+|Class \S+) Warning|Overfull|Underfull|already defined|duplicate (?:anchor|destination)|undefined (?:references|citations)|Missing character:|^!|^error:/im;

function inspect(path) {
  if (statSync(path).isDirectory()) {
    for (const name of readdirSync(path)) inspect(join(path, name));
    return;
  }
  if (path.toLowerCase().endsWith('.pdf')) return;
  const bytes = readFileSync(path);
  const bad = bytes.findIndex(b => b > 127 || b === 0);
  assert.equal(bad, -1, path + ' invalid text byte at ' + bad);
  if (path.endsWith('.log')) assert.doesNotMatch(read(path), problems, path);
}
for (const path of ['paper', 'scripts', 'README.md', 'CITATION.cff', '.zenodo.json', '.github', '.gitignore']) {
  inspect(path);
}

const main = read('paper/main.tex');
const submission = read('paper/tlms-submission.tex');
assert.ok(main === submission, 'Manuscript sources must be identical');
const body = main.replace(/(?<!\\)%.*$/gm, '');
assert.deepEqual(body.match(/\\author\b[^\r\n]*/g), ['\\author{omoriray}']);
assert.deepEqual(body.match(/pdfauthor\s*=\s*\{[^}]*\}/g), ['pdfauthor={omoriray}']);
assert.equal(body.match(/\\begin\{theorem\}/g)?.length, 3);
assert.ok(body.includes('\\begin{remark}[Conditional comparison with elliptic curves]'));
assert.ok(body.includes('\\begin{equation}\\label{sieved}'));
assert.ok(body.split('\\section*{Data and Code Availability}')[1].includes('\\eqref{sieved}'));
for (const path of ['paper/main.tex', 'README.md', 'CITATION.cff', '.zenodo.json', '.github/workflows/ci.yml']) {
  assert.doesNotMatch(read(path), /\b(?:draft|pending|placeholder|TBD|TODO|template)\b|sign[- ]off|Theorem[~ ]D\b|th:d\b/i, path);
}
for (const path of ['paper/main.tex', 'README.md', 'scripts/verify_certificates.py']) {
  assert.doesNotMatch(read(path), /40['\u2032\u2019]|\\tag\*?\{/, path);
}
assert.ok(main.includes('\\date{January 1, 2027 (v' + version + ')}'));
assert.match(body, /\\usepackage\[[^\]]*\bhypertexnames=false\b[^\]]*\]\{hyperref\}/);
assert.ok(body.includes('The accompanying v' + version + ' repository'));
assert.ok(body.includes(authors[0] + ' is the sole responsible author'));
assert.ok(body.includes('OpenAI and Gemini assisted'));
for (const stem of ['main', 'tlms-submission']) {
  const pdf = readFileSync('paper/' + stem + '.pdf');
  assert.equal(pdf.subarray(0, 5).toString(), '%PDF-', stem);
  assert.match(pdf.subarray(-64).toString('latin1'), /startxref\s+\d+\s+%%EOF\s*$/, stem);
}
const logs = ['paper/main.log', 'paper/tlms-submission.log'].filter(existsSync);
if (logs.length) {
  assert.equal(logs.length, 2, 'Rebuild both manuscripts with --keep-logs');
  const pages = logs.map(path => {
    const output = read(path).match(/Output written on \S+ \((\d+) pages?,/);
    assert.ok(output, 'Incomplete TeX log ' + path);
    return Number(output[1]);
  });
  assert.equal(pages[0], pages[1], 'Manuscript page counts differ');
  assert.ok(read('README.md').includes(pages[0] + ' pages each'), 'Update PDF page count');
  console.log('PASS two clean TeX logs, ' + pages[0] + ' pages each');
}

function keys(source, pattern) {
  return [...source.matchAll(pattern)].flatMap(m => m[1].split(',').map(x => x.trim()));
}
{
  const tex = body;
  assert.doesNotMatch(main, /\.(?:py|mjs)\b|(?:\bscripts|\.github)[\\/]/i,
    'Raw script filename or repository path in manuscript');
  const labels = keys(tex, /\\label\{([^}]+)\}/g);
  const bib = keys(tex, /\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}/g);
  const cites = keys(tex, /\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g);
  const refs = keys(tex, /\\(?:eqref|ref|pageref|autoref|cref|Cref)\*?\{([^}]+)\}/g);
  assert.equal(new Set(labels).size, labels.length, 'Duplicate label');
  assert.equal(new Set(bib).size, bib.length, 'Duplicate bibliography key');
  assert.ok(bib.length >= 10);
  assert.ok(tex.indexOf('\\subsection*{Methodology and AI Assistance Disclosure}') > 0 &&
    tex.indexOf('\\subsection*{Methodology and AI Assistance Disclosure}') < tex.indexOf('\\begin{theorem}'));
  console.log(bib.length + ' entries, ' + cites.length + ' citations');
  for (const key of refs) assert.ok(labels.includes(key), 'Unresolved reference ' + key);
  for (const key of cites) assert.ok(bib.includes(key), 'Unresolved citation ' + key);
  for (const key of bib) assert.ok(cites.includes(key), 'Uncited entry ' + key);
}
const metadata = JSON.parse(read('.zenodo.json'));
assert.equal(metadata.version, version);
assert.ok(main.includes('pdftitle={' + metadata.title + '}'));
assert.equal(main.match(/\\title\[[^\]]+\]\{([^}]+)\}/)[1].replace(/\s+/g, ' ').replace('--', '-'),
  metadata.title);
assert.equal(metadata.publication_date, date);
assert.deepEqual(metadata.creators.map(x => x.name), authors);
const cff = read('CITATION.cff');
assert.ok(cff.includes('version: ' + version) && cff.includes('date-released: ' + date));
assert.deepEqual([...cff.matchAll(/^\s*title: "(.+)"$/gm)].map(m => m[1]),
  [metadata.title, metadata.title]);
assert.ok(cff.includes('Preprint v' + version + ', January 1, 2027.'));
for (const bound of ['2/3', '1/9', '1/356', '3/4', '1/184']) {
  assert.ok(body.includes('<' + bound), 'Missing manuscript bound ' + bound);
  for (const source of [metadata.description, read('README.md')]) {
    assert.ok(source.includes('< ' + bound), 'Missing release bound ' + bound);
  }
}
for (const path of ['README.md', '.github/workflows/ci.yml', '.gitignore']) {
  const data = read(path);
  for (const token of [version, date, ...authors]) assert.ok(data.includes(token), path + ' missing ' + token);
}
assert.deepEqual([...cff.matchAll(/^\s*-\s+name:\s*(.+)$/gm)].map(m => m[1]), [...authors, ...authors]);
assert.doesNotMatch(cff, /(?:family|given)-names?:/);
assert.ok(read('README.md').includes(authors[0] + ' | ' + date));
assert.ok(body.includes('Y_5=X^{9/2+\\delta}'));
for (const source of [metadata.description, read('README.md')]) {
  assert.ok(source.includes('X^(9/2+delta)'));
}
for (const source of [metadata.description, read('README.md')]) {
  for (const value of ['36/35', '0.213037 < v_* < 0.213038', 'sqrt(8/35)/pi', '2/(3 pi)', 'sqrt(3)/(2 pi)']) {
    assert.ok(source.includes(value), 'Missing v4 result ' + value);
  }
}
for (const [script, suite] of [
  ['scripts/verify_certificates.py', '3.0.0'],
  ['scripts/verify_v3.py', '3.0.0'],
  ['scripts/verify_v4.py', version],
  ['scripts/verify_short.py', version],
]) {
  assert.ok(read(script).split('\n')[0].includes('v' + suite));
  assert.ok(read('README.md').includes('python -B ' + script));
  execFileSync('python', ['-B', script], { stdio: 'inherit' });
}
console.log('PASS ASCII, manuscript sync, labels, citations, release metadata and available logs');
