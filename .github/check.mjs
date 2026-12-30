import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { closeSync, existsSync, readdirSync, openSync, readFileSync, unlinkSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { inflateSync } from 'node:zlib';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const read = path => readFileSync(path, 'latin1');
const bases = ['paper/main', 'paper/tlms-submission'];
const windows = process.platform === 'win32';
const env = { ...process.env, PYTHONUNBUFFERED: '1', SOURCE_DATE_EPOCH: '1798588800' };
if (windows) env.FONTCONFIG_FILE = join(process.cwd(), '.github/fonts.conf');

// File descriptors work even when the Windows runner denies child pipes.
function run(command, args, log, binary = false) {
  const path = log ?? 'paper/check-' + process.pid + '.log';
  const fd = openSync(path, log ? 'w' : 'wx');
  try {
    let result;
    try {
      result = spawnSync(command, args, { env, stdio: ['ignore', fd, binary ? 'inherit' : fd] });
    } finally {
      closeSync(fd);
    }
    if (result.error) throw result.error;
    const output = readFileSync(path, binary ? 'latin1' : 'utf8');
    assert.equal(result.status, 0, command + ' failed\n' + (binary ? '' : output));
    return output;
  } finally {
    if (!log) unlinkSync(path);
  }
}

const git = (...args) => run('git', ['-c', 'safe.directory=' + process.cwd().replaceAll('\\', '/'),
  ...args], undefined, true);
const repository = existsSync('.git');
const files = repository
  ? git('ls-files', '-z', '--cached', '--others', '--exclude-standard')
      .split('\0').filter(Boolean).map(name => Buffer.from(name, 'latin1').toString('utf8'))
  : readdirSync('.', { recursive: true, withFileTypes: true })
      .filter(entry => entry.isFile()).map(entry => join(entry.parentPath, entry.name));
const ascii = (s, path) => assert.doesNotMatch(s, /[^\t\n\r\x20-\x7e]/, path);
// A failed local TeX run can leave raw PDFs. Check those after conversion.
for (const path of files) {
  if (repository || !bases.some(base => path === join(base + '.pdf'))) ascii(read(path), path);
}

const sources = bases.map(base => read(base + '.tex'));
assert(sources[0] === sources[1], 'TeX sources differ');
for (const src of sources) {
  assert.deepEqual(src.match(/^% (?:BEGIN|END)_DISCLOSURE\r?$/gm)?.map(s => s.trim()),
    ['% BEGIN_DISCLOSURE', '% END_DISCLOSURE']);
  const block = /^% BEGIN_DISCLOSURE\r?\n([\s\S]+?)^% END_DISCLOSURE\r?$/m.exec(src);
  assert(block && block[1].includes('omoriray') && block[1].includes('AI assistance'));
  assert.doesNotMatch(src, /check\.mjs|\.github/);
  const tex = src.replace(/(?<!\\)%.*/g, '');
  const keys = pattern => [...tex.matchAll(pattern)].map(m => m[1]);
  const labels = keys(/\\label\{([^}]+)\}/g);
  const bibliography = keys(/\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}/g);
  assert.equal(new Set(labels).size, labels.length, 'Duplicate label');
  assert.equal(new Set(bibliography).size, bibliography.length, 'Duplicate citation key');
  for (const label of keys(/\\(?:eqref|ref|pageref)\*?\{([^}]+)\}/g))
    assert(labels.includes(label), 'Undefined reference ' + label);
  for (const group of keys(/\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g))
    for (const key of group.split(',')) assert(bibliography.includes(key.trim()), 'Undefined citation ' + key);
}
const meta = JSON.parse(read('.zenodo.json'));
assert.deepEqual(meta.creators, [{ name: 'omoriray' }]);
assert(meta.description.includes('OpenAI Codex') && read('README.md').startsWith('# ' + meta.title));
assert.equal(meta.version, '2.0.0');
assert.equal(read('README.md').split(/\r?\n/)[2],
  '[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25775447.svg)](https://doi.org/10.5281/zenodo.25775447)');
assert(read('README.md').includes('version ' + meta.version + ','));
assert.equal(meta.publication_date, '2026-12-30');
assert(meta.description.includes('Google Gemini'));
// JSON is a YAML subset. Check the parsed CFF 1.2.0 record and the
// preferred work separately. "preprint" is a status in this schema.
const cff = JSON.parse(read('CITATION.cff'));
const work = { title: meta.title, authors: [{ 'family-names': meta.creators[0].name }],
  version: meta.version };
assert.equal(cff['cff-version'], '1.2.0');
assert.equal(cff.type, 'software');
assert.equal(cff.license, meta.license);
assert.equal(cff['date-released'], meta.publication_date);
assert.equal(cff.abstract, meta.description);
assert.equal(typeof cff.message, 'string');
assert(cff.message.trim());
for (const [key, value] of Object.entries(work)) assert.deepEqual(cff[key], value);
assert.deepEqual(cff['preferred-citation'], {
  ...work, type: 'unpublished', status: 'preprint', 'date-published': meta.publication_date
});
for (const tool of ['OpenAI Codex', 'Google Gemini'])
  for (const text of [sources[0], read('README.md'), cff.abstract])
    assert(text.includes(tool), 'Missing disclosure for ' + tool);
console.log('ASCII, metadata and edition sync passed.');

const python = windows ? 'python' : 'python3';
const summary = run(python, ['-B', 'scripts/verify_certificates.py']);
process.stdout.write(summary);
const [, checks, mutations, suites] =
  /PASS: (\d+) assertions, (\d+) mutations caught, (\d+) suites/.exec(summary);
assert.equal(Number(checks), 15151);
assert.equal(Number(mutations), 44);
assert.equal(Number(suites), 25);
assert.deepEqual([...summary.matchAll(/^Rejected mutation (\d+):/gm)].map(m => Number(m[1])),
  Array.from({ length: Number(mutations) }, (_, i) => i + 1));
// The citation files record the released v2 results. Check the draft separately.
const draft = [...bases.map(b => b + '.tex'), 'README.md'];
for (const path of [...draft, '.zenodo.json', 'CITATION.cff']) {
  const doc = read(path).replace(/\s+/g, ' ');
  const kind = path.endsWith('.tex') ? 'Python' : 'verification';
  const counts = (n, a, m) => n + ' ' + kind + ' suites pass ' + a +
    ' assertions and detect all ' + m + ' mutations';
  assert(doc.includes(counts(22, 12805, 31)), 'Missing v2 verification counts in ' + path);
  if (draft.includes(path))
    assert(doc.includes(counts(suites, checks, mutations)), 'Stale draft counts in ' + path);
}

const version = run('tectonic', ['--version']).trim();
console.log(version);
assert.equal(version, 'Tectonic 0.17.0');
const counts = bases.map(base => {
  const output = run('tectonic', ['-X', 'compile', '--keep-logs', base + '.tex'], base + '.build.log');
  const log = read(base + '.log');
  const bad = (output + '\n' + log).split(/\r?\n/).filter(line =>
    /^!|\b(?:warning|error)s?:|(?:LaTeX|Package \S+|Font|Class \S+) (?:Warning|Error)|overfull|underfull|missing character|undefined (?:references?|citations?)|(?:citation|reference).*undefined|multiply defined|duplicate (?:destination|anchor)|destination with the same identifier|fontconfig error/i.test(line));
  assert.equal(bad.length, 0, bad.join('\n'));
  return Number(/Output written on .+?\((\d+) pages?[,)]/.exec(log)[1]);
});
assert.equal(counts[0], counts[1]);
process.stdout.write(run(process.execPath, ['scripts/ascii-pdf.mjs']));

// Resolve xdvipdfmx's compressed dictionaries in the order of the page
// tree. A page can reference one stream or an ordered array of streams.
function pageContents(objects, streams, root) {
  const catalog = objects.get(root);
  assert.match(catalog, /\/Type\s*\/Catalog\b/);
  const ref = (dict, key) => Number(new RegExp('/' + key + '\\s+(\\d+)\\s+0\\s+R\\b').exec(dict)[1]);
  function refs(value) {
    assert.match(value, /^(?:\d+\s+0\s+R|\[\s*(?:\d+\s+0\s+R\s*)+\])$/);
    return [...value.matchAll(/(\d+)\s+0\s+R/g)].map(m => Number(m[1]));
  }
  const seen = new Set(), pages = [];
  function visit(id, parent) {
    const dict = objects.get(id);
    assert(dict && !seen.has(id), 'Missing or repeated page tree object ' + id);
    seen.add(id);
    if (parent) assert.equal(ref(dict, 'Parent'), parent);
    if (/\/Type\s*\/Pages\b/.test(dict)) {
      const start = pages.length;
      for (const kid of refs(/\/Kids\s*(\[[^\]]*\])/.exec(dict)[1])) visit(kid, id);
      assert.equal(pages.length - start, Number(/\/Count\s+(\d+)/.exec(dict)[1]));
    } else {
      assert.match(dict, /\/Type\s*\/Page\b/);
      const contents = /\/Contents\s*(\[[^\]]*\]|\d+\s+0\s+R\b)/.exec(dict)[1];
      pages.push(refs(contents).map(key => {
        assert(streams.has(key), 'Invalid page content stream ' + key);
        return streams.get(key);
      }));
    }
  }
  visit(ref(catalog, 'Pages'));
  assert(pages.length);
  return pages;
}

function decode(pdf, path) {
  ascii(pdf, path);
  assert(pdf.startsWith('%PDF-1.5\n%ASCII\n'));
  const offset = Number(/startxref\n(\d+)\n%%EOF\n$/.exec(pdf)[1]);
  assert(/^\d+ 0 obj\n<<\/Type\/XRef/.test(pdf.slice(offset)), 'Invalid xref in ' + path);
  const streams = [], content = new Map(), objects = new Map();
  const pattern = /^(\d+) 0 obj\n(<<[^]*?>>)\nstream\n([\da-f\n]+)>\nendstream\nendobj/gm;
  const xref = pdf.slice(offset, pdf.indexOf('\nstream', offset));
  const [, size, width] = /\/Size (\d+)\/W\[1 (\d+) 2\]/.exec(xref).map(Number);
  const table = inflateSync(Buffer.from(pdf.slice(offset + xref.length + 8,
    pdf.indexOf('>\nendstream', offset)).replaceAll('\n', ''), 'hex'));
  assert.equal(table.length, size * (width + 3));
  function entry(id, type, location, index) {
    const i = id * (width + 3);
    assert.equal(table[i], type);
    assert.equal(table.readUIntBE(i + 1, width), location);
    assert.equal(table.readUInt16BE(i + 1 + width), index);
  }
  for (const match of pdf.matchAll(pattern)) {
    const [, key, dict, data] = match;
    const id = Number(key);
    entry(id, 1, match.index, 0);
    assert.equal(Number(/\/Length\s+(\d+)/.exec(dict)[1]), data.length + 1);
    const decoded = inflateSync(Buffer.from(data.replaceAll('\n', ''), 'hex')).toString('latin1');
    streams.push(decoded);
    if (dict.includes('/Type/ObjStm')) {
      const [, count, first] = /\/N\s+(\d+)\s*\/First\s+(\d+)/.exec(dict).map(Number);
      const header = decoded.slice(0, first).trim().split(/\s+/).map(Number);
      assert.equal(header.length, count * 2);
      for (let i = 0; i < count; i++) {
        const object = header[2*i], start = first + header[2*i+1];
        const end = i+1 === count ? decoded.length : first + header[2*i+3];
        entry(object, 2, id, i);
        assert(start < end && end <= decoded.length);
        objects.set(object, decoded.slice(start, end));
      }
    } else if (!dict.includes('/Type/')) {
      content.set(id, decoded);
    }
  }
  assert.equal(streams.length, pdf.split('\nstream\n').length - 1);
  const hex = value => Buffer.from('\ufeff' + value, 'utf16le').swap16().toString('hex');
  assert(streams.some(s => s.includes('/Title<' + hex(meta.title) + '>/Author<' + hex('omoriray') + '>')),
    'PDF metadata mismatch in ' + path);
  const root = Number(/\/Root\s+(\d+)\s+0\s+R/.exec(xref)[1]);
  return { streams, pages: pageContents(objects, content, root) };
}

let head;
if (process.argv.includes('--compare-head')) {
  if (repository) head = git('rev-parse', '--revs-only', 'HEAD').trim();
  if (head) {
    const expected = bases.map(b => b + '.pdf');
    const tracked = git('ls-tree', '-z', '--name-only', '-r', head, '--', ...expected)
      .split('\0').filter(Boolean);
    assert.deepEqual(tracked, expected, 'HEAD must contain both tracked PDFs');
  } else {
    console.log('No usable Git HEAD. Skipping committed comparison.');
  }
}
const rebuilt = bases.map((base, i) => {
  const path = base + '.pdf';
  const { streams, pages: current } = decode(read(path), path);
  assert.equal(current.length, counts[i]);
  if (head) {
    const previous = decode(git('cat-file', 'blob', head + ':' + path), path).pages;
    assert(current.length === previous.length && current.every((page, j) =>
      page.length === previous[j].length && page.every((s, k) => s === previous[j][k])),
      'Stale PDF in HEAD: ' + path);
    console.log('All page contents match HEAD for ' + path);
  }
  console.log(path + ': ' + counts[i] + ' pages, errors=0 warnings=0 overfull=0 underfull=0 undefined=0');
  return streams;
});
assert(rebuilt[0].length === rebuilt[1].length && rebuilt[0].every((s, j) => s === rebuilt[1][j]),
  'Decoded PDF streams differ');
console.log('ASCII PDFs and all ' + rebuilt[0].length + ' decoded streams passed.');
process.stdout.write(run(python, ['-B', '-c', `
from importlib.util import find_spec
if find_spec("pymupdf") is None:
    print("Pixel comparison skipped (PyMuPDF unavailable).")
else:
    import pymupdf
    with pymupdf.open("paper/main.pdf") as a, pymupdf.open("paper/tlms-submission.pdf") as b:
        if len(a) != len(b) or len(a) != ${counts[0]}:
            raise AssertionError("Rendered PDF page count mismatch")
        for i, (left, right) in enumerate(zip(a, b), 1):
            x, y = (p.get_pixmap(dpi=144, colorspace=pymupdf.csRGB) for p in (left, right))
            if x.irect != y.irect or x.samples != y.samples:
                raise AssertionError(f"Rendered pixels differ on page {i}")
        print(f"Pixel equality passed for {len(a)} pages at 144 dpi (RGB).")
`]));
for (const path of files) ascii(read(path), path);
console.log('All checks passed.');
