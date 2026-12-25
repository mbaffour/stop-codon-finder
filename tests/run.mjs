#!/usr/bin/env node
/*
 * tests/run.mjs -- runnable regression tests for the audit-2026-09 fixes
 * (SCF-1 through SCF-5; SCF-6 is documentation-only, no test needed).
 *
 * This repo has no bundler/module system: js/*.js attach globals (CodonTables,
 * CodonScanner, CodonExport, CodonReport) via `(function(global){...})(window)`.
 * We load them into a `vm` context with a `window`/`global`/`globalThis` stub,
 * the same technique the original read-only audit used to exercise this code
 * outside a browser.
 *
 * Run: node tests/run.mjs
 */
import fs from 'node:fs';
import path from 'node:path';
import vm from 'node:vm';
import { fileURLToPath } from 'node:url';
import assert from 'node:assert/strict';

const here = path.dirname(fileURLToPath(import.meta.url));
// SCF_JS lets the same tests run against another copy of js/ (used to show that
// a regression test fails on the code before its fix).
const JS = process.env.SCF_JS || path.join(here, '..', 'js');

const ctx = { console, setTimeout, clearTimeout, TextEncoder, Blob, document: {} };
ctx.window = ctx;
ctx.global = ctx;
ctx.globalThis = ctx;
vm.createContext(ctx);

// Every logic module (app.js is UI orchestration and needs a real DOM).
for (const f of ['tables.js', 'palettes.js', 'scanner.js', 'parser.js', 'genbank.js', 'gff.js', 'input.js',
  'annotate.js', 'orf.js', 'runstate.js', 'xlsx.js', 'export.js', 'report.js', 'figurekey.js', 'viz.js', 'sample.js']) {
  if (!fs.existsSync(path.join(JS, f))) continue;
  vm.runInContext(fs.readFileSync(path.join(JS, f), 'utf8'), ctx, { filename: f });
}

const { CodonTables, CodonScanner, CodonExport, CodonReport } = ctx;

const { CodonInput, CodonAnnotate, CodonORF, CodonGenBank, CodonXlsx, CodonViz, CodonPalettes } = ctx;

const tests = [];
function test(name, fn) { tests.push({ name, fn }); }
// Values made inside the vm have other prototypes; compare them as plain data.
const plain = (x) => JSON.parse(JSON.stringify(x));
const same = (a, b, msg) => assert.deepEqual(plain(a), b, msg);

// ---- synthetic fixtures (all generated here; no real data) ----------------
const rc = (s) => CodonScanner.reverseComplement(s);
const rep = (s, n) => s.repeat(n);
function gbk(id, seq, feats, topology = 'linear') {
  const lines = seq.toLowerCase().match(/.{1,60}/g).map((l, i) =>
    String(i * 60 + 1).padStart(9) + ' ' + l.match(/.{1,10}/g).join(' '));
  return `LOCUS       ${id} ${seq.length} bp    DNA     ${topology}   SYN 01-JAN-2026\n` +
    `DEFINITION  synthetic.\nACCESSION   ${id}\nVERSION     ${id}.1\nFEATURES             Location/Qualifiers\n` +
    `${feats}ORIGIN\n${lines.join('\n')}\n//\n`;
}
const cds = (loc, ...quals) => `     CDS             ${loc}\n` +
  quals.map((q) => `                     /${q}\n`).join('');
async function run(files, o = {}) {
  const d = CodonInput.dispatch(files.map((t, i) => (typeof t === 'string' ? { name: 'f' + i, text: t } : t)));
  const table = o.table || 11;
  const scan = await CodonScanner.scanAll(d.records, { stopCodons: CodonTables.stopSet(table) });
  const hits = CodonScanner.assignHitIds(scan.hits);
  let feats = d.features;
  if (o.orf) feats = feats.concat(CodonORF.predict(d.records, hits, { tableId: table, ...o.orf }).features);
  await CodonAnnotate.annotate(hits, feats, { tableId: table, records: d.records });
  const genes = CodonReport.buildGeneSummary(hits, feats, { records: d.records, tableId: table });
  return { d, hits, feats, genes };
}
const proteins = (r, tableId = 11) => CodonExport.toFastaProtein(r.feats, r.d.records, { tableId })
  .split('>').filter(Boolean).map((e) => e.split('\n').slice(1).join(''));

// ---------------------------------------------------------------------------
// SCF-2: NCBI table 15 (Blepharisma Nuclear, TAG -> Gln).
// Hand-check: Standard AA at TAG is '*' (stop). Table 15's diffs reassign only
// TAG -> 'Q', so the derived stop set loses TAG but keeps TAA and TGA (neither
// is touched by the diff). Expected stop set: {TAA, TGA} exactly.
// ---------------------------------------------------------------------------
test('SCF-2: table 15 stop set is exactly {TAA, TGA} (TAG reassigned to Gln)', () => {
  const stops = Object.keys(CodonTables.stopSet(15)).sort();
  assert.deepEqual(stops, ['TAA', 'TGA']);
  assert.equal(CodonTables.get(15).name, 'Blepharisma Nuclear');
  assert.equal(CodonTables.get(15).translate('TAG'), 'Q');
  assert.equal(CodonTables.get(15).translate('TAA'), '*');
  assert.equal(CodonTables.get(15).translate('TGA'), '*');
});

test('SCF-2: table 15 is offered in CodonTables.list() (ORDER)', () => {
  const ids = CodonTables.list().map((t) => t.id);
  assert.ok(ids.includes(15), 'expected 15 in ' + JSON.stringify(ids));
});

// ---------------------------------------------------------------------------
// SCF-5: table 33 alternative starts include CTG (NCBI lists GTG/TTG/CTG).
// ---------------------------------------------------------------------------
test('SCF-5: table 33 altStarts includes CTG', () => {
  const alt = CodonTables.altStarts(33);
  assert.ok(alt.includes('CTG'), 'altStarts=' + JSON.stringify(alt));
  assert.ok(alt.includes('GTG') && alt.includes('TTG'));
});

// ---------------------------------------------------------------------------
// SCF-1: transl_table recorded in GFF3, BED, and the shared CSV/TSV/Markdown
// column set (resultsHeader/resultsCells, used by CodonReport.toCSV etc.).
// ---------------------------------------------------------------------------
const simpleHit = {
  id: 'stop_0001', seqId: 'chr1', start: 4, end: 6, strand: '+', frame: 1,
  codon: 'TAG', name: 'amber'
};
const simpleRecord = { id: 'chr1', seq: 'ATGTAGCCCTTAAAA', circular: false };

test('SCF-1: GFF3 carries transl_table attribute and a genetic-code comment', () => {
  const gff = CodonExport.toGFF3([simpleHit], [simpleRecord], { tableId: 11, tableName: 'Bacterial/Archaeal/Plastid' });
  assert.ok(/# genetic code: table 11/.test(gff), gff);
  assert.ok(/transl_table=11/.test(gff), gff);
});

test('SCF-1: BED carries a genetic-code comment with the table id', () => {
  const bed = CodonExport.toBED([simpleHit], { tableId: 11, tableName: 'Bacterial/Archaeal/Plastid' });
  assert.ok(/# genetic code: table 11/.test(bed), bed);
});

test('SCF-1: resultsHeader/toCSV carry a transl_table column and value', () => {
  const header = CodonReport.toCSV([], { tableId: 11 }).split('\r\n')[0];
  assert.ok(header.split(',').includes('transl_table'), header);
  const csv = CodonReport.toCSV([simpleHit], { tableId: 11 });
  const lines = csv.trim().split('\r\n');
  assert.equal(lines[1].split(',').pop(), '11');
});

test('SCF-1: toTSV and toMarkdown also carry transl_table', () => {
  const tsv = CodonReport.toTSV([simpleHit], { tableId: 15 });
  const tsvLines = tsv.trim().split('\n');
  assert.ok(tsvLines[0].split('\t').includes('transl_table'));
  assert.equal(tsvLines[1].split('\t').pop(), '15');

  const md = CodonReport.toMarkdown([simpleHit], { tableId: 15 });
  assert.ok(md.split('\n')[0].includes('transl_table'));
});

// ---------------------------------------------------------------------------
// SCF-3: origin-wrapping stop codons on a circular replicon are emitted as
// two-part, same-ID/name features in GFF3/BED instead of being dropped.
//
// Hand-check (from the audit's own worked example, seq='AATGGGCCCT', L=10,
// circular): forward frame wrap hit is start=10 end=2 codon=TAA (0-based
// i=9: seq[9]+seq[0]+seq[1] = 'T'+'A'+'A' = 'TAA', covering 1-based
// positions 10,1,2); reverse frame wrap hit is start=9 end=1 codon=TAG.
// A two-part GFF3/BED split must therefore produce, for the forward hit,
// rows covering [10,10] and [1,2]; for the reverse hit, rows covering
// [9,10] and [1,1].
// ---------------------------------------------------------------------------
const circSeq = 'AATGGGCCCT';
const circRecord = { id: 'circ1', seq: circSeq, circular: true };

test('SCF-3 setup: hand-check the circular wrap hits match the audit', () => {
  assert.equal(circSeq.charAt(9) + circSeq.charAt(0) + circSeq.charAt(1), 'TAA');
  const rc = CodonScanner.reverseComplement(circSeq);
  // rc of 'AATGGGCCCT' is 'AGGGCCCATT' per the audit.
  assert.equal(rc, 'AGGGCCCATT');
});

async function getCircularHits() {
  const result = await CodonScanner.scanAll([circRecord], { stopCodons: CodonTables.stopSet(11) });
  return CodonScanner.assignHitIds(result.hits);
}

test('SCF-3: scanAll finds exactly one forward and one reverse wrap hit', async () => {
  const hits = await getCircularHits();
  const wraps = hits.filter((h) => h.end < h.start);
  assert.equal(wraps.length, 2, JSON.stringify(wraps));
  const fwd = wraps.find((h) => h.strand === '+');
  const rev = wraps.find((h) => h.strand === '-');
  assert.deepEqual([fwd.start, fwd.end, fwd.codon], [10, 2, 'TAA']);
  assert.deepEqual([rev.start, rev.end, rev.codon], [9, 1, 'TAG']);
});

test('SCF-3: GFF3 splits each wrap hit into two same-ID rows with correct coordinates', async () => {
  const hits = await getCircularHits();
  const wraps = hits.filter((h) => h.end < h.start);
  assert.equal(wraps.length, 2);
  const gff = CodonExport.toGFF3(hits, [circRecord], { tableId: 11 });
  const featureLines = gff.split('\n').filter((l) => l.split('\t')[2] === 'stop_codon');

  for (const h of wraps) {
    const idOf = (line) => /ID=([^;]+)/.exec(line.split('\t')[8])[1];
    const rows = featureLines.filter((l) => idOf(l) === h.id);
    assert.equal(rows.length, 2, 'expected 2 GFF3 rows for wrap hit ' + h.id + ': ' + JSON.stringify(rows));
    const coordsSeen = rows.map((r) => { const c = r.split('\t'); return [Number(c[3]), Number(c[4])]; }).sort((a, b) => a[0] - b[0]);
    const expected = [[1, h.end], [h.start, circSeq.length]].sort((a, b) => a[0] - b[0]);
    assert.deepEqual(coordsSeen, expected, JSON.stringify({ h, coordsSeen, expected }));
    rows.forEach((r) => assert.equal(r.split('\t')[7], '.'));
  }
  hits.forEach((h) => assert.ok(gff.includes('ID=' + h.id), 'missing ' + h.id));
});

test('SCF-3: BED splits each wrap hit into two same-name rows with correct coordinates', async () => {
  const hits = await getCircularHits();
  const wraps = hits.filter((h) => h.end < h.start);
  const bed = CodonExport.toBED(hits, { records: [circRecord], tableId: 11 });
  const rows = bed.split('\n').filter((l) => l && !l.startsWith('#'));

  for (const h of wraps) {
    const matching = rows.filter((l) => l.split('\t')[3] === h.id);
    assert.equal(matching.length, 2, JSON.stringify(matching));
    const coordsSeen = matching.map((r) => { const c = r.split('\t'); return [Number(c[1]), Number(c[2])]; }).sort((a, b) => a[0] - b[0]);
    // BED is 0-based half-open: chromStart = start-1, chromEnd = end.
    const expected = [[0, h.end], [h.start - 1, circSeq.length]].sort((a, b) => a[0] - b[0]);
    assert.deepEqual(coordsSeen, expected, JSON.stringify({ h, coordsSeen, expected }));
  }
});

// ---------------------------------------------------------------------------
// SCF-4: GFF3 spec details -- seqid/##sequence-region escaping, phase '.',
// empty `context=` attribute omitted.
// ---------------------------------------------------------------------------
test('SCF-4: a hostile seqid has its GFF3-reserved characters percent-encoded in column 1 and ##sequence-region', () => {
  // gffEnc only escapes the GFF3-reserved set (; = & , TAB CR LF %), not plain
  // spaces -- real FASTA/GenBank ids essentially never contain whitespace
  // (per the audit), so this is deliberately the same escaper already used
  // for column-9 attribute values, applied consistently to column 1 too.
  const hostileRecord = { id: 'contig 1;weird=x', seq: 'ATGTAGCCC', circular: false };
  const hostileHit = { id: 'stop_0001', seqId: 'contig 1;weird=x', start: 4, end: 6, strand: '+', frame: 1, codon: 'TAG', name: 'amber' };
  const gff = CodonExport.toGFF3([hostileHit], [hostileRecord], {});
  const seqRegionLine = gff.split('\n').find((l) => l.startsWith('##sequence-region'));
  assert.ok(seqRegionLine.includes('contig 1%3Bweird%3Dx'), seqRegionLine);
  const featureLine = gff.split('\n').find((l) => l.split('\t')[2] === 'stop_codon');
  assert.equal(featureLine.split('\t')[0], 'contig 1%3Bweird%3Dx');
  // Column 1 and ##sequence-region must reference the seqid identically.
  assert.equal(featureLine.split('\t')[0], seqRegionLine.split(' ').slice(1, -2).join(' '));
});

test('SCF-4: phase column is "." (not "0") for a non-wrapping stop_codon feature', () => {
  const gff = CodonExport.toGFF3([simpleHit], [simpleRecord], {});
  const featureLine = gff.split('\n').find((l) => l.split('\t')[2] === 'stop_codon');
  assert.equal(featureLine.split('\t')[7], '.');
});

test('SCF-4: an empty context attribute is omitted entirely, a non-empty one is kept', () => {
  const hitNoContext = { ...simpleHit, context: '' };
  const gff = CodonExport.toGFF3([hitNoContext], [simpleRecord], {});
  const featureLine = gff.split('\n').find((l) => l.split('\t')[2] === 'stop_codon');
  assert.ok(!featureLine.includes('context='), featureLine);

  const hitWithContext = { ...simpleHit, context: 'ATGTAGCCC' };
  const gff2 = CodonExport.toGFF3([hitWithContext], [simpleRecord], {});
  const featureLine2 = gff2.split('\n').find((l) => l.split('\t')[2] === 'stop_codon');
  assert.ok(featureLine2.includes('context=ATGTAGCCC'), featureLine2);
});

// ---------------------------------------------------------------------------
// LOOP-2026-12 regression tests
// ---------------------------------------------------------------------------
for (const f of fs.readdirSync(here).filter((n) => /^loop-.*\.mjs$/.test(n)).sort()) {
  const mod = await import('./' + f);
  mod.default({ test, assert, same, plain, run, proteins, gbk, cds, rc, rep, ctx, fs, path, here });
}

// ---------------------------------------------------------------------------
// Runner
// ---------------------------------------------------------------------------
let pass = 0, fail = 0;
for (const { name, fn } of tests) {
  if (process.env.SCF_TRACE) console.log('RUN   ' + name);
  try {
    await fn();
    pass++;
    console.log('PASS  ' + name);
  } catch (e) {
    fail++;
    console.log('FAIL  ' + name + '\n      ' + (e && e.stack ? e.stack : e));
  }
}
console.log('\n' + pass + ' passed, ' + fail + ' failed (of ' + tests.length + ')');
process.exit(fail ? 1 : 0);
