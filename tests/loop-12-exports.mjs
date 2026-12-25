export default ({ test, same, assert, ctx, fs, path, here }) => {
  const { CodonXlsx, CodonReport, CodonExport, CodonRun } = ctx;
  const hits = (n) => Array.from({ length: n }, (_, i) => ({
    id: 'stop_' + i, seqId: 's', start: i * 3 + 1, end: i * 3 + 3, strand: '+', frame: 1, codon: 'TAA', name: 'ochre' }));

  // Read a STORE zip back and check every entry's CRC against its bytes.
  function unzip(bytes) {
    const v = Buffer.from(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const out = {};
    let p = 0;
    while (v.readUInt32LE(p) === 0x04034b50) {
      const crc = v.readUInt32LE(p + 14), size = v.readUInt32LE(p + 18), n = v.readUInt16LE(p + 26);
      const name = v.toString('utf8', p + 30, p + 30 + n);
      const data = v.subarray(p + 30 + n, p + 30 + n + size);
      assert.equal(CodonXlsx.crc32(data), crc, 'crc of ' + name);
      out[name] = data;
      p += 30 + n + size;
    }
    return out;
  }
  // Before the fix, annotated rows overflowed well under 160,000 of them.
  test('STO-R1-12: a 200,000-row annotated workbook is written with correct CRCs', () => {
    const rows = hits(200000).map((h) => ({ ...h, geneName: 'g123', locusTag: 'SYN_123', product: 'protein 123', context: 'intergenic' }));
    const x = CodonReport.toXlsx({ hits: rows, summary: {}, stops: ['TAA'], includeAnnotation: true });
    const sheet = unzip(x)['xl/worksheets/sheet2.xml'].toString('utf8');
    assert.ok(sheet.includes('<row r="200001">') && sheet.endsWith('</sheetData></worksheet>'));
  });
  test('STO-R1-12: beyond Excel\'s row limit the error says so', () => {
    assert.throws(() => CodonXlsx.build([{ name: 'big', rows: new Array(1048577).fill([1]) }]), /1,048,576/);
  });

  const run = { activeTableId: 11, mode: 'coding', hasCDS: false, requireStart: true, altStarts: false, minOrfCodons: 30 };
  test('STO-R1-11: restoring a snapshot undoes control changes made since the run', () => {
    const state = { ...run };
    const snap = CodonRun.snapshot(state);
    state.activeTableId = 4; state.mode = 'all';
    CodonRun.restore(state, snap);
    same([state.activeTableId, state.mode], [11, 'coding']);
  });
  test('STO-R1-13: exports hold the shown stops by default and say what they hold', () => {
    const all = hits(5), shown = all.slice(0, 2);
    same(CodonRun.exportHits('shown', all, shown).length, 2);
    same(CodonRun.exportHits('all', all, shown).length, 5);
    const scope = CodonRun.scopeText(run, 'shown');
    assert.match(scope, /coding stops only.*30 codons/);
    same(CodonRun.scopeText(run, 'all'), 'all stop codons in six frames');
    const csv = CodonReport.toCSV(shown, { tableId: 11, scope }).split('\r\n');
    same(csv.length, 3);
    assert.ok(csv[0].endsWith('export_scope,transl_table') && csv[1].includes('coding stops only'));
    assert.match(CodonReport.toTSV(shown, { scope }), /export_scope/);
    assert.match(CodonReport.frameBreakdownToCSV(shown, ['TAA'], scope), /\+1,2,2,"coding stops/);
    assert.match(CodonExport.toBED(shown, { scope }), /^# scope: coding/m);
    assert.match(CodonExport.toGFF3(shown, [], { scope }), /^# scope: coding/m);
    for (const text of [CodonReport.toTextReport({ hits: shown, provenance: { scope } }),
      CodonReport.toHTMLReport({ hits: shown, provenance: { scope } })]) assert.match(text, /coding stops only/);
  });
  // app.js needs a DOM, so this reads its source: nothing that writes a file or
  // the clipboard may take the genetic code or mode from the live controls.
  test('STO-R1-11: no export handler reads the live controls', () => {
    const app = fs.readFileSync(path.join(process.env.SCF_JS || path.join(here, '..', 'js'), 'app.js'), 'utf8');
    const fns = app.split(/\n  (?=function )/).filter((f) =>
      /^function (onDownload|onCopy|onKeyDownload|onVizDownload|provenanceMeta|tableOptions|exportedSummary|reportPayload|markdownText)/.test(f));
    assert.ok(fns.length >= 15, 'found ' + fns.length);
    for (const f of fns) assert.doesNotMatch(f.split('\n  // ')[0], /state\.(activeTableId|mode|tableSource|userOrganism)\b/, f.slice(0, 40));
  });
};
