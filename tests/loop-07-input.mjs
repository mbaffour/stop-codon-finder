export default ({ test, same, run, rep, rc, assert, ctx, plain }) => {
  const { CodonInput } = ctx;
  const file = (name, text) => ({ name, text });
  const row = (...c) => c.join('\t');
  // Two-exon gene, stop excluded from the CDS (GTF) or included (GFF3).
  const e1 = 'ATG' + rep('GCC', 10) + 'GC', e2 = 'C' + rep('GCC', 10);
  const seq = 'CCCCC' + e1 + 'GTAAGT' + rep('C', 31) + 'CAG' + e2 + 'TAACCCCC';
  const b = 5 + e1.length, d = b + 41, e = d + e2.length - 1;
  const fa = '>chr\n' + seq;
  const warns = (r) => r.d.warnings.join(' ');

  test('STO-R1-07: GTF exons become one named CDS with a terminator', async () => {
    const at = 'gene_id "g1"; transcript_id "t1"; gene_name "abc";';
    const gtf = [row('chr', 'x', 'gene', 6, e + 3, '.', '+', '.', 'gene_id "g1"; gene_name "abc";'),
      row('chr', 'x', 'CDS', 6, b, '.', '+', 0, at), row('chr', 'x', 'CDS', d, e, '.', '+', 1, at)].join('\n');
    const r = await run([file('a.fa', fa), file('a.gtf', gtf)]);
    same(r.genes.map((g) => [g.gene, g.length, g.terminatorCodon, g.featureId]), [['abc', 66, 'TAA', 't1']]);
  });
  test('STO-R1-07: GFF3 CDS rows that carry only Parent= are one gene', async () => {
    const gff = '##gff-version 3\n' + [row('chr', 'x', 'mRNA', 6, e + 3, '.', '+', '.', 'ID=t1;Name=abc'),
      row('chr', 'x', 'CDS', 6, b, '.', '+', 0, 'Parent=t1'), row('chr', 'x', 'CDS', d, e + 3, '.', '+', 1, 'Parent=t1')].join('\n');
    const r = await run([file('a.fa', fa), file('a.gff', gff)]);
    same(r.genes.map((g) => [g.gene, g.length, g.terminatorCodon]), [['abc', 69, 'TAA']]);
  });
  const one = 'CC' + 'ATG' + rep('GCC', 20) + 'TAACC';
  test('STO-R1-07: the same ID on two contigs stays two genes', async () => {
    const gff = '##gff-version 3\n' + ['c1', 'c2'].map((c) => row(c, 'x', 'CDS', 3, 68, '.', '+', 0, 'ID=cds1')).join('\n');
    const r = await run([file('a.fa', '>c1\n' + one + '\n>c2\n' + one), file('a.gff', gff)]);
    same(r.genes.map((g) => [g.length, g.terminatorCodon]), [[66, 'TAA'], [66, 'TAA']]);
  });

  test('STO-R1-23: space-delimited rows are reported; Is_circular, wrapped ends and pseudogenes are read', async () => {
    const spaced = CodonInput.dispatch([file('a.fa', '>c1\nATGTAACC'), file('a.gff', '##gff-version 3\nc1 x CDS 1 6 . + 0 ID=a')]);
    assert.match(spaced.warnings.join(' '), /1 annotation line/);
    const body = 'ATG' + rep('GCC', 20) + 'TAA';
    const s = body.slice(20) + 'CCCC' + body.slice(0, 20);
    const start = s.length - 19;
    const gff = '##gff-version 3\n' + [row('c1', 'x', 'region', 1, s.length, '.', '+', '.', 'ID=c1;Is_circular=true'),
      row('c1', 'x', 'CDS', start, start + body.length - 1, '.', '+', 0, 'ID=w;gene=wrap')].join('\n');
    const r = await run([file('a.fa', '>c1\n' + s), file('a.gff', gff)]);
    same(r.d.records[0].circular, true);
    same(r.genes.map((g) => [g.length, g.terminatorCodon, g.internalStops]), [[66, 'TAA', 0]]);
    const p = await run([file('a.fa', '>c1\n' + one), file('a.gff', '##gff-version 3\n' + row('c1', 'x', 'pseudogene', 3, 68, '.', '+', '.', 'ID=g1;Name=psi'))]);
    same(p.hits.filter((h) => h.geneName === 'psi' && h.context === 'within-noncoding-gene').length > 0, true);
  });

  test('STO-R1-15: an old annotation is not carried to a new genome', () => {
    const gff = { name: 'a.gff', kind: 'gff-no-fasta', text: '##gff-version 3\n' + row('genomeA', 'x', 'CDS', 1, 6, '.', '+', 0, 'ID=a') };
    const a = { name: 'a.fa', kind: 'fasta', text: '>genomeA\nATGTAACC' };
    const bb = { name: 'b.fa', kind: 'fasta', text: '>genomeB\nATGTAACC' };
    const m = CodonInput.mergeFiles([a, gff], [bb]);
    same([m.files.map((f) => f.name), m.dropped], [['b.fa'], 'a.gff']);
    same(CodonInput.mergeFiles([a, gff], [a]).files.length, 2);
    same(CodonInput.mergeFiles([gff], [a]).files.length, 2);
  });
  test('STO-R1-15: features beyond the sequence are warned about, and not paired across ids', async () => {
    const far = (id) => '##gff-version 3\n' + row(id, 'x', 'CDS', 100, 400, '.', '+', 0, 'ID=a');
    const x = await run([file('a.fa', '>c1\nATGTAACC'), file('a.gff', far('c1'))]);
    assert.match(warns(x), /past the end/);
    const y = await run([file('a.fa', '>c1\nATGTAACC'), file('a.gff', far('other'))]);
    same(y.d.features.length, 0);
    assert.match(warns(y), /NOT used/);
  });

  test('STO-R1-16: records with a repeated id are all kept', () => {
    const d = CodonInput.dispatch([file('a.fa', '>a\nATGTAACC\n>a\nATGTAG\n>a\nATGTAG')]);
    same(d.records.map((r) => [r.id, r.seq.length]), [['a', 8], ['a_2', 6], ['a_3', 6]]);
    assert.match(d.warnings.join(' '), /every record was kept/);
    const bad = CodonInput.dispatch([file('a.fa', '>a\nATGTAACC\n>a\nATGTAG'),
      file('a.gff', '##gff-version 3\n' + row('a', 'x', 'CDS', 1, 6, '.', '+', 0, 'ID=c'))]);
    assert.match(bad.errors.join(' '), /several sequences/);
    same(bad.records.length, 0);
  });

  test('STO-R1-17: protein and prose are refused; degenerate DNA is scanned', () => {
    for (const text of ['>prot1\nMKTAGWLEQFDTGAHPILVTAAK', 'Dear all, please find attached the notes.']) {
      const d = CodonInput.dispatch([file('p.fa', text)]);
      same(d.records.length, 0);
      assert.match(d.errors.join(' '), /not DNA/);
    }
    const primer = CodonInput.dispatch([file('p.fa', '>deg\nGGNCCRTAYGGNTGGWSNATGACNGAR')]);
    same([primer.records.length, primer.errors.length], [1, 0]);
  });
  test('STO-R1-29: a gzip file is named as such', () => {
    const d = CodonInput.dispatch([file('g.fa.gz', '\u001f\ufffd\b\u0000junk')]);
    assert.match(d.errors.join(' '), /gzip/);
  });
  test('STO-R1-10: an unknown transl_table is warned about and never used as a label', async () => {
    const gff = '##gff-version 3\n' + row('c1', 'x', 'CDS', 3, 68, '.', '+', 0, 'ID=cds1;transl_table=99');
    const r = await run([file('a.fa', '>c1\n' + one), file('a.gff', gff)]);
    assert.match(warns(r), /transl_table=99/);
    assert.match(ctx.CodonExport.toFastaProtein(r.feats, r.d.records, { tableId: 11 }), /table=11/);
  });
};
