export default ({ test, same, run, proteins, gbk, cds, rc, rep, ctx }) => {
  const INTRON = 'GTAAGT' + rep('C', 30) + 'CAG';
  // Two exons of a 5-base-padded sequence, on either strand.
  async function spliced(e1, e2, strand) {
    const s = 'CCCCC' + e1 + INTRON + e2 + 'CCCCC';
    const a = 6, b = a + e1.length - 1, d = b + INTRON.length + 1, e = d + e2.length - 1, L = s.length;
    const loc = strand === '+' ? `join(${a}..${b},${d}..${e})`
      : `complement(join(${L - e + 1}..${L - d + 1},${L - b + 1}..${L - a + 1}))`;
    return run([gbk('SPL', strand === '+' ? s : rc(s), cds(loc, 'gene="g"'))], { table: 1 });
  }
  const gene = (r) => [r.genes[0].internalStops, r.genes[0].terminatorCodon, r.genes[0].pseudogeneFlag];
  const inframe = (r) => r.hits.filter((h) => h.context === 'cds-internal-inframe').length;
  for (const strand of ['+', '-']) {
    test(`STO-R1-02 (${strand}): a Tyr codon split TA|C is not an internal TAG`, async () => {
      const r = await spliced('ATG' + rep('GCC', 10) + 'TA', 'C' + rep('GCC', 10) + 'TAA', strand);
      same(gene(r), [0, 'TAA', false]);
      same(inframe(r), 0);
      same(proteins(r, 1)[0], 'M' + rep('A', 10) + 'Y' + rep('A', 10));
    });
    test(`STO-R1-02 (${strand}): a premature stop split TA|A is counted once in the gene row`, async () => {
      const r = await spliced('ATG' + rep('GCC', 10) + 'TA', 'A' + rep('GCC', 10) + 'TAA', strand);
      same(gene(r), [1, 'TAA', true]);
    });
    test(`STO-R1-02 (${strand}): a terminator split T|AA (phase 1 exon) is reported`, async () => {
      const r = await spliced('ATG' + rep('GCC', 10) + 'T', 'AA', strand);
      same(gene(r), [0, 'TAA', false]);
      same(r.genes[0].terminatorNote, 'split across a junction');
    });
  }
  test('STO-R1-02: a -1 frameshift join is read in the shifted frame', async () => {
    // join(1..9,9..18): base 9 is read twice, as in a programmed -1 slip.
    const s = 'ATGGCCAAA' + 'GCCGCTAA' + 'C' + 'CC';
    const r = await run([gbk('FS', s, cds('join(1..9,9..17)', 'gene="fs"'))]);
    // Spliced: ATG GCC AAA AGC CGC TAA
    same(proteins(r)[0], 'MAKSR');
    same([r.genes[0].internalStops, r.genes[0].terminatorCodon], [0, 'TAA']);
  });
  test('STO-R1-18: a premature stop on the origin inside a wrapping CDS is assigned to it', async () => {
    const g = 'ATG' + rep('GCC', 10) + 'TAG' + rep('GCC', 10) + 'TAA';
    const cut = 34; // the origin falls inside the TAG
    const s = g.slice(cut) + rep('C', 30) + g.slice(0, cut);
    const L = s.length;
    const r = await run([gbk('WRP', s, cds(`join(${L - cut + 1}..${L},1..${g.length - cut})`, 'gene="wr"'), 'circular')]);
    same([r.genes[0].internalStops, r.genes[0].terminatorCodon], [1, 'TAA']);
    const wrap = r.hits.filter((h) => h.end < h.start && h.strand === '+');
    same(wrap.map((h) => [h.codon, h.context, h.geneName]), [['TAG', 'cds-internal-inframe', 'wr']]);
  });
  test('STO-R1-18: an ORF whose stop straddles the origin is not emitted with start > end', async () => {
    const orf = 'ATG' + rep('GCC', 50) + 'TAA';
    const lin = orf + rep('C', 60);
    const s = lin.slice(orf.length - 1) + lin.slice(0, orf.length - 1);
    const r = await run([gbk('CIR', s, '', 'circular')], { orf: { minLenNt: 90 } });
    for (const f of r.feats) same(f.start <= f.end, true);
  });

  // STO-R1-03: incomplete stops completed by polyadenylation.
  test('STO-R1-03: a CDS with aa:TERM reports TAA by poly-A and claims no neighbouring stop', async () => {
    const body = 'ATG' + rep('GCC', 20);
    // Coding bases end "TA"; the next genomic codon after the CDS is AGA.
    const s = 'CC' + body + 'TA' + 'AGACC';
    const end = 2 + body.length + 2;
    const r = await run([gbk('PA', s, cds(`3..${end}`, 'gene="nd1"', `transl_except=(pos:${end - 1}..${end},aa:TERM)`))], { table: 2 });
    same([r.genes[0].terminatorCodon, r.genes[0].terminatorNote], ['TAA', 'completed by polyadenylation']);
    same(r.hits.filter((h) => h.context === 'cds-terminator' || h.context === 'cds-recoded').length, 0);
  });
  test("STO-R1-03: 3'-partial and non-triplet CDS take no following stop; a whole stop-excluded CDS does", async () => {
    const body = 'ATG' + rep('GCC', 20);
    const n = body.length;
    const s = 'CC' + body + 'TAACC';
    for (const [seq, loc, want] of [[s, `3..>${2 + n}`, null], ['CC' + body + 'GTAACC', `3..${3 + n}`, null], [s, `3..${2 + n}`, 'TAA']]) {
      const r = await run([gbk('P3', seq, cds(loc, 'gene="x"'))]);
      same(r.genes[0].terminatorCodon, want, loc);
    }
  });
  test('STO-R1-03: bundled human mitochondrion has 7 genomic and 6 poly-A terminators', async () => {
    const r = await run([ctx.SAMPLE_MITO_TEXT], { table: 2 });
    const notes = r.genes.filter((g) => g.terminatorNote === 'completed by polyadenylation').map((g) => g.gene).sort();
    same(notes, ['COX3', 'CYTB', 'ND1', 'ND2', 'ND3', 'ND4']);
    same(r.hits.filter((h) => h.context === 'cds-terminator').length, 7);
    same(r.genes.filter((g) => !g.terminatorCodon).length, 0);
    same(r.hits.filter((h) => h.context === 'cds-recoded').length, 0);
  });
};
