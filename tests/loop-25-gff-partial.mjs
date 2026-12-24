export default ({ test, same, run, proteins, rc, rep }) => {
  const row = (...x) => x.join('\t');
  const body = rep('GCC', 21);
  // 66 coding bases starting GTG, then TAA just past the annotated end.
  const plus = 'GTG' + body + 'TAACC';
  async function one(strand, attrs, rows) {
    const seq = strand === '+' ? plus : rc(plus);
    const L = seq.length;
    // Coding bases 1..66 of `plus`, in this strand's coordinates.
    const [a, b] = strand === '+' ? [1, 66] : [L - 65, L];
    const lines = rows ? rows(a, b) : [[a, b, attrs]];
    const gff = '##gff-version 3\n' + lines.map(([s, e, x]) => row('c', 'x', 'CDS', s, e, '.', strand, 0, 'ID=p' + x)).join('\n');
    const r = await run(['>c\n' + seq, gff]);
    return [proteins(r)[0][0], r.genes[0].terminatorCodon];
  }
  for (const strand of ['+', '-']) {
    const lo = ';partial=true;start_range=.,1';
    const hi = ';partial=true;end_range=66,.';
    const [five, three] = strand === '+' ? [lo, hi] : [hi, lo];
    test(`STO-V1-03 (${strand}): partial GFF3 ends give no Met start and no following stop`, async () => {
      same(await one(strand, ''), ['M', 'TAA'], 'complete');
      same(await one(strand, five), ['V', 'TAA'], "5' partial");
      same(await one(strand, three), ['M', null], "3' partial");
      same(await one(strand, ';partial=true'), ['V', null], 'end not stated');
    });
    test(`STO-V1-03 (${strand}): partial flags are gathered from every row of a spliced CDS`, async () => {
      const got = await one(strand, '', (a, b) => [[a, a + 29, ''], [a + 33, b, ';partial=true;' +
        (strand === '+' ? 'end_range=66,.' : 'end_range=' + b + ',.')]]);
      same(got, strand === '+' ? ['M', null] : ['V', 'TAA']);
    });
    test(`STO-V3-01 (${strand}): a GTF gene marked partial "true" keeps the stop its stop_codon row states`, async () => {
      const seq = strand === '+' ? plus : rc(plus);
      const at = (type, s, e) => row('c', 'x', type, ...(strand === '+' ? [s, e] : [seq.length + 1 - e, seq.length + 1 - s]),
        '.', strand, 0, 'gene_id "g"; transcript_id "t"; partial "true";');
      const r = await run(['>c\n' + seq, [at('CDS', 1, 66), at('stop_codon', 67, 69)].join('\n')]);
      const stop = r.hits.filter((h) => h.context === 'cds-terminator').map((h) => [h.codon, h.strand, h.start, h.end]);
      same([r.genes[0].terminatorCodon, stop], ['TAA', [['TAA', strand, ...(strand === '+' ? [67, 69] : [3, 5])]]]);
    });
  }
};
