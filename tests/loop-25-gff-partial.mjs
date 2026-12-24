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
    // Prodigal: left digit = low coordinate, right digit = high coordinate.
    test(`STO-V2-01 (${strand}): Prodigal's partial=10/01/11/00 is read by coordinate, not by strand`, async () => {
      const flag = async (d) => one(strand, `;partial=${d};start_type=Edge;rbs_motif=None`);
      same(await flag('00'), ['M', 'TAA'], '00');
      same(await flag('11'), ['V', null], '11');
      same(await flag('10'), strand === '+' ? ['V', 'TAA'] : ['M', null], '10');
      same(await flag('01'), strand === '+' ? ['M', null] : ['V', 'TAA'], '01');
    });
    test(`STO-V2-01 (${strand}): a GTF CDS marked partial "true" is open at both ends`, async () => {
      const seq = strand === '+' ? plus : rc(plus);
      const [a, b] = strand === '+' ? [1, 66] : [seq.length - 65, seq.length];
      const gtf = (x) => run(['>c\n' + seq, row('c', 'x', 'CDS', a, b, '.', strand, 0, 'gene_id "g"; transcript_id "t";' + x)]);
      const got = async (x) => { const r = await gtf(x); return [proteins(r)[0][0], r.genes[0].terminatorCodon]; };
      same([await got(''), await got(' partial "true";')], [['M', 'TAA'], ['V', null]]);
    });
  }
  test('STO-V2-01: a stop inside the annotated range of a truncated gene is still its terminator', async () => {
    const r = await run(['>c\n' + plus, '##gff-version 3\n' + row('c', 'x', 'CDS', 1, 69, '.', '+', 0, 'ID=p;partial=11')]);
    same([proteins(r)[0][0], r.genes[0].terminatorCodon], ['V', 'TAA']);
  });
};
