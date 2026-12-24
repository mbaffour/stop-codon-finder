export default ({ test, same, run, gbk, cds, rep }) => {
  // Three complete CDS; only the third carries a premature TAG.
  const gene = (x) => 'ATG' + x + rep('GCC', 20) + 'TAA';
  const seq = 'CC' + gene('') + 'CCCC' + gene('') + 'CCCC' + gene('TAG') + 'CC';
  const L = gene('').length;
  const locs = [`3..${2 + L}`, `${7 + L}..${6 + 2 * L}`, `${11 + 2 * L}..${13 + 3 * L}`];
  for (const [name, qual] of [['product only', (i) => `product="p${i}"`],
    ['label only', (i) => `label="p${i}"`], ['one shared gene name', () => 'gene="insA"']]) {
    test('STO-R1-04: each gene keeps its own terminator and internal stops (' + name + ')', async () => {
      const r = await run([gbk('IDT', seq, locs.map((l, i) => cds(l, qual(i))).join(''))]);
      same(r.genes.map((g) => [g.terminatorCodon, g.internalStops]), [['TAA', 0], ['TAA', 0], ['TAA', 1]]);
    });
  }
};
