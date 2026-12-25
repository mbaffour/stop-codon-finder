export default ({ test, same, run, proteins, gbk, cds, rc, rep, ctx }) => {
  const e1 = 'ATG' + rep('GCC', 10), e2 = rep('AAA', 8) + 'TAA';
  const g = 'CC' + e1 + 'GTAAGC' + rep('C', 20) + 'CAG' + e2 + 'CC';
  const s = rc(g), L = s.length;
  const flip = (a, b) => `${L - b + 1}..${L - a + 1}`;
  const A = flip(3, 2 + e1.length), B = flip(3 + e1.length + 29, 2 + e1.length + 29 + e2.length);
  for (const loc of [`complement(join(${B},${A}))`, `join(complement(${A}),complement(${B}))`]) {
    test('STO-R1-19: minus-strand spliced gene written as ' + loc.replace(/\d+/g, 'n'), async () => {
      const r = await run([gbk('LOC', s, cds(loc, 'gene="x"'))], { table: 1 });
      same([r.genes[0].terminatorCodon, r.genes[0].internalStops], ['TAA', 0]);
      same(proteins(r, 1)[0], 'M' + rep('A', 10) + rep('K', 8));
    });
  }
  test('STO-R1-19: an origin-wrapping join keeps its order on both strands', () => {
    const parse = (l) => ctx.CodonGenBank.parseLocation(l).orderedSegments.map((x) => x.start);
    same(parse('join(90..100,1..10)'), [90, 1]);
    same(parse('complement(join(90..100,1..10))'), [1, 90]);
  });
};
