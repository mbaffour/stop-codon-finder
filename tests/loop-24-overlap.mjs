export default ({ test, same, run, proteins, rep, ctx }) => {
  const row = (...x) => x.join('\t');
  const gff = (...rows) => '##gff-version 3\n' + rows.map(([a, b, strand, id]) => row('c', 'x', 'CDS', a, b, '.', strand, 0, 'ID=' + id)).join('\n');
  const stops = (r) => r.genes.map((g) => g.internalStops);
  // CC ATG (GCC)10 TAG (GCC)10 TAA CC
  const seq = 'CC' + 'ATG' + rep('GCC', 10) + 'TAG' + rep('GCC', 10) + 'TAA' + 'CC';
  const L = seq.length;

  test('STO-V1-01: a premature stop counts for every in-frame CDS that holds it', async () => {
    const r = await run(['>c\n' + seq, gff([3, L - 2, '+', 'long'], [33, L - 2, '+', 'short'])]);
    same(stops(r), [1, 1]);
    same(r.genes.map((g) => g.pseudogeneFlag), [true, true]);
  });
  test('STO-V1-01: a shorter CDS in another frame does not hide the stop', async () => {
    const r = await run(['>c\n' + seq, gff([3, L - 2, '+', 'big'], [28, 57, '+', 'small'])]);
    same(stops(r), [1, 0]);
  });
  test("STO-V1-01: a stop that ends one CDS still counts inside a longer one", async () => {
    const r = await run(['>c\n' + seq, gff([3, L - 2, '+', 'long'], [3, 38, '+', 'early'])]);
    same(stops(r), [1, 0]);
    same(r.genes.map((g) => g.terminatorCodon), ['TAA', 'TAG']);
    const tag = r.hits.filter((h) => h.start === 36 && h.strand === '+');
    same(tag.map((h) => [h.context, h.geneName]), [['cds-terminator', null]]);
    same(/internalFeatureUids/.test(ctx.CodonReport.toJSON({}, r.hits)), false);
  });
  test('STO-V1-01: overlapping CDS counts equal the * in their own proteins, both strands', async () => {
    let x = 7;
    const rnd = (n) => { x ^= x << 13; x >>>= 0; x ^= x >>> 17; x ^= x << 5; x >>>= 0; return x % n; };
    const codons = ['GCC', 'TAG', 'TGA', 'CTA', 'ATG', 'AAC'];
    for (let t = 0; t < 60; t++) {
      let s = '';
      for (let i = 0; i < 60; i++) s += codons[rnd(codons.length)];
      const strand = rnd(2) ? '+' : '-';
      const feats = [0, 1, 2].map((k) => { const a = 1 + rnd(60); return [a, a + 3 * (10 + rnd(30)) - 1, strand, 'g' + k]; });
      const r = await run(['>c\n' + s, gff(...feats)]);
      const want = proteins(r).map((p) => (p.match(/\*/g) || []).length);
      same(stops(r), want, t + ' ' + strand + ' ' + JSON.stringify(feats));
    }
  });
};
