export default ({ test, same, run, rep }) => {
  test('STO-R1-01: ORFs do not depend on the characters in the sequence id', async () => {
    const s = 'CCC' + 'ATG' + rep('GCC', 60) + 'TAA' + 'CCC';
    for (const id of ['seqA', 'gi|123|ref|NC_1.1|', 'lcl|contig1']) {
      const r = await run(['>' + id + '\n' + s], { orf: { minLenNt: 90 } });
      same(r.feats.map((f) => [f.seqId, f.start, f.end]), [[id, 4, 189]], id);
      same(r.hits.some((h) => '_rpos' in h), false);
    }
  });
};
