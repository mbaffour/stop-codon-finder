export default ({ test, same, run, proteins, gbk, cds, rep, ctx, assert }) => {
  test('STO-R1-08: every bundled /translation is reproduced', async () => {
    let n = 0;
    for (const [key, table] of [['LAMBDA', 11], ['PHIX', 11], ['MS2', 11], ['MITO', 2], ['N4', 11], ['GENBANK', 11]]) {
      const r = await run([ctx['SAMPLE_' + key + '_TEXT']], { table });
      for (const f of r.feats.filter((x) => x.type === 'CDS' && x.translation)) {
        const got = ctx.CodonExport.toFastaProtein([f], r.d.records, { tableId: table }).split('\n').slice(1).join('');
        assert.equal(got, f.translation, key + ' ' + (f.name || f.locusTag));
        n++;
      }
    }
    assert.ok(n >= 170, 'compared ' + n);
  });
  test('STO-R1-08: GTG start is M only for complete genes; Sec is U', async () => {
    const s = 'GTG' + rep('GCC', 3) + 'TGA' + rep('GCC', 3) + 'TAA';
    const whole = await run([gbk('S', s, cds(`1..${s.length}`, 'gene="a"', 'transl_except=(pos:13..15,aa:Sec)'))]);
    same(proteins(whole)[0], 'MAAAUAAA');
    const partial = await run([gbk('S', s, cds(`<1..${s.length}`, 'gene="a"'))]);
    same(proteins(partial)[0], 'VAAA*AAA');
  });
};
