export default ({ test, same, ctx }) => {
  const f = (name, kind, text) => ({ name, kind, text });
  const fa = (name) => f(name, 'fasta', '>' + name.replace('.fa', '') + '\nATGTAACC');
  const gff = (name) => f(name, 'gff-no-fasta', '##gff-version 3\n');
  test('STO-V1-04: a file replaced by another chosen with it is reported', () => {
    const m = ctx.CodonInput.mergeFiles([], [fa('chr.fa'), fa('plasmid.fa')]);
    same(m.files.map((x) => x.name), ['plasmid.fa']);
    same(m.skipped, [{ name: 'chr.fa', annotation: false, used: 'plasmid.fa' }]);
    same(ctx.CodonInput.mergeFiles([], [gff('a.gff'), gff('b.gff')]).skipped,
      [{ name: 'a.gff', annotation: true, used: 'b.gff' }]);
  });
  test('STO-V1-04: a pair, or a new file replacing a loaded one, is not reported', () => {
    same(ctx.CodonInput.mergeFiles([], [fa('a.fa'), gff('a.gff')]).skipped, []);
    same(ctx.CodonInput.mergeFiles([fa('a.fa')], [fa('b.fa')]).skipped, []);
  });
};
