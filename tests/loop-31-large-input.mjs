import vm from 'node:vm';
export default ({ test, assert, same, ctx }) => {
  const letters = (s) => ctx.CodonInput.dispatch([{ name: 'x.fa', text: '>x\n' + s }]);
  test('STO-V1-05: checking that a file is DNA does not build an array entry per base', () => {
    // At 110 Mb such an array crashed the browser tab.
    const proto = vm.runInContext('String.prototype', ctx), real = proto.match;
    let longest = 0;
    proto.match = function (re) { const m = real.call(this, re); if (m) longest = Math.max(longest, m.length); return m; };
    let d;
    try { d = letters('ACGTN'.repeat(20000)); } finally { proto.match = real; }
    same(d.records[0].seq.length, 100000);
    assert.ok(longest < 1000, 'longest match result: ' + longest);
  });
  test('STO-V1-05: the DNA check keeps its limits (over 5% other letters, under 50% ACGTN)', () => {
    const ok = (s) => letters(s).records.length === 1;
    // E is not a nucleotide code; R, Y, ... are codes but not A/C/G/T/N.
    same([ok('ACGTN'.repeat(19) + 'E'.repeat(5)), ok('ACGTN'.repeat(18) + 'ACGT' + 'E'.repeat(6))], [true, false]);
    same([ok('ACGTN'.repeat(10) + 'RYSWKMBDHV'.repeat(5)), ok('ACGTN'.repeat(9) + 'ACGT' + 'RYSWKMBDHV'.repeat(5) + 'R')], [true, false]);
  });
};
