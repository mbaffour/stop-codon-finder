export default ({ test, same, ctx, fs, path, here, assert }) => {
  const { CodonTables } = ctx;
  // Generated with Biopython 1.85 (NCBI gc.prt); codon order TCAG x TCAG x TCAG.
  const ncbi = JSON.parse(fs.readFileSync(path.join(here, 'fixtures', 'ncbi-tables.json'), 'utf8'));
  const codons = [...'TCAG'].flatMap((a) => [...'TCAG'].flatMap((b) => [...'TCAG'].map((c) => a + b + c)));

  test('STO-R1-10: every NCBI table is offered and translates as NCBI does', () => {
    same(CodonTables.list().map((t) => t.id).sort((a, b) => a - b), Object.keys(ncbi).map(Number).sort((a, b) => a - b));
    for (const [id, ref] of Object.entries(ncbi)) {
      const t = CodonTables.get(Number(id));
      codons.forEach((c, i) => {
        // Table 27's dual codon TGA is deliberately kept as a stop.
        const want = id === '27' && c === 'TGA' ? '*' : ref.aa[i];
        assert.equal(t.translate(c), want, `table ${id} ${c}`);
      });
      const definite = id === '27' ? ref.stops : ref.stops.filter((c) => !ref.dual.includes(c));
      same(Object.keys(CodonTables.stopSet(Number(id))).sort(), definite, 'stops of table ' + id);
    }
  });
  test('STO-R1-10: table 27 marks TGA, not TAA/TAG, as context-dependent', () => {
    const t = CodonTables.get(27);
    same([t.stops, t.ambiguousStops], [['TGA'], ['TGA']]);
    assert.match(t.note, /TGA is read as stop OR Trp/);
  });

  const cases = [
    ['Saccharomyces cerevisiae mitochondrion, complete genome', 3],
    ['Arabidopsis thaliana mitochondrion, complete genome', null],
    ['Zea mays mitochondrion', null],
    ['Aspergillus niger mitochondrion, complete genome', 4],
    ['Caenorhabditis elegans mitochondrion', 5],
    ['Apis mellifera mitochondrion, complete genome', 5],
    ['Strongylocentrotus purpuratus (sea urchin) mitochondrion', 9],
    ['Homo sapiens mitochondrion, complete genome', 2],
    ['Human mitochondrion', 2],
    ['Unknownia species mitochondrion', null],
    ['Homo sapiens mitochondrial ribosomal protein L3 (MRPL3), nuclear gene encoding mitochondrial protein, mRNA', 1],
    ['mitochondrial ribosomal protein L3', null],
    ['Candidatus Gracilibacteria bacterium', 25],
    ['candidate division SR1 bacterium', 25],
    ['Pseudomonas fluorescens strain SR1', 11],
    ['isolate SR1 contig 4', null],
    ['Escherichia coli', 11],
    ['Lambda phage', 11],
    ['Mycoplasma', 4],
    ['Tetrahymena', 6],
    ['a marine ciliate', null],
  ];
  test('STO-R1-09: header text picks a genetic code only when the lineage is certain', () => {
    for (const [text, want] of cases) same(CodonTables.organismToTable(text), want, text);
  });
};
