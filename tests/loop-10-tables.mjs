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
  test('STO-V1-02: "invertebrate" is not "vertebrate", and a host word is not the lineage', () => {
    for (const [text, want] of [
      ['invertebrate mitochondrion', 5],
      ['Invertebrate mitochondrial genome', 5],
      ['Invertebrate mitochondrion, complete genome', 5],
      ['vertebrate mitochondrion', 2],
      ['non-vertebrate mitochondrion', null],
      ['Plasmodium falciparum (human malaria parasite) mitochondrion', null],
      ['Trichuris trichiura (human whipworm) mitochondrion, complete genome', null],
      ['Hymenolepis diminuta (rat tapeworm) mitochondrion', null],
      ['Trypanosoma from tsetse fly mitochondrion', null],
      ['Unknownia from mouse mitochondrion', null],
      ['Unknownia mitochondrion, host: Homo sapiens', null],
      ['mitochondrion Homo sapiens (human)', 2],
      ['Mus musculus strain NOD mitochondrion', 2],
      ['human mitochondrion', 2],
      ['Crithidia mellificae (honey bee parasite) mitochondrion', null],
      ['Ophiocordyceps unilateralis (zombie-ant fungus) mitochondrion', null],
      ['Beauveria bassiana (insect pathogen) mitochondrion', null],
      ['Arthrobotrys oligospora (nematode-trapping fungus) mitochondrion', null],
      ['Entomophthora muscae, a Drosophila pathogen, mitochondrion', null],
      ['honey bee mitochondrion', 5],
      ['Tribolium castaneum (red flour beetle) mitochondrion', 5],
      ['insect mitochondrion', 5],
      ['Arthropoda mitochondrion', 5],
      ['Bivalvia mitochondrion', 5],
      ['Mollusca mitochondrion', 5],
      ['Nematoda mitochondrion', 5],
    ]) same(CodonTables.organismToTable(text), want, text);
  });
  test('STO-R3-01: a "mitochondrial gene encoding mitochondrial protein" is read with the mitochondrial code', () => {
    for (const [text, want] of [
      ['Homo sapiens cytochrome b (cytb) gene, mitochondrial gene encoding mitochondrial protein, complete cds', 2],
      ['Drosophila melanogaster (COI) gene, mitochondrial gene encoding mitochondrial protein, partial cds', 5],
      ['Homo sapiens (ND1) and (ND2) genes, mitochondrial genes encoding mitochondrial proteins, complete cds', 2],
      ['Homo sapiens (CYTB) gene, complete cds; mitochondrial gene for mitochondrial product', 2],
      ['Homo sapiens isolate X cytochrome b (CYTB) gene, partial cds; mitochondrial', 2],
      ['Homo sapiens mitochondrial DNA, complete genome', 2],
      ['Homo sapiens frataxin (FXN), mRNA; nuclear gene for mitochondrial product', 1],
      ['Homo sapiens MRPL3 gene, nuclear gene encoding mitochondrial protein, complete cds', 1],
    ]) same(CodonTables.organismToTable(text), want, text);
  });
  test('STO-R1-09: a nuclear gene for a mitochondrial protein does not select a mitochondrial code', () => {
    for (const text of [
      'Homo sapiens superoxide dismutase 2, mitochondrial, complete cds',
      'Homo sapiens mitochondrial DNA polymerase gamma mRNA, complete cds',
      'Drosophila melanogaster aconitase, mitochondrial, complete cds',
      'Saccharomyces cerevisiae mitochondrial DNA polymerase catalytic subunit mRNA',
      'Rattus norvegicus mitochondrial genome maintenance exonuclease 1 mRNA',
      'Homo sapiens mitochondrial DNA-directed RNA polymerase mRNA',
    ]) same(CodonTables.organismToTable(text), null, text);
  });
};
