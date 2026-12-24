export default ({ test, same, assert, ctx, fs, path, here }) => {
  const { CodonFigure, CodonExport, CodonPalettes, CodonViz, CodonGenBank } = ctx;
  const hexes = (s) => [...s.matchAll(/(?:fill|stroke)="(#[0-9a-f]{6})"/g)].map((m) => m[1]);
  // Minimal SVG element: what embed() touches.
  const fakeSvg = (w, h) => {
    const a = { viewBox: `0 0 ${w} ${h}`, height: String(h) };
    return { inner: '', getAttribute: (k) => a[k], setAttribute: (k, v) => { a[k] = String(v); },
      hasAttribute: (k) => k in a, insertAdjacentHTML(_, m) { this.inner += m; }, a };
  };

  test('STO-R1-06: key and embedded key follow the genetic code and colour scheme, identically', () => {
    for (const [stops, scheme] of [[['TAA', 'TAG', 'TGA'], 'colourblind-safe'], [['TAA', 'TAG', 'AGA', 'AGG'], 'vivid']]) {
      const items = CodonFigure.codonItems(stops, 'tick');
      const standalone = CodonExport.standaloneMarkup(CodonFigure.keySVG(items), scheme);
      const svg = fakeSvg(900, 200);
      CodonFigure.embed(svg, items);
      const embedded = CodonExport.standaloneMarkup(svg.inner, scheme);
      const want = [...CodonPalettes.get(scheme).fillLight].slice(0, stops.length);
      same(hexes(standalone).filter((h) => want.includes(h)), want);
      same(hexes(embedded).filter((h) => want.includes(h)), want);
      assert.ok(!standalone.includes('var(') && !embedded.includes('var('));
      assert.ok(Number(svg.a.viewBox.split(' ')[3]) > 200 && Number(svg.a.height) > 200);
      const text = CodonFigure.legendText(items, scheme);
      CodonPalettes.get(scheme).fillNames.slice(0, stops.length).forEach((n, i) => {
        assert.match(text, new RegExp(stops[i] + '[^;]*' + n + ' ticks'));
      });
    }
  });
  test('STO-R1-22: exported figures use the light values of css/styles.css', () => {
    const css = fs.readFileSync(path.join(here, '..', 'css', 'styles.css'), 'utf8');
    const root = css.slice(css.indexOf(':root {'), css.indexOf(':root[data-theme="dark"]'));
    for (const [name, value] of Object.entries(CodonFigure.LIGHT)) {
      assert.ok(new RegExp(name + ':\\s*' + value + ';').test(root), name + ' ' + value);
    }
  });
  test('STO-R1-14: an origin-spanning gene is drawn as its two segments, on separate bands', async () => {
    const r = ctx.CodonInput.dispatch([{ name: 'p', text: ctx.SAMPLE_PHIX_TEXT }]);
    const L = r.records[0].seq.length;
    const arcs = CodonViz.circularArcs(r.features, r.records[0].id, L);
    assert.ok(arcs.every((a) => a.a1 - a.a0 < 180), 'no near-full circle');
    // Every gene drawn once (CDS, not also its gene row), and no two arcs on a band overlap.
    same(new Set(arcs.map((a) => a.feat.uid)).size, r.features.filter((f) => f.type === 'CDS').length);
    for (const a of arcs) {
      for (const b of arcs) {
        if (a.feat !== b.feat && a.strand === b.strand && a.lane === b.lane) assert.ok(a.a1 <= b.a0 + 0.5 || b.a1 <= a.a0 + 0.5);
      }
    }
  });
};
