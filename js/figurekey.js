/*
 * figurekey.js -- The legend key of every figure. Pure string building (no DOM).
 * Exposes `CodonFigure`.
 *
 * A renderer lists what it drew as items {label, paint, shape, opacity}, with
 * `paint` the very var(--...) token it painted with. The key placed on the
 * figure and the standalone key file are both built by keyGroup() from those
 * items, and both are resolved to concrete colours by CodonExport, so they
 * cannot differ from each other or from the figure.
 */
(function (global) {
  'use strict';

  var FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif";

  // Colours of the light figure theme that are not the codon ramp. They repeat
  // the :root block of css/styles.css (a test keeps the two in step).
  var LIGHT = {
    '--text': '#16202a', '--text-muted': '#5b6b7a', '--border': '#d7dee4', '--border-strong': '#b9c4cd',
    '--bg-elevated': '#ffffff', '--bg-subtle': '#eef1f4', '--accent': '#0f6e5f', '--accent-strong': '#0b5346',
    '--strand-minus': '#a855f7'
  };
  var WORDS = {
    '--text-muted': 'grey', '--border-strong': 'light grey', '--accent': 'dark teal',
    '--accent-strong': 'deep teal', '--strand-minus': 'purple'
  };
  var SHAPE_WORDS = { square: 'bars', tick: 'ticks', triangle: 'arrowheads', box: 'boxes',
    area: 'shaded area', line: 'line', arc: 'arcs' };

  // Index of a stop codon in the active stop list -> its colour. Every chart,
  // table pill and key takes its colour from here.
  function codonPaint(codon, stops) {
    var i = stops ? stops.indexOf(codon) : -1;
    return 'var(--codon-' + ((i >= 0 ? i : 5) % 6 + 1) + ')';
  }

  function codonLabel(codon) {
    var name = global.CodonTables && global.CodonTables.STOP_NAME[codon];
    return codon + (name ? ' (' + name + ')' : '');
  }

  function codonItems(stops, shape) {
    return (stops || []).map(function (c) { return { label: codonLabel(c), paint: codonPaint(c, stops), shape: shape }; });
  }

  // {'--name': '#hex'} for the light theme under one colour scheme.
  function lightVars(schemeId) {
    var vars = {};
    for (var k in LIGHT) vars[k] = LIGHT[k];
    var scheme = global.CodonPalettes.get(schemeId);
    scheme.fillLight.forEach(function (hex, i) { vars['--codon-' + (i + 1)] = hex; });
    return vars;
  }

  function colourWord(item, schemeId) {
    var name = /var\((--[\w-]+)\)/.exec(item.paint)[1];
    var m = /^--codon-(\d)$/.exec(name);
    var word = m ? global.CodonPalettes.get(schemeId).fillNames[m[1] - 1] : WORDS[name];
    return (item.opacity && item.opacity < 0.45 ? 'pale ' : '') + word;
  }

  // The sentence to paste into a figure legend.
  function legendText(items, schemeId) {
    if (!items.length) return '';
    return items.map(function (it) {
      return it.label + ': ' + colourWord(it, schemeId) + ' ' + SHAPE_WORDS[it.shape];
    }).join('; ') + '.';
  }

  function esc(s) {
    return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  }

  function swatch(it, x, y) {
    var op = it.opacity ? ' fill-opacity="' + it.opacity + '"' : '';
    var fill = ' fill="' + it.paint + '"' + op;
    switch (it.shape) {
      case 'tick':
      case 'line':
        return '<line x1="' + (it.shape === 'line' ? x : x + 6) + '" y1="' + (it.shape === 'line' ? y : y - 6) +
          '" x2="' + (it.shape === 'line' ? x + 12 : x + 6) + '" y2="' + (it.shape === 'line' ? y : y + 6) +
          '" stroke="' + it.paint + '" stroke-width="2"/>';
      case 'triangle':
        return '<path d="M ' + x + ' ' + (y - 6) + ' L ' + (x + 11) + ' ' + y + ' L ' + x + ' ' + (y + 6) + ' Z"' + fill + '/>';
      case 'arc':
        return '<path d="M ' + x + ' ' + (y + 4) + ' Q ' + (x + 6) + ' ' + (y - 8) + ' ' + (x + 12) + ' ' + (y + 4) +
          '" fill="none" stroke="' + it.paint + '" stroke-width="4"' +
          (it.opacity ? ' stroke-opacity="' + it.opacity + '"' : '') + '/>';
      default:
        return '<rect x="' + x + '" y="' + (y - 6) + '" width="12" height="12"' + fill + '/>';
    }
  }

  // The key as an SVG group, items flowing in rows no wider than `width`, with
  // its top at `top`. Returns { markup, height }.
  function keyGroup(items, width, top) {
    var parts = [], x = 8, y = top + 12, rowH = 18;
    items.forEach(function (it) {
      var w = 18 + Math.ceil(it.label.length * 6.4) + 16;
      if (x > 8 && x + w > width) { x = 8; y += rowH; }
      parts.push(swatch(it, x, y) + '<text x="' + (x + 18) + '" y="' + (y + 4) +
        '" font-size="11" fill="var(--text)">' + esc(it.label) + '</text>');
      x += w;
    });
    return { markup: '<g class="fig-key">' + parts.join('') + '</g>', height: items.length ? y - top + 12 : 0 };
  }

  // The key alone, one item per row, as a complete SVG document.
  function keySVG(items) {
    var widest = items.reduce(function (m, it) { return Math.max(m, it.label.length); }, 4);
    var width = 18 + Math.ceil(widest * 6.4) + 24;
    var g = keyGroup(items, 0, 0);
    var h = Math.max(1, g.height);
    return '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + width + ' ' + h + '" width="' + width +
      '" height="' + h + '" font-family="' + FONT + '"><rect x="0" y="0" width="' + width + '" height="' + h +
      '" fill="var(--bg-elevated)"/>' + g.markup + '</svg>';
  }

  // Place the key along the bottom edge of a figure, making the figure taller.
  function embed(svg, items) {
    if (!items.length) return;
    var vb = svg.getAttribute('viewBox').split(/\s+/).map(Number);
    var g = keyGroup(items, vb[2], vb[3]);
    svg.insertAdjacentHTML('beforeend', g.markup);
    svg.setAttribute('viewBox', vb[0] + ' ' + vb[1] + ' ' + vb[2] + ' ' + (vb[3] + g.height));
    if (svg.hasAttribute('height')) svg.setAttribute('height', vb[3] + g.height);
  }

  // Replace every var(--...) with its concrete value.
  function resolve(markup, vars) {
    return markup.replace(/var\((--[\w-]+)\)/g, function (all, name) { return vars[name] || all; });
  }

  global.CodonFigure = {
    FONT: FONT, LIGHT: LIGHT, codonPaint: codonPaint, codonLabel: codonLabel, codonItems: codonItems,
    lightVars: lightVars, colourWord: colourWord, legendText: legendText, keyGroup: keyGroup,
    keySVG: keySVG, embed: embed, resolve: resolve
  };
})(typeof window !== 'undefined' ? window : this);
