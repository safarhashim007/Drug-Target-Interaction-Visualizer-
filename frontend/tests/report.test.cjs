const { test } = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const ts = require('typescript');
const cache = {};
function load(name) {
  if (cache[name]) return cache[name];
  const source = fs.readFileSync(path.join(__dirname, '../src/services', name + '.ts'), 'utf8');
  const code = ts.transpileModule(source, { compilerOptions: { module: ts.ModuleKind.CommonJS } }).outputText;
  const mod = { exports: {} };
  new Function('require', 'module', 'exports', code)(p => load(p.replace('./', '')), mod, mod.exports);
  return cache[name] = mod.exports;
}
const { formatScientificReport } = load('aiReportService');
const service = load('reportService');
const input = { compound: 'Aspirin', target: 'COX2', smiles: 'CC(=O)OC1=CC=CC=C1C(=O)O', descriptors: { mw: 180.16, logp: 1.31, tpsa: 63.6, hbd: 1, hba: 3, rot_bonds: 2 } };
test('descriptors never manufacture binding or safety conclusions', () => {
  const r = formatScientificReport({ interactionText: 'Confirmed safe binder', recommendationText: 'Advance to clinic' }, input);
  assert.equal(r.molecularProfile.violations, 0);
  assert.equal(r.interactionAnalysis.bindingProbability, undefined);
  assert.equal(r.interactionAnalysis.pkd, undefined);
  for (const type of ['basic', 'scientific', 'publication']) {
    const md = service.formatReportAsMarkdown(r, type);
    const html = service.formatReportAsHtml(r, type);
    for (const output of [md, html]) {
      assert.match(output, /Research beta/);
      assert.match(output, /RDKit/);
      assert.match(output, /not used in this report/);
      assert.doesNotMatch(output, /Favorable toxicity|88%|92%|Confirmed safe|Advance to clinic|deep neural/);
    }
  }
});
test('missing descriptors are rejected while zero values are preserved', () => {
  assert.throws(() => formatScientificReport(null, { ...input, descriptors: {} }), /required/);
  assert.throws(() => formatScientificReport(null, { ...input, descriptors: { ...input.descriptors, mw: NaN } }), /required/);
  const r = formatScientificReport(null, { ...input, descriptors: { ...input.descriptors, logp: 0, hbd: 0, rot_bonds: 0 } });
  assert.equal(r.molecularProfile.logp, '0.00');
  assert.equal(r.molecularProfile.hbd, 0);
});
test('printed user fields are escaped instead of executed', () => {
  const r = formatScientificReport(null, { ...input, compound: '<img src=x onerror=alert(1)>' });
  const html = service.formatReportAsHtml(r);
  assert.ok(html.includes('&lt;img'));
  assert.ok(!html.includes('<img'));
  assert.match(html, /break-after: avoid/);
});
