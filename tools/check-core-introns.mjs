import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {withCoreIntrons, withCoreRunTotals} from '../assets/core-introns.mjs';

const fixture = (exons, retained = exons) => {
  const bp = retained.reduce((sum, [left, right]) => sum + right - left, 0);
  return {features: {Exon: exons}, designs: {core: {bp, native_bp: bp, added_bp: 0, retained}}};
};
const atThreshold = fixture([[0, 500], [700, 1200]]);
assert.equal(withCoreIntrons(atThreshold), atThreshold);
const singleExon = fixture([[0, 1300]]);
assert.equal(withCoreIntrons(singleExon), singleExon);
const fused = withCoreIntrons(fixture([[0, 500], [700, 1201]]));
assert.deepEqual(fused.designs.core.retained, [[0, 550], [650, 1201]]);
assert.equal(fused.designs.core.bp, 1101);
assert.equal(withCoreIntrons(fused), fused);
const shortIntron = withCoreIntrons(fixture([[0, 510], [570, 1090]]));
assert.deepEqual(shortIntron.designs.core.retained, [[0, 1090]]);
const threeExons = withCoreIntrons(fixture([[0, 350], [570, 925], [1100, 1400]]));
assert.deepEqual(threeExons.designs.core.retained, [[0, 400], [520, 975], [1050, 1400]]);
const retainedIntron = fixture([[0, 600], [900, 1500]], [[0, 610], [900, 1500]]);
assert.equal(withCoreIntrons(retainedIntron), retainedIntron);

const dir = new URL('../data/', import.meta.url);
const json = async path => JSON.parse(await readFile(new URL(path, dir)));
const snapshot = await json('dashboard.json');
const updated = withCoreRunTotals(snapshot);
const affected = run => updated.runs[run].genes.filter(gene => updated.genes[gene] !== snapshot.genes[gene]).length;
assert.equal(affected('core-six'), 4);
assert.equal(affected('core-27'), 19);
assert.equal(updated.runs['core-six'].bp, 31503);
assert.equal(updated.runs['core-27'].bp, 145081);
for (const [name, run] of Object.entries(snapshot.runs)) {
  if (run.strategy !== 'core') assert.equal(updated.runs[name], run);
}
function covered(retained, start, end) {
  return retained.reduce((bp, [a, b]) => bp + Math.max(0, Math.min(end, b) - Math.max(start, a)), 0);
}
let alternatives = 0;
for (const [name, {options}] of Object.entries(snapshot.isoforms)) {
  for (const {transcript} of options) {
    const {row} = await json(`genes/${name}/${transcript}.json`);
    const restored = withCoreIntrons(row);
    if (restored !== row) alternatives++;
    for (const [start, end] of row.features.Exon) {
      assert.equal(covered(restored.designs.core.retained, start, end), covered(row.designs.core.retained, start, end),
        `${name}/${transcript} exon ${start}–${end}`);
    }
    if (row.designs.native) assert.equal(restored.designs.native, row.designs.native);
  }
}
assert.equal(alternatives, 58);
console.log('Verified both Core runs and all 82 isoforms. Core flanks changed 58 isoform designs and preserved their retained exon intervals.');
