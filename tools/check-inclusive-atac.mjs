import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {hap1Source, inclusiveAtacProvenance, inclusiveWithAtac, withInclusiveRunTotals} from '../assets/inclusive-atac.mjs';

const ids = new Set([hap1Source.id]);
const fixture = {
  strand: '-',
  features: {Exon: [[30, 50], [60, 80]]},
  designs: {'regulatory-aware': {bounds: [5, 110], retained: [[5, 10], [30, 50], [60, 80]], events: {}}},
};
const config = {
  chromosomeBp: 95, searchFlankBp: 10, padding: 2,
  hap1Peaks: [[16, 20], [17, 23], [85, 95], [90, 94]],
  datasets: [{id: 'other', label: 'Other', intervals: [[89, 93]]}],
};
const withBoth = inclusiveWithAtac(fixture, new Set([...ids, 'other']), config);
assert.deepEqual(withBoth.atacWindow, [70, 90]);
assert.deepEqual(withBoth.atacTracks.hap1, [[85, 90]]);
assert.deepEqual(withBoth.atacTracks.added[0].peaks, [[89, 90]]);
assert.deepEqual(withBoth.designs.inclusive.retained, [[5, 10], [30, 50], [60, 80], [83, 90]]);
const forward = {...fixture, strand: '+'};
const forwardDesign = inclusiveWithAtac(forward, ids, config);
assert.deepEqual(forwardDesign.atacWindow, [20, 40]);
assert.deepEqual(forwardDesign.atacTracks.hap1, [[20, 23]]);
assert.deepEqual(inclusiveWithAtac({...forward, features: {Exon: [[4, 90]]}}, ids, config).atacWindow, [0, 14]);
assert.deepEqual(inclusiveWithAtac({...fixture, features: {Exon: [[4, 90]]}}, ids, config).atacWindow, [80, 95]);
assert.equal(inclusiveWithAtac(fixture, new Set(), config).designs.inclusive, fixture.designs['regulatory-aware']);

const json = async path => JSON.parse(await readFile(new URL(`../data/${path}`, import.meta.url)));
const data = withInclusiveRunTotals(await json('dashboard.json'), await json('atac-sources.json'));
const catalogue = data.inclusiveAtac;
const allSources = new Set([...ids, ...catalogue.datasets.map(({id}) => id)]);
const source = inclusiveAtacProvenance(data.sources.atac, allSources, catalogue);
assert.equal(source.search.flank_bp, 50000);
assert.equal(source.search.anchor, 'Selected RefSeq transcription start site');
assert.equal(source.selected_sources.length, 17);
let count = 0;
for (const gene of data.runs.inclusive.genes) {
  for (const {transcript} of data.isoforms[gene].options) {
    const {row} = await json(`genes/${gene}/${transcript}.json`);
    const design = inclusiveWithAtac(row, allSources, catalogue);
    const [start, end] = design.atacWindow;
    const tss = row.strand === '-' ? row.features.Exon.at(-1)[1] : row.features.Exon[0][0];
    assert.equal(start, tss - 50000);
    assert.equal(end, tss + 50000);
    for (const [left, right] of design.features.ATAC) {
      assert(start <= left && right <= end);
      assert(design.designs.inclusive.retained.some(([a, b]) => a <= left && right <= b));
    }
    for (const [left, right] of row.designs['regulatory-aware'].retained) {
      assert(design.designs.inclusive.retained.some(([a, b]) => a <= left && right <= b));
    }
    count++;
  }
}
console.log(`Verified Inclusive search windows for ${count} isoforms and 17 sources, peak clipping and baseline retention.`);
