import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFile} from 'node:fs/promises';
import {assembleGene, exportRun, refineDesign} from '../assets/design.mjs';
import {partitionSegments} from '../assets/segments.mjs';
import {promoterCategory, syntheticDefaults, syntheticDesign, syntheticFields, withSyntheticRunTotals} from '../assets/synthetic.mjs';

const directory = new URL('../data/', import.meta.url);
const json = async path => JSON.parse(await readFile(new URL(path, directory), 'utf8'));
const config = {parts: await json('synthetic-parts.json'), stats: await json('gene-stats.json')};
const snapshot = await json('dashboard.json');
const dashboard = withSyntheticRunTotals(snapshot, config);
const run = dashboard.runs.synthetic;
const loadGene = async (gene, transcript) => transcript
  ? (await json(`genes/${gene}/${transcript}.json`)).row : dashboard.genes[gene];
const tiles = new Map();
async function readReference(start, end) {
  const tile = dashboard.reference.find(part => part.start <= start && end <= part.end);
  assert(tile, `Missing hg38 interval ${start}–${end}`);
  if (!tiles.has(tile.file)) tiles.set(tile.file, readFile(new URL(tile.file, directory), 'utf8'));
  return (await tiles.get(tile.file)).slice(start - tile.start, end - tile.start);
}
const reverseComplement = seq => [...seq].reverse().map(base => ({A: 'T', C: 'G', G: 'C', T: 'A'})[base]).join('');
const fastaDna = fasta => fasta.trim().split('\n').slice(1).join('');
const spanLength = spans => spans.reduce((sum, [start, end]) => sum + end - start, 0);
const covered = (spans, start, end) => spans.reduce((sum, [a, b]) =>
  sum + Math.max(0, Math.min(end, b) - Math.max(start, a)), 0);

function checkIntronFlanks(gene, original, retained) {
  for (const [start, end] of original) assert.equal(covered(retained, start, end), end - start);
  const exons = gene.features.Exon;
  let intronBp = 0;
  let previousRetainedEnd;
  let blockBp = 0;
  for (const [index, [start, end]] of exons.entries()) {
    if (index) {
      const intronStart = exons[index - 1][1];
      intronBp += covered(retained, intronStart, start) - covered(original, intronStart, start);
      if (start - intronStart > 200) {
        assert.equal(covered(retained, intronStart + 100, start - 100), covered(original, intronStart + 100, start - 100));
      }
    }
    const exonBp = covered(retained, start, end);
    if (!exonBp) continue;
    if (previousRetainedEnd !== undefined && !covered(retained, previousRetainedEnd, start)) {
      blockBp += exonBp;
      assert(blockBp < 1000, `${gene.gene}/${gene.transcript} joined exon limit`);
    } else blockBp = exonBp;
    previousRetainedEnd = end;
  }
  assert.equal(spanLength(retained) - spanLength(original), intronBp);
  return intronBp;
}

assert.equal(config.stats.regionGenes, 216);
assert.equal(config.stats.genes.SOD1.tpm.toFixed(2), '195.62');
assert.equal(config.stats.genes.SOD1.ranks.Toronto, 4);
for (const [name, {options}] of Object.entries(snapshot.isoforms)) {
  for (const {transcript, score} of options) {
    const info = config.stats.genes[name].isoforms[transcript];
    assert.equal(info.rnaScore, score);
    assert(info.start < info.end);
    assert(info.cdsBp > 0);
  }
}

const expectedDefaults = {
  SOD1: ['CMV', 'strong'], GART: ['CMV', 'strong'],
  YBEY: ['PGK1', 'medium'], CHAF1B: ['PGK1', 'medium'],
  URB1: ['minCMV', 'weak'], HLCS: ['minCMV', 'weak'],
};
for (const [id, category, bp] of [['CMV', 'strong', 508], ['EF1alpha', 'strong', 1179], ['PGK1', 'medium', 266],
  ['UBC', 'medium', 1210], ['minCMV', 'weak', 59]]) {
  const part = config.parts.promoter.find(option => option.id === id);
  assert.equal(part.strength_category, category);
  assert.equal(part.sequence.length, bp);
  assert.equal(createHash('sha256').update(part.sequence).digest('hex'), part.sha256);
}
for (const [tpm, category] of [[0, 'weak'], [9.999, 'weak'], [10, 'medium'], [100, 'medium'], [100.001, 'strong'],
  [null, null], [undefined, null], [-1, null], [Infinity, null], [NaN, null]]) {
  assert.equal(promoterCategory(tpm), category);
}
assert.equal(syntheticDefaults('MISSING', config).selection.promoter, 'native');
assert.equal(run.bp, 20508);
const expectedIntronBp = {SOD1: 0, YBEY: 0, URB1: 1600, GART: 583, CHAF1B: 200, HLCS: 400};
for (const symbol of run.genes) {
  const {selection, guidance} = syntheticDefaults(symbol, config);
  const [expectedPromoter, expectedCategory] = expectedDefaults[symbol];
  assert.equal(selection.promoter, expectedPromoter);
  assert.equal(guidance.target_tpm, config.stats.genes[symbol].tpm);
  assert.equal(guidance.evidence_policy, 'qualitative_cross_cell_category_matching');
  assert.equal(guidance.matched_promoter, expectedPromoter);
  assert.equal(guidance.target_category, expectedCategory);
  assert.equal(guidance.cassette_tpm, null);
  const main = dashboard.genes[symbol];
  assert.equal(checkIntronFlanks(main, main.features.CDS, syntheticDesign(main, config).retained), expectedIntronBp[symbol]);
  for (const {transcript} of snapshot.isoforms[symbol].options) {
    const gene = await loadGene(symbol, transcript);
    const design = syntheticDesign(gene, config);
    assert.equal(design.synthetic_parts.selections.promoter.id, expectedPromoter);
    checkIntronFlanks(gene, gene.features.CDS, design.retained);
    const baseline = syntheticDesign(gene, config, {promoter: 'native'});
    const nativeAdded = checkIntronFlanks(gene, gene.designs.synthetic.retained, baseline.retained);
    assert.equal(baseline.bp, gene.designs.synthetic.bp + nativeAdded);
    assert.equal(baseline.synthetic_parts.selections.promoter.bp, 500);
    const [start] = baseline.nativePromoterSpans[0];
    const trimmed = refineDesign(gene, 'synthetic', [{action: 'remove', start: start + 1, end: start + 25}], baseline);
    assert.equal(trimmed.synthetic_parts.selections.promoter.bp, 475);
    const promoter = partitionSegments(trimmed.retained, gene.features, 'synthetic', new Set(), trimmed.nativePromoterSpans)
      .filter(segment => segment.category === 'native-promoter');
    assert.equal(promoter.reduce((bp, segment) => bp + segment.end - segment.start, 0), 475);
    const original = await assembleGene(gene, 'synthetic', gene.designs.synthetic, readReference);
    const copied = await assembleGene(gene, 'synthetic', baseline, readReference);
    if (!nativeAdded) assert.equal(original.fasta, copied.fasta);
  }
}

// Category defaults remain stable when legacy PGK1 reference annotations are present.
const misleadingProxy = structuredClone(config);
misleadingProxy.parts.promoter.find(part => part.id === 'hPGK1').referenceGene = 'PGK1';
misleadingProxy.stats.promoterReferenceTpm = {PGK1: config.stats.genes.SOD1.tpm};
assert.equal(syntheticDefaults('SOD1', misleadingProxy).selection.promoter, 'CMV');
for (const part of config.parts.promoter) {
  assert.equal(part.expression_evidence.hap1_cassette_tpm, null);
  assert(part.expression_evidence.sources.every(source => /^https:\/\//.test(source.url)));
  if (part.sequence) assert.equal(part.bp, part.sequence.length);
}

for (const symbol of ['SOD1', 'GART']) {
  const gene = await loadGene(symbol);
  for (const field of syntheticFields) for (const option of config.parts[field]) {
    const settings = {promoter: 'hPGK1', utr5: 'UTR45', adapter: 'kozak6', utr3: 'spA49', [field]: option.id};
    const configured = syntheticDesign(gene, config, settings);
    const result = await assembleGene(gene, 'synthetic', refineDesign(gene, 'synthetic', [], configured), readReference);
    assert.equal(result.manifest.synthetic_parts.selections[field].id, option.id);
    const strandSequence = gene.strand === '-' ? reverseComplement(fastaDna(result.fasta)) : fastaDna(result.fasta);
    const [promoter, utr5, adapter, utr3] = syntheticFields.map(key => config.parts[key].find(part => part.id === settings[key]));
    if (promoter.id !== 'native') {
      const retainedSequence = (await Promise.all(configured.retained.map(([a, b]) => readReference(a, b)))).join('').toUpperCase();
      const body = gene.strand === '-' ? reverseComplement(retainedSequence) : retainedSequence;
      assert.equal(strandSequence, promoter.sequence + utr5.sequence + adapter.sequence + body + utr3.sequence);
    }
    assert.equal(fastaDna(result.fasta).length, configured.bp);
    assert.equal(result.mapping.at(-1)[2], configured.bp);
    assert.equal(result.bed.some(row => row[3] === `Start_adapter_${settings.adapter}`), settings.adapter !== 'none');
  }
}
const files = await exportRun('synthetic', run, dashboard.sources, {
  GART: {parts: {promoter: 'SCP1', adapter: 'none', utr3: 'spA49'}},
}, loadGene, readReference, {synthetic: config, seed: 'synthetic-regression'});
const manifest = JSON.parse(files['manifest.json']);
const gart = manifest.sequences.find(row => row.gene === 'GART');
assert.equal(gart.synthetic_parts.selections.promoter.id, 'SCP1');
assert.equal(gart.synthetic_parts.selections.promoter.expression_evidence.status, 'relative_activity_only');
assert.equal(gart.synthetic_parts.selections.promoter.strength_category, 'medium');
assert.equal(gart.synthetic_parts.promoter_default, 'CMV');
assert.equal(gart.synthetic_parts.guidance.matched_promoter, 'CMV');
assert(gart.watermark.cds.translation_preserved);
assert.equal(manifest.sequences.length, 6);
assert.equal(manifest.sources.synthetic_parts.promoter_review.policy, 'qualitative_cross_cell_category_matching');
const isoformCount = Object.values(snapshot.isoforms).reduce((count, {options}) => count + options.length, 0);
console.log(`Verified the stats for ${isoformCount} isoforms, Synthetic intron flanks, strand-aware component assembly and watermarked export.`);
