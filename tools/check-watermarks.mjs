import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {gunzipSync} from 'node:zlib';
import {withCoreDesign, withCoreRunTotals} from '../assets/core-introns.mjs';
import {assembleGene, exportRun, refineDesign, withIntermediateRunTotals} from '../assets/design.mjs';
import {withSyntheticRunTotals} from '../assets/synthetic.mjs';
import {watermarkGene} from '../assets/watermark.mjs';
import {hap1Source, inclusiveWithAtac, withInclusiveRunTotals} from '../assets/inclusive-atac.mjs';

const root = new URL('../data/', import.meta.url);
const json = async path => JSON.parse(await readFile(new URL(path, root), 'utf8'));
const synthetic = {parts: await json('synthetic-parts.json'), stats: await json('gene-stats.json')};
const data = withInclusiveRunTotals(
  withSyntheticRunTotals(withIntermediateRunTotals(withCoreRunTotals(await json('dashboard.json'))), synthetic),
  await json('atac-sources.json'));
const loadGene = async (symbol, accession) => accession
  ? withCoreDesign((await json(`genes/${symbol}/${accession}.json`)).row) : data.genes[symbol];
const referenceFiles = new Map();
let regionalReference;
async function readReference(start, end) {
  const chunk = data.reference.find(part => part.start <= start && end <= part.end);
  if (!chunk) {
    const {region} = data.sources;
    assert(region.start <= start && end <= region.end, `Missing hg38 interval ${start}–${end}`);
    regionalReference ??= readFile(new URL(data.runs.native.reference.file, root)).then(gunzipSync);
    return (await regionalReference).toString('ascii', start - region.start, end - region.start);
  }
  if (!referenceFiles.has(chunk.file)) referenceFiles.set(chunk.file, readFile(new URL(chunk.file, root), 'utf8'));
  return (await referenceFiles.get(chunk.file)).slice(start - chunk.start, end - chunk.start);
}

const sequences = file => file.trim().split('>').slice(1).map(record => record.split('\n').slice(1).join(''));
const tags = new Set();
const markedSequences = new Set();
const recordIds = new Set();
const fourfoldFamilies = new Set(['TC', 'CT', 'CC', 'CG', 'AC', 'GT', 'GC', 'GG']);
let records = 0;
let runs = 0;
for (const [name, run] of Object.entries(data.runs)) {
  if (run.strategy === 'native') continue;
  const loadRunGene = run.strategy === 'inclusive'
    ? async symbol => inclusiveWithAtac(await loadGene(symbol), new Set([hap1Source.id]), data.inclusiveAtac)
    : loadGene;
  const baseline = await exportRun(name, run, data.sources, {}, loadRunGene, readReference, {synthetic});
  const marked = await exportRun(name, run, data.sources, {}, loadRunGene, readReference, {seed: '2026', noncoding: true, synthetic});
  const repeated = await exportRun(name, run, data.sources, {}, loadRunGene, readReference, {seed: '2026', noncoding: true, synthetic});
  const changed = await exportRun(name, run, data.sources, {}, loadRunGene, readReference, {seed: '2027', noncoding: true, synthetic});
  assert.deepEqual(marked, repeated);
  assert.notEqual(marked[`${name}.fa`], changed[`${name}.fa`]);
  assert.equal(baseline[`${name}.mapping.tsv`], marked[`${name}.mapping.tsv`]);
  assert.equal(baseline['watermark.tsv'], undefined);
  const manifest = JSON.parse(marked['manifest.json']);
  assert.equal(manifest.watermark.seed, '2026');
  const headers = marked[`${name}.fa`].split('\n').filter(line => line.startsWith('>'));
  assert.deepEqual(headers, manifest.sequences.map(({contig}) => `>${contig}`));
  for (const header of headers) {
    assert.match(header, /^>[A-Za-z0-9_]{1,15}$/);
    assert(!recordIds.has(header), `${name} has a duplicate FASTA ID`);
    recordIds.add(header);
  }
  const original = sequences(baseline[`${name}.fa`]);
  const withMarks = sequences(marked[`${name}.fa`]);
  const index = new Map(manifest.sequences.map((row, i) => [row.contig, i]));
  const observed = manifest.sequences.map(() => new Set());
  const reverseComplement = value => [...value].reverse().map(base => ({A: 'T', C: 'G', G: 'C', T: 'A'})[base]).join('');
  const codingEvidence = await Promise.all(manifest.sequences.map(async record => {
    const {features, strand} = await loadGene(record.gene);
    const positions = features.CDS.flatMap(([start, end]) => Array.from({length: end - start}, (_, i) => start + i));
    const reference = (await Promise.all(features.CDS.map(([start, end]) => readReference(start, end)))).join('').toUpperCase();
    if (strand === '-') positions.reverse();
    return {exons: features.Exon, offsets: new Map(positions.map((position, i) => [position, i])),
      sequence: strand === '-' ? reverseComplement(reference) : reference};
  }));
  for (const row of marked['watermark.tsv'].trim().split('\n').slice(1)) {
    const [contig, id, kind, , , , , hg38Start, , chunkStart, chunkEnd, edits, start, end, ref, alt] = row.split('\t');
    const i = index.get(contig);
    assert.equal(id, manifest.sequences[i].watermark.id);
    assert.equal(original[i].slice(+start, +end), ref);
    assert.equal(withMarks[i].slice(+start, +end), alt);
    const positions = edits.split(',').map(Number);
    assert.equal(positions.length, kind === 'CDS' ? 1 : 6);
    for (const pos of positions) {
      assert(!observed[i].has(pos));
      assert.notEqual(original[i][pos], withMarks[i][pos]);
      observed[i].add(pos);
    }
    if (kind === 'CDS') {
      const {exons, offsets, sequence} = codingEvidence[i];
      const hg38 = Number(hg38Start);
      assert(exons.some(([a, b]) => a + 11 <= hg38 && hg38 < b - 11), `${contig} exon buffer`);
      const offset = offsets.get(hg38);
      assert.equal(offset % 3, 2, `${contig} codon position`);
      assert(fourfoldFamilies.has(sequence.slice(offset - 2, offset)), `${contig} fourfold codon`);
    } else {
      assert(+chunkEnd - +chunkStart > 500);
      assert.equal(alt.length, 31);
      assert(!tags.has(alt) && !tags.has(reverseComplement(alt)));
      tags.add(alt);
    }
  }
  for (const [i, row] of manifest.sequences.entries()) {
    assert.equal(withMarks[i].length, original[i].length);
    assert(!markedSequences.has(withMarks[i]));
    markedSequences.add(withMarks[i]);
    const {cds, noncoding} = row.watermark;
    assert(cds.translation_preserved, `${name}/${row.gene} CDS translation`);
    assert.equal(cds.substitutions, Math.round(cds.annotated_bp / 100));
    assert.equal(noncoding.tagged_chunks, noncoding.eligible_chunks);
    assert.equal(observed[i].size, cds.substitutions + 6 * noncoding.tagged_chunks);
    assert.equal([...original[i]].filter((base, j) => base !== withMarks[i][j]).length, observed[i].size);
  }
  const seed = '2026';
  const codingOnly = await exportRun(name, run, data.sources, {}, loadRunGene, readReference, {seed, synthetic});
  const noncodingOnly = await exportRun(name, run, data.sources, {}, loadRunGene, readReference,
    {seed, coding: false, noncoding: true, synthetic});
  const unmarked = await exportRun(name, run, data.sources, {}, loadRunGene, readReference, {seed, coding: false, synthetic});
  assert.deepEqual(unmarked, baseline);
  for (const [files, kind] of [[codingOnly, 'CDS'], [noncodingOnly, 'noncoding']]) {
    const {watermark, sequences: markedGenes} = JSON.parse(files['manifest.json']);
    assert.equal(watermark.coding, kind === 'CDS');
    assert.equal(watermark.noncoding, kind === 'noncoding');
    const sequence = sequences(files[`${name}.fa`]);
    const sites = markedGenes.map(() => new Set());
    for (const row of files['watermark.tsv'].trim().split('\n').slice(1)) {
      const columns = row.split('\t');
      assert.equal(columns[2], kind);
      const i = index.get(columns[0]);
      for (const j of columns[11].split(',').map(Number)) {
        sites[i].add(j);
        assert.notEqual(sequence[i][j], original[i][j]);
        if (kind === 'CDS') assert.equal(sequence[i][j], withMarks[i][j]);
      }
    }
    for (const [i, {watermark: geneWatermark}] of markedGenes.entries()) {
      assert.notEqual(geneWatermark.id, manifest.sequences[i].watermark.id);
      assert.equal([...original[i]].filter((base, j) => base !== sequence[i][j]).length, sites[i].size);
      if (kind === 'CDS') assert.equal(sites[i].size, manifest.sequences[i].watermark.cds.substitutions);
      else assert.equal(sites[i].size, 6 * geneWatermark.noncoding.tagged_chunks);
    }
  }
  records += manifest.sequences.length;
  runs++;
}

let isoforms = 0;
for (const [symbol, {options}] of Object.entries(data.isoforms)) {
  for (const {transcript} of options) {
    const gene = await loadGene(symbol, transcript);
    if (gene.designs.native) assert.deepEqual(gene.designs.native.retained, [gene.locus]);
    const design = refineDesign(gene, 'core-full-utr', []);
    const row = await assembleGene(gene, 'core-full-utr', design, readReference,
      {run: data.runs['core-full-utr-26'].watermark_namespace, seed: 'isoforms', noncoding: true});
    assert.equal(row.manifest.watermark.noncoding.tagged_chunks, row.manifest.watermark.noncoding.eligible_chunks);
    isoforms++;
  }
}

const sod = data.genes.SOD1;
const start = sod.features.CDS[0][0] + 1;
const interrupted = refineDesign(sod, 'core', [{action: 'remove', start, end: start}]);
const partial = await assembleGene(sod, 'core', interrupted, readReference, {run: 'core-six', seed: 'test'});
assert.equal(partial.manifest.watermark.cds.status, 'cds_interrupted');
assert.equal(partial.manifest.watermark.cds.substitutions, 0);

const features = {Exon: [], CDS: [], '5′ UTR': [], '3′ UTR': [], Promoter: [], rE2G: [], ATAC: []};
const chunk = length => watermarkGene({features, strand: '+'}, 'core',
  [{kind: 'native', start: 0, end: length, sourceStart: 100, sourceEnd: 100 + length}],
  'ACGT'.repeat(126).slice(0, length), 'dd3a22131fd65bd53d9ce0ff07b2a3eb', {noncoding: true}).summary.noncoding;
assert.equal(chunk(500).tagged_chunks, 0);
assert.equal(chunk(501).tagged_chunks, 1);
console.log(`Verified all watermark modes across ${runs} runs, ${records} distinct marked sequences, ${tags.size} non-coding tags, and ${isoforms} isoforms.`);
