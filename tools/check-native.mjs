import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFile} from 'node:fs/promises';
import {gunzipSync, inflateRawSync} from 'node:zlib';
import {defaultNativeFlank, exportNativeRun, nativeDesign, nativeFlankLimit} from '../assets/native.mjs';
import {readZipEntries, zipFiles} from '../assets/zip.mjs';

const data = new URL('../data/', import.meta.url);
const json = async name => JSON.parse(await readFile(new URL(name, data)));
const dashboard = await json('dashboard.json');
const {native} = dashboard.runs;
const {region} = dashboard.sources;
for (const name of ['native', 'native-sod1']) {
  const archive = await readFile(new URL(`../downloads/${name}.zip`, data));
  const entries = readZipEntries(archive);
  const bundle = readZipEntries(new Uint8Array(await zipFiles(entries).arrayBuffer()));
  const fasta = bundle['native.fa'];
  const dna = (fasta.method === 8 ? inflateRawSync(fasta.data) : Buffer.from(fasta.data)).toString('ascii');
  assert.equal(dna.trimEnd().split('\n').slice(1).join('').length, dashboard.runs[name].bp);
}
assert.deepEqual(native.genes, dashboard.runs['miniec-v3'].genes);
const genes = native.genes.map(name => dashboard.genes[name]);
const reference = gunzipSync(await readFile(new URL(native.reference.file, data))).toString('ascii');
assert.equal(reference.length, region.end - region.start);
assert.equal(createHash('sha256').update(reference).digest('hex'), native.reference.sha256);
const readReference = (start, end) => reference.slice(start - region.start, end - region.start);
assert.equal(defaultNativeFlank, 10000);
assert.equal(nativeFlankLimit(genes, region), 2202149);
assert.deepEqual(genes.map(gene => nativeDesign(gene, region).bounds),
  [[31649192, 31741415], [46275841, 46302518], [36125714, 36440492]]);

const {row: alternateYbey} = await json('genes/YBEY/NM_058181.3.json');
for (const [flank, rows, total] of [
  [0, genes, 373678], [defaultNativeFlank, genes, 433678], [25000, [genes[0], alternateYbey, genes[2]], 528911],
]) {
  const files = await exportNativeRun(native, dashboard.sources, rows, readReference, flank);
  const [header, ...lines] = files['native.fa'].trimEnd().split('\n');
  assert.equal(header, '>chr21_N3');
  const sequence = lines.join('');
  const manifest = JSON.parse(files['manifest.json']);
  assert.equal(manifest.sequences[0].contig, 'chr21_N3');
  assert.equal(manifest.flank_bp_per_end, flank);
  assert.equal(manifest.sequences[0].bp, total);
  assert.equal(sequence.length, total);
  assert.equal(manifest.sequences[0].sha256, createHash('sha256').update(sequence).digest('hex'));
  const bed = files['native.bed'].trimEnd().split('\n').map(line => line.split('\t'));
  const mappings = files['native.mapping.tsv'].trimEnd().split('\n').slice(1);
  let offset = 0;
  for (const [i, locus] of manifest.loci.entries()) {
    const gene = rows[i];
    const [start, end] = nativeDesign(gene, region, flank).bounds;
    assert.equal(locus.transcript, gene.transcript);
    assert.deepEqual(locus.hg38, [start, end]);
    assert.equal(locus.start, offset);
    assert.equal(locus.end, offset + end - start);
    assert.equal(sequence.slice(locus.start, locus.end), readReference(start, end));
    assert.equal(mappings[i], ['chr21_N3', offset, locus.end, 'native', 'chr21', start, end, gene.gene].join('\t'));
    for (const feature of ['Promoter', 'rE2G']) {
      for (const [a, b] of gene.features[feature]) {
        assert(start <= a && b <= end);
        assert(bed.some(([, x, y, name]) => name === `${gene.gene}_${feature}` && +x <= offset + a - start && offset + b - start <= +y));
      }
    }
    offset = locus.end;
  }
  assert.equal(offset, total);
  assert.equal(files['watermark.tsv'], undefined);
}

console.log('Verified stitched Native FASTAs, regulator coordinates, and isoform and flank changes.');
