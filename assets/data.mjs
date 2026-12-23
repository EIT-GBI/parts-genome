import {isCoreStrategy, withCoreDesign, withCoreRunTotals} from './core-introns.mjs?v=core-variants';
import {withSyntheticRunTotals} from './synthetic.mjs?v=sod1-runs';
import {withIntermediateDesign, withIntermediateRunTotals} from './design.mjs?v=short-fasta';
import {addAtacTrack} from './atac-track.mjs?v=detailed-atac';
import {hap1Source, inclusiveWithAtac, withInclusiveRunTotals} from './inclusive-atac.mjs?v=sod1-runs';

const directory = new URL('../data/', import.meta.url);
const assets = new Map();

function load(path, format = 'json') {
  if (!assets.has(path)) {
    const request = fetch(new URL(path, directory)).then(response => {
      if (!response.ok) throw new Error(`Could not load ${path}.`);
      return format === 'json' ? response.json() : response.text();
    }).catch(error => {
      assets.delete(path);
      throw error;
    });
    assets.set(path, request);
  }
  return assets.get(path);
}

let dashboard;
const loadAtacSources = () => load('atac-sources.json?v=atac-50kb');
export const loadDashboard = () => dashboard ??= Promise.all([
  load('dashboard.json?v=sod1-runs'), load('synthetic-parts.json?v=synthetic-promoters'), load('gene-stats.json?v=core-26'), loadAtacSources(),
]).then(([snapshot, parts, stats, atac]) =>
  withInclusiveRunTotals(withSyntheticRunTotals(withIntermediateRunTotals(withCoreRunTotals(snapshot)), {parts, stats}), atac)).catch(error => {
  dashboard = undefined;
  throw error;
});

function transcriptAsset(gene, transcript) {
  return load(`genes/${encodeURIComponent(gene)}/${encodeURIComponent(transcript)}.json?v=hap1-atac`);
}

export async function loadGene(gene, transcript) {
  const {genes, isoforms} = await loadDashboard();
  const baseline = genes[gene];
  if (!baseline) throw new Error('This gene is outside the chromosome 21 cohort.');
  if (!transcript || transcript === baseline.transcript) return baseline;
  if (!isoforms[gene].options.some(option => option.transcript === transcript)) {
    throw new Error(`Choose a ranked coding RefSeq transcript for ${gene}.`);
  }
  const row = withCoreDesign((await transcriptAsset(gene, transcript)).row);
  return baseline.designs.intermediate ? withIntermediateDesign(row) : row;
}

export async function loadTracks(gene, strategy, transcript, selectedRow) {
  const {row, figures} = await transcriptAsset(gene, transcript);
  const core = isCoreStrategy(strategy);
  let current = selectedRow ?? (core ? withCoreDesign(row) : row);
  if (strategy === 'intermediate' && !selectedRow) current = await loadGene(gene, transcript);
  if (strategy === 'inclusive' && !selectedRow) {
    const {inclusiveAtac} = await loadDashboard();
    current = inclusiveWithAtac(row, new Set([hap1Source.id]), inclusiveAtac);
  }
  const design = current.designs[strategy];
  if (!design) throw new Error('This gene is outside the selected strategy.');
  const figure = structuredClone(core ? figures.core : figures.other);
  const [start, end] = design.bounds;
  for (const key of Object.keys(figure.layout)) {
    if (/^xaxis\d*$/.test(key)) figure.layout[key].range = [start, end];
  }
  figure.layout.meta.coordinate_range = [start, end];
  const signal = figure.data.find(trace => trace.name === 'HAP1 RNA-seq');
  const points = signal.x.map((position, index) => [position, signal.y[index]])
    .filter(([position]) => start <= position && position < end);
  signal.x = points.map(([position]) => position);
  signal.y = points.map(([, value]) => value);
  if (strategy === 'inclusive') {
    const {atacTracks: {hap1, added}, atacWindow} = current;
    const [hap1Signal, ...extraSignals] = await Promise.all([
      hap1 ? load('hap1-atac-signal.json?v=atac-50kb') : null,
      ...added.map(({id}) => load(`atac-signal/${encodeURIComponent(id)}.json?v=atac-50kb`)),
    ]);
    if (atacWindow) {
      figure.layout.shapes = [...(figure.layout.shapes ?? []), ...atacWindow.map(position => ({
        type: 'line', xref: 'x', yref: 'paper', x0: position, x1: position, y0: 0, y1: 1,
        line: {color: '#7852a3', width: 1, dash: 'dot'},
      }))];
    }
    if (hap1Signal) {
      const {rpm, ...coverage} = hap1Signal.genes[gene];
      addAtacTrack(figure, {...coverage, values: rpm}, hap1);
    }
    for (const [index, {genes, source}] of extraSignals.entries()) {
      const {id, label, peaks} = added[index];
      addAtacTrack(figure, genes[gene], peaks, {sourceId: id, label: `${label} ATAC`, unit: source.unit});
    }
  }
  return figure;
}

export async function readReference(start, end) {
  const {reference} = await loadDashboard();
  const tile = reference.find(chunk => chunk.start <= start && end <= chunk.end);
  if (tile) return readTile(tile, start, end);

  const {reference: extensions} = await loadAtacSources();
  const tiles = [...reference, ...extensions];
  const slices = [];
  for (let cursor = start; cursor < end;) {
    const covering = tiles.find(chunk => chunk.start <= cursor && cursor < chunk.end);
    if (!covering) throw new Error('The requested interval falls outside the packaged hg38 loci.');
    const next = Math.min(end, covering.end);
    slices.push(readTile(covering, cursor, next));
    cursor = next;
  }
  return (await Promise.all(slices)).join('');
}

let nativeReference;

export async function readNativeReference(start, end) {
  const {runs, sources} = await loadDashboard();
  const {region} = sources;
  if (start < region.start || end > region.end || end <= start) throw new Error('Choose an interval within the chr21 region.');
  nativeReference ??= fetch(new URL(runs.native.reference.file, directory)).then(async response => {
    if (!response.ok) throw new Error('Could not load the Native hg38 reference.');
    const stream = response.body.pipeThrough(new DecompressionStream('gzip'));
    const sequence = await new Response(stream).text();
    if (sequence.length !== region.end - region.start) throw new Error('The Native hg38 reference is incomplete.');
    return sequence;
  }).catch(error => {
    nativeReference = undefined;
    throw error;
  });
  return (await nativeReference).slice(start - region.start, end - region.start);
}

async function readTile(tile, start, end) {
  const sequence = await load(tile.file, 'text');
  if (sequence.length !== tile.end - tile.start) throw new Error('The hg38 reference tile is incomplete.');
  return sequence.slice(start - tile.start, end - tile.start);
}
