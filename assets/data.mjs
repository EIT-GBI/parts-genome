import {withCoreIntrons, withCoreRunTotals} from './core-introns.mjs?v=core-minimal-flanks';
import {withSyntheticRunTotals} from './synthetic.mjs?v=promoter-categories';
import {addAtacTrack} from './atac-track.mjs?v=hap1-atac-track';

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
export const loadDashboard = () => dashboard ??= Promise.all([
  load('dashboard.json?v=hap1-atac-label'), load('synthetic-parts.json?v=promoter-categories'), load('gene-stats.json'),
]).then(([snapshot, parts, stats]) => withSyntheticRunTotals(withCoreRunTotals(snapshot), {parts, stats})).catch(error => {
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
  return withCoreIntrons((await transcriptAsset(gene, transcript)).row);
}

export async function loadTracks(gene, strategy, transcript) {
  const {row, figures} = await transcriptAsset(gene, transcript);
  const design = row.designs[strategy];
  if (!design) throw new Error('This gene is outside the selected strategy.');
  const figure = structuredClone(strategy === 'core' ? figures.core : figures.other);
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
    const {genes} = await load('hap1-atac-signal.json?v=hap1-atac-track');
    addAtacTrack(figure, signal, genes[gene], row.features.ATAC);
  }
  return figure;
}

export async function readReference(start, end) {
  const {reference} = await loadDashboard();
  const tile = reference.find(chunk => chunk.start <= start && end <= chunk.end);
  if (!tile) throw new Error('The requested interval falls outside the packaged hg38 loci.');
  const sequence = await load(tile.file, 'text');
  if (sequence.length !== tile.end - tile.start) throw new Error('The hg38 reference tile is incomplete.');
  return sequence.slice(start - tile.start, end - tile.start);
}
