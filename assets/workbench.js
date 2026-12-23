import {loadDashboard, loadGene, loadTracks, readNativeReference, readReference} from './data.mjs?v=short-fasta';
import {assembleGene, assemblyComponents, exportRun, refineDesign} from './design.mjs?v=short-fasta';
import {isCoreStrategy} from './core-introns.mjs?v=core-variants';
import {defaultNativeFlank, exportNativeRun, nativeDesign, nativeFlankLimit} from './native.mjs?v=short-fasta';
import {syntheticDefaults, syntheticDesign} from './synthetic.mjs?v=sod1-runs';
import {designComposition, partitionDesignSegments} from './segments.mjs?v=strategy-composition';
import {availableTracks, layoutTracks} from './track-folding.mjs?v=detailed-atac';
import {hap1Source, inclusiveAtacProvenance, inclusiveWithAtac, usesDefaultAtac} from './inclusive-atac.mjs?v=sod1-runs';
import {watermarkSubstitutions} from './watermark.mjs?v=coding-watermark-v2';
import {readZipEntries, zipFiles} from './zip.mjs?v=sod1-runs';

const $ = id => document.getElementById(id);
const format = new Intl.NumberFormat('en-GB');
const initialRun = 'core-six';
const drafts = new Map();
const selectedIsoforms = new Map();
const watermarks = new Map();
const syntheticSelections = new Map();
const defaultAtacIds = new Set([hap1Source.id]);
const atacSelections = new Map();
const nativeFlanks = new Map();
const foldedTracks = new Set();
const panel = $('refinement');
const designControls = document.querySelectorAll('[data-design]');
const columnDownloads = document.querySelectorAll('[data-export-count]');
const watermarkBadges = new Map([...designControls].map(control => {
  const badge = document.createElement('span');
  badge.className = 'watermark-badge';
  badge.textContent = 'Watermarked';
  badge.hidden = true;
  badge.addEventListener('click', () => control.click());
  control.closest('td').querySelector('.design-links').append(badge);
  return [control.dataset.design, badge];
}));
const watermarkToggles = [
  {button: $('toggle-watermark'), mode: 'coding', label: 'CDS', kind: 'CDS'},
  {button: $('toggle-noncoding-watermark'), mode: 'noncoding', label: 'non-coding', kind: 'noncoding'},
];
const syntheticControls = document.querySelectorAll('[data-synthetic-part]');
const plotlyUrl = new URL('./plotly.min.js', import.meta.url).href;
const retainedTrackName = 'Retained sequence';
const watermarkTrackName = 'Watermark sites';
const segmentColors = {
  cds: '#9cbfe8',
  utr5: '#a6d4a3',
  utr3: '#a8dfd8',
  pls: '#f1cb83',
  re2g: '#e5aa9e',
  atac: '#d3b6e8',
  exon: '#cedbea',
  intron: '#c3c8d0',
  flank: 'rgba(108, 124, 143, 0.25)',
  synthetic: '#e4d6ef',
  'native-promoter': '#f1cb83',
};
const compositionLabels = {
  cds: 'CDS', utr5: '5′ UTR', utr3: '3′ UTR', exon: 'Other exon',
  pls: 'Promoter / PLS', re2g: 'rE2G enhancer', atac: 'ATAC',
  intron: 'Intron', synthetic: 'Other synthetic', flank: 'Flank / other reference',
};
let plotlyPromise;
let activeRun;
let busy = false;
let trackRequest = 0;
let selectedSegment;
let trackEvidence;
let utr3PreviewFrame;
let watermarkPreview;
let watermarkRequest = 0;

const atacIds = (name = activeRun.name) => atacSelections.get(name) ?? defaultAtacIds;
const nativeFlank = (name = activeRun.name) => nativeFlanks.get(name) ?? defaultNativeFlank;
const geneScope = ({genes}) => genes.length === 1 ? '1 gene' : `${genes.length} genes`;
const draftScope = name => activeRun?.data.runs[name]?.strategy === 'inclusive'
  ? `${name}/${[...atacIds(name)].sort().join(',')}` : name;
const runDraft = name => drafts.get(draftScope(name));
function draft() {
  const scope = draftScope(activeRun.name);
  if (!drafts.has(scope)) drafts.set(scope, new Map());
  return drafts.get(scope);
}
const defaultGene = gene => activeRun.data.genes[gene];
const geneRow = (gene = activeRun.gene) => selectedIsoforms.get(gene) || defaultGene(gene);
function designRow(row, strategy, name = activeRun.name, data = activeRun.data) {
  if (strategy !== 'inclusive') return row;
  return inclusiveWithAtac(row, atacIds(name), data.inclusiveAtac);
}
const draftKey = (gene, transcript = geneRow(gene).transcript) => `${gene}/${transcript}`;
const geneDraft = (gene = activeRun.gene) => runDraft(activeRun.name)?.get(draftKey(gene));
const syntheticKey = (name, gene, transcript) => `${name}/${draftKey(gene, transcript)}`;
const syntheticOverrides = (gene, name = activeRun.name, transcript) => syntheticSelections.get(syntheticKey(name, gene, transcript));
function baseline(gene = activeRun.gene, name = activeRun.name, row) {
  const {data} = activeRun;
  const {strategy} = data.runs[name];
  row ??= designRow(geneRow(gene), strategy, name, data);
  if (strategy === 'native') return nativeDesign(row, data.sources.region, nativeFlank(name));
  if (strategy === 'synthetic') return syntheticDesign(row, data.syntheticConfig, syntheticOverrides(gene, name));
  return row.designs[strategy];
}
const currentDesign = (gene = activeRun.gene, name = activeRun.name, row) =>
  runDraft(name)?.get(draftKey(gene)) ?? baseline(gene, name, row);
const retained = (gene = activeRun.gene) => currentDesign(gene).retained;
const watermarkSettings = (name, run = activeRun?.data.runs[name]) =>
  watermarks.get(name) ?? {coding: run?.strategy !== 'native', noncoding: false, seed: '1'};
const hasWatermark = ({coding, noncoding}) => coding || noncoding;
const runHasChanges = (name, run) => hasWatermark(watermarkSettings(name, run)) ||
  (run.strategy === 'native' && nativeFlank(name) !== defaultNativeFlank) ||
  (run.strategy === 'inclusive' && !usesDefaultAtac(atacIds(name))) || run.genes.some(gene =>
  selectedIsoforms.has(gene) || runDraft(name)?.has(draftKey(gene)) ||
  (run.strategy === 'synthetic' && syntheticOverrides(gene, name)));
const activeMarkers = () => watermarkPreview?.markers ?? [];

function coordinateRange(start, end) {
  return `${format.format(start + 1)}–${format.format(end)}`;
}

function formatWatermarkChange({hg38, from, to}) {
  return `chr21:${format.format(hg38 + 1)} ${from} → ${to}`;
}

function watermarkTooltip(seed, markers = activeMarkers()) {
  const changes = markers.flatMap(watermarkSubstitutions);
  const limit = 12;
  return [`${activeRun.gene} · Seed ${seed} · hg38 forward strand`,
    ...changes.slice(0, limit).map(formatWatermarkChange),
    ...(changes.length === 0 ? ['0 substitutions'] : []),
    ...(changes.length > limit ? [`${changes.length - limit} more substitutions in the marked regions and watermark.tsv`] : []),
  ].join('\n');
}

function watermarkNotes(segment) {
  const marks = activeMarkers().filter(marker => marker.hg38Start < segment.end && segment.start < marker.hg38End);
  const changes = marks.flatMap(watermarkSubstitutions).filter(({hg38}) => segment.start <= hg38 && hg38 < segment.end);
  return changes.length ? ['Watermark · hg38 forward strand', ...changes.map(formatWatermarkChange)] : [];
}

function sameLabelBoundary(left, right) {
  if (left.label !== right.label) return undefined;
  if (left.end < right.start) {
    const bp = right.start - left.end;
    const range = bp === 1 ? format.format(right.start) : coordinateRange(left.end, right.start);
    return `The design skips ${format.format(bp)} bp at chr21:${range} between these ${left.label} blocks.`;
  }
  const ends = left.annotations.filter(name => !right.annotations.includes(name));
  const starts = right.annotations.filter(name => !left.annotations.includes(name));
  const changes = [];
  if (ends.length) changes.push(`overlap ends for ${ends.join(', ')}`);
  if (starts.length) changes.push(`overlap starts for ${starts.join(', ')}`);
  if (!changes.length) return undefined;
  return `At chr21:${format.format(right.start + 1)}, ${changes.join(' and ')}.`;
}

function annotatedSegments() {
  const {strategy} = activeRun.run;
  const row = designRow(geneRow(), strategy);
  const {segments, insertions} = partitionDesignSegments(currentDesign(activeRun.gene, activeRun.name, row), row, strategy);
  for (let index = 1; index < segments.length; index++) {
    const left = segments[index - 1], right = segments[index];
    const reason = left.end === right.start && insertions.has(right.start)
      ? `A synthetic insertion separates the blocks at chr21:${format.format(right.start + 1)}.`
      : sameLabelBoundary(left, right);
    if (reason) {
      left.nextBoundary = reason;
      right.previousBoundary = reason;
    }
  }
  return segments;
}

function boundaryNotes(segment) {
  if (!segment) return [];
  const notes = [];
  if (segment.previousBoundary) notes.push(`Left boundary · ${segment.previousBoundary}`);
  if (segment.nextBoundary) notes.push(`Right boundary · ${segment.nextBoundary}`);
  return notes;
}

function segmentHighlight() {
  if (!selectedSegment) return [];
  const { start, end } = selectedSegment;
  return [{ type: 'rect', xref: 'x', yref: 'paper', x0: start, x1: end, y0: 0, y1: 1,
    fillcolor: '#a8c8e6', opacity: 0.25, line: { width: 1, color: '#315e87' }, layer: 'below' }];
}

function utr3Cut(bp) {
  const {features, strand} = geneRow();
  const minus = strand === '-';
  const spans = features['3′ UTR'];
  for (const [start, end] of minus ? spans.toReversed() : spans) {
    if (bp <= end - start) return minus ? end - bp : start + bp;
    bp -= end - start;
  }
}

function utr3State() {
  const row = geneRow();
  const spans = row.features['3′ UTR'];
  const present = spans.flatMap(([a, b]) => retained().map(([start, end]) =>
    [Math.max(a, start), Math.min(b, end)]).filter(([left, right]) => left < right));
  const bp = present.reduce((sum, [a, b]) => sum + b - a, 0);
  const total = spans.reduce((sum, [a, b]) => sum + b - a, 0);
  const cut = utr3Cut(bp);
  const split = present.some(([a, b]) => row.strand === '-' ? a < cut : b > cut);
  return {bp, total, cut: split ? undefined : cut};
}

function plotShapes(previewBp) {
  const shapes = [...(trackEvidence?.shapes || []), ...segmentHighlight()];
  if (trackEvidence?.utr3 && activeRun.run.strategy === 'core') {
    const cut = previewBp === undefined ? utr3State().cut : utr3Cut(previewBp);
    if (cut !== undefined && cut !== trackEvidence.utr3.boundary) {
      shapes.push({type: 'line', xref: 'x', yref: 'paper', x0: cut, x1: cut, y0: 0, y1: 1,
        line: {color: '#237369', width: 1.5}});
    }
  }
  return shapes;
}

function refreshTrackShapes(previewBp) {
  const chart = $('gene-tracks');
  if (!chart.hidden && chart.classList.contains('js-plotly-plot')) {
    return window.Plotly.relayout(chart, {shapes: plotShapes(previewBp)});
  }
}

function updateUtr3Length(bp, cut) {
  const coordinate = cut === undefined ? '' : ` · chr21:${format.format(cut)}`;
  $('utr3-length').textContent = `${format.format(bp)} bp${coordinate}`;
  $('utr3-bp').setAttribute('aria-valuetext', `${format.format(bp)} retained base pairs${coordinate}`);
}

function renderUtr3Tools() {
  const {strategy} = activeRun.run;
  const evidence = isCoreStrategy(strategy) ? trackEvidence?.utr3 : undefined;
  $('utr3-tools').hidden = !evidence;
  if (!evidence) return;
  const measured = Number.isFinite(evidence.boundary);
  const editable = strategy === 'core';
  $('utr3-zoom').disabled = busy;
  $('utr3-edit').hidden = !editable;
  if (editable) {
    const {bp, total, cut} = utr3State();
    const slider = $('utr3-bp');
    slider.max = total;
    slider.disabled = busy || !total;
    if (!busy) {
      slider.value = bp;
      updateUtr3Length(bp, cut);
    }
    $('utr3-fwhm').hidden = !measured;
    $('utr3-fwhm').disabled = busy || !total || (bp === evidence.retained_utr3_bp && cut !== undefined);
  } else {
    const bp = geneRow().features['3′ UTR'].reduce((sum, [start, end]) => sum + end - start, 0);
    $('utr3-length').textContent = `Full 3′ UTR · ${format.format(bp)} bp`;
  }
  const label = $('utr3-evidence');
  label.toggleAttribute('data-measured', measured);
  label.title = measured ? 'Transcript-side crossing at half the terminal-exon peak height' : evidence.reason;
  const fwhm = Number.isFinite(evidence.fwhm_bp) ? ` · FWHM ${format.format(Math.round(evidence.fwhm_bp))} bp` : '';
  label.textContent = measured ? `FWHM boundary chr21:${format.format(evidence.boundary)}${fwhm}` : 'FWHM boundary unavailable';
}

const isCoreUtr = segment => activeRun.run.strategy === 'core-full-utr' &&
  (segment?.annotations?.includes('5′ UTR') || segment?.annotations?.includes('3′ UTR'));
const canDeleteSegment = () => !busy && selectedSegment && activeRun.run.strategy !== 'native' && !isCoreUtr(selectedSegment);

function showSegmentSelection() {
  $('delete-segment').disabled = !canDeleteSegment();
  $('segment-selection').textContent = selectedSegment
    ? `${selectedSegment.description} · chr21:${coordinateRange(selectedSegment.start, selectedSegment.end)}` : '';
  $('segment-boundaries').textContent = boundaryNotes(selectedSegment).join('\n');
  for (const tile of $('retained-segments').children) {
    if (tile.dataset.category === 'synthetic') continue;
    const active = Number(tile.dataset.start) === selectedSegment?.start && Number(tile.dataset.end) === selectedSegment?.end;
    tile.classList.toggle('active', active);
    tile.querySelector('.segment-body').setAttribute('aria-pressed', String(active));
  }
  return refreshTrackShapes();
}

function selectSegment(segment) {
  if (busy) return;
  selectedSegment = segment;
  $('action-status').textContent = '';
  showSegmentSelection();
}

function resizeEdit(segment, start, end) {
  return {action: 'resize', start, end, from_start: segment.start + 1, from_end: segment.end};
}

function dragEdge(event, segment, edge, tile, count) {
  if (busy || event.button !== 0) return;
  event.preventDefault();
  selectSegment(segment);
  tile.querySelector('.segment-body').focus({ preventScroll: true });
  const handle = event.currentTarget;
  const pointer = event.pointerId;
  handle.setPointerCapture(pointer);
  const origin = event.clientX;
  const [low, high] = baseline().bounds;
  const preserveUtr = isCoreUtr(segment);
  const length = segment.end - segment.start;
  const scale = Math.max(1, length / tile.offsetWidth);
  const events = new AbortController();
  let start = segment.start, end = segment.end;
  function preview(move) {
    if (move.pointerId !== pointer) return;
    const delta = Math.round((move.clientX - origin) * scale);
    if (edge === 'left') start = Math.max(low, Math.min(preserveUtr ? segment.start : segment.end - 1, segment.start + delta));
    else end = Math.min(high, Math.max(preserveUtr ? segment.end : segment.start + 1, segment.end + delta));
    count.textContent = `${format.format(end - start)} bp`;
  }
  function finish(move) {
    if (move.pointerId !== pointer) return;
    const apply = move.type === 'pointerup';
    if (apply) preview(move);
    events.abort();
    count.textContent = `${format.format(length)} bp`;
    if (apply && (start !== segment.start || end !== segment.end)) addEdit(resizeEdit(segment, start + 1, end));
  }
  const options = {signal: events.signal};
  handle.addEventListener('pointermove', preview, options);
  for (const type of ['pointerup', 'pointercancel', 'lostpointercapture']) handle.addEventListener(type, finish, options);
}

const syntheticSegmentLabels = {promoter: 'Promoter', utr5: '5′ UTR', adapter: 'Start adapter', utr3: '3′ processing'};

function cassetteSegments() {
  const native = annotatedSegments();
  if (activeRun.run.strategy !== 'synthetic') return native;
  const inserted = assemblyComponents(currentDesign()).filter(part => part.event).map(part => ({
    category: 'synthetic', start: part.sourceStart, end: part.sourceEnd, insertion: part,
  }));
  return [...inserted, ...native].sort((a, b) => a.start - b.start);
}

function renderSegments() {
  const track = $('retained-segments');
  const segments = cassetteSegments();
  const previous = selectedSegment;
  selectedSegment = previous && segments.find(segment => segment.category === previous.category &&
    segment.start < previous.end && previous.start < segment.end);
  track.replaceChildren(...segments.map(segment => {
    const tile = document.createElement('div');
    tile.className = 'segment-cell';
    tile.dataset.category = segment.category;
    tile.style.setProperty('--segment-color', segmentColors[segment.category]);
    tile.dataset.start = segment.start;
    tile.dataset.end = segment.end;
    if (segment.previousBoundary) tile.dataset.splitBefore = '';
    const count = document.createElement('span');
    count.className = 'segment-bp';
    count.textContent = `${format.format(segment.end - segment.start)} bp`;
    const control = document.createElement('button');
    control.type = 'button';
    control.className = 'segment-body';
    if (segment.insertion) {
      const {start, end, event} = segment.insertion;
      count.textContent = `${format.format(end - start)} bp`;
      control.textContent = event.field === 'adapter' ? event.partName : event.partId;
      const label = `${syntheticSegmentLabels[event.field]} · ${event.partName} · ${count.textContent}`;
      control.title = `${label} · Cassette bp ${coordinateRange(start, end)}`;
      control.setAttribute('aria-label', label);
      control.addEventListener('click', () => {
        if (busy) return;
        selectedSegment = undefined;
        showSegmentSelection();
        [...syntheticControls].find(select => select.dataset.syntheticPart === event.field)?.focus();
      });
      tile.append(count, control);
      return tile;
    }
    if (segment.category === 'native-promoter') control.textContent = 'Promoter';
    else control.textContent = segment.label === 'rE2G enhancer' ? 'Enhancer' : segment.label;
    const label = `${segment.description} · ${count.textContent} · chr21:${coordinateRange(segment.start, segment.end)}`;
    const watermark = watermarkNotes(segment);
    tile.toggleAttribute('data-watermarked', watermark.length > 0);
    const notes = [...boundaryNotes(segment), ...watermark];
    const preserveUtr = isCoreUtr(segment);
    if (preserveUtr) notes.unshift('Core Full UTR keeps this UTR in full.');
    control.title = [label, ...notes].join('\n');
    control.setAttribute('aria-label', label);
    if (notes.length) control.setAttribute('aria-description', notes.join(' '));
    control.addEventListener('click', () => selectSegment(segment));
    tile.append(count, control);
    if (activeRun.run.strategy !== 'native') {
      for (const edge of ['left', 'right']) {
        const handle = document.createElement('span');
        handle.className = 'segment-handle';
        handle.dataset.edge = edge;
        handle.title = preserveUtr ? `Drag to extend the ${edge} boundary` : `Drag to resize the ${edge} boundary`;
        handle.setAttribute('aria-hidden', 'true');
        handle.textContent = edge === 'left' ? '‹' : '›';
        handle.addEventListener('pointerdown', event => dragEdge(event, segment, edge, tile, count));
        tile.append(handle);
      }
    }
    return tile;
  }));
  return showSegmentSelection();
}

function renderStrategyTotals() {
  const totals = new Map();
  for (const control of designControls) {
    const name = control.dataset.design;
    const run = activeRun.data.runs[name];
    const counts = new Map();
    let total = 0;
    for (const gene of run.genes) {
      const row = designRow(geneRow(gene), run.strategy, name);
      const design = currentDesign(gene, name, row);
      designComposition(design, row, run.strategy, counts);
      total += design.bp;
    }
    const label = `${format.format(total)} bp`;
    const scope = geneScope(run);
    control.setAttribute('aria-label', `${activeRun.data.strategies[run.strategy].name}, ${scope}, ${label}`);
    renderStrategyComposition(control, label, counts, total);
    totals.set(name, total);
  }
  return totals;
}

function compositionEntries(counts) {
  return Object.entries(compositionLabels).flatMap(([category, name]) => {
    const bp = counts.get(category);
    return bp > 0 ? [{category, bp, label: `${name} · ${format.format(bp)} bp`}] : [];
  });
}

function renderCompositionBar(bar, entries, total) {
  bar.replaceChildren(...entries.map(({category, bp, label}) => {
    const segment = document.createElement('span');
    segment.dataset.category = category;
    segment.dataset.bp = bp;
    segment.style.width = `${bp / total * 100}%`;
    segment.style.setProperty('--segment-color', segmentColors[category]);
    segment.title = label;
    return segment;
  }));
}

function renderStrategyComposition(control, totalLabel, counts, total) {
  let bar = control.querySelector('.composition-bar');
  if (!bar) {
    const label = document.createElement('span');
    label.className = 'design-bp';
    bar = document.createElement('span');
    bar.className = 'composition-bar';
    bar.setAttribute('aria-hidden', 'true');
    control.replaceChildren(label, bar);
  }
  control.querySelector('.design-bp').textContent = totalLabel;
  const entries = compositionEntries(counts);
  const description = entries.map(({label}) => label);
  const title = description.join('\n');
  if (control.title === title) return;
  control.title = title;
  control.setAttribute('aria-description', description.join('. '));
  renderCompositionBar(bar, entries, total);
}

function compositionKey(category, label) {
  const item = document.createElement('span');
  item.className = 'composition-key';
  item.dataset.category = category;
  item.style.setProperty('--segment-color', segmentColors[category]);
  item.textContent = label;
  return item;
}

function renderGeneComposition(design, row, strategy) {
  const counts = new Map();
  designComposition(design, row, strategy, counts);
  const entries = compositionEntries(counts);
  const bar = $('gene-composition-bar');
  const title = entries.map(({label}) => label).join('\n');
  if (bar.title === title) return;
  bar.title = title;
  renderCompositionBar(bar, entries, design.bp);
  $('gene-composition-legend').replaceChildren(...entries.map(({category, label}) => compositionKey(category, label)));
}

const compositionLegend = $('composition-legend');
compositionLegend.append(...Object.entries(compositionLabels).map(([category, label]) => compositionKey(category, label)));
compositionLegend.hidden = false;

function renderAtacControls() {
  const controls = $('inclusive-atac-controls');
  controls.hidden = activeRun.run.strategy !== 'inclusive';
  if (controls.hidden) return;
  const {inclusiveAtac} = activeRun.data;
  const picker = $('inclusive-atac-picker');
  picker.disabled = busy || atacIds().size === inclusiveAtac.datasets.length + 1;
  $('add-atac-source').disabled = picker.disabled || !picker.value;
  for (const chip of $('selected-atac-sources').children) chip.disabled = busy;
  const {atacWindow} = designRow(geneRow(), 'inclusive');
  const label = $('inclusive-atac-window');
  label.hidden = !atacWindow;
  if (atacWindow) {
    const [start, end] = atacWindow;
    label.textContent = `ATAC search around TSS · chr21:${coordinateRange(start, end)}`;
  }
}

function updateAtacMenu() {
  const sources = [hap1Source, ...activeRun.data.inclusiveAtac.datasets];
  const ids = atacIds();
  const picker = $('inclusive-atac-picker');
  const placeholder = new Option('Choose a cell type or tissue', '');
  const groups = new Map();
  for (const source of sources) {
    if (ids.has(source.id)) continue;
    if (!groups.has(source.group)) {
      const group = document.createElement('optgroup');
      group.label = source.group;
      groups.set(source.group, group);
    }
    const option = new Option(source.label, source.id);
    option.title = source.biosample ?? source.label;
    groups.get(source.group).append(option);
  }
  picker.replaceChildren(placeholder, ...groups.values());
  $('selected-atac-sources').replaceChildren(...sources.filter(source => ids.has(source.id)).map(source => {
    const button = document.createElement('button');
    button.type = 'button';
    button.textContent = `${source.label} ×`;
    button.setAttribute('aria-label', `Remove ${source.label}`);
    button.title = source.accession ? `${source.biosample} · ${source.accession}` : 'Wild-type HAP-1 · GSE108386';
    button.addEventListener('click', () => {
      if (busy) return;
      updateAtacSelection(source.id, false);
    });
    return button;
  }));
}

function updateAtacSelection(id, enabled) {
  const ids = new Set(atacIds());
  if (enabled) ids.add(id);
  else ids.delete(id);
  atacSelections.set(activeRun.name, ids);
  updateAtacMenu();
  refreshGene();
  $('inclusive-atac-picker').focus({preventScroll: true});
}

function renderDraft() {
  const {gene, name, run: {strategy}} = activeRun;
  const row = designRow(geneRow(gene), strategy);
  const design = currentDesign(gene, name, row);
  const bp = design.bp;
  const total = renderStrategyTotals().get(name);
  renderGeneComposition(design, row, strategy);
  for (const button of columnDownloads) button.disabled = busy;
  const native = strategy === 'native';
  $('edit-actions').hidden = native;
  $('watermark-controls').hidden = native;
  $('native-flank-controls').hidden = !native;
  if (native) {
    $('native-flank').disabled = busy;
    $('native-flank').max = nativeFlankLimit(activeRun.run.genes.map(gene => geneRow(gene)), activeRun.data.sources.region);
  }
  const lostCds = row.features.CDS.reduce((lost, [a, b]) =>
    lost + b - a - design.retained.reduce((sum, [x, y]) => sum + Math.max(0, Math.min(b, y) - Math.max(a, x)), 0), 0);
  const coding = lostCds ? ` Draft removes ${format.format(lostCds)} coding bp.` : '';
  const stitched = activeRun.run.genes.length > 1 ? ` · Stitched: ${format.format(total)} bp` : '';
  $('draft-info').textContent = native
    ? `${gene}: ${format.format(bp)} bp · chr21:${coordinateRange(...design.bounds)}${stitched}`
    : `${activeRun.gene}: ${format.format(bp)} bp · Run: ${format.format(total)} bp${coding}`;
  $('delete-segment').disabled = !canDeleteSegment();
  $('undo').disabled = busy || !geneDraft();
  const settings = watermarkSettings(activeRun.name);
  $('watermark-seed').disabled = busy;
  $('export-draft').disabled = busy;
  const status = $('watermark-status');
  const summary = watermarkPreview?.manifest.watermark;
  const counts = [];
  if (summary && settings.coding) {
    const {substitutions, target_substitutions, status, translation_preserved, annotated_bp} = summary.cds;
    const count = status === 'limited_sites' ? `${substitutions}/${target_substitutions}` : substitutions;
    counts.push(!translation_preserved && annotated_bp ? 'CDS skipped' : `${count} CDS substitutions`);
  }
  if (summary && settings.noncoding) {
    const {tagged_chunks, eligible_chunks} = summary.noncoding;
    const chunkCount = tagged_chunks === eligible_chunks ? tagged_chunks : `${tagged_chunks}/${eligible_chunks}`;
    counts.push(`${chunkCount} non-coding tags`);
  }
  status.textContent = counts.join(' · ');
  const tooltip = summary ? watermarkTooltip(settings.seed) : '';
  for (const {button, mode, label, kind} of watermarkToggles) {
    const enabled = settings[mode];
    button.disabled = busy;
    button.setAttribute('aria-pressed', String(enabled));
    button.textContent = `${enabled ? 'Remove' : 'Add'} ${label} watermark`;
    button.title = summary && enabled ? watermarkTooltip(settings.seed, activeMarkers().filter(mark => mark.kind === kind)) : '';
  }
  status.title = summary ? `${tooltip}\nWatermark ID ${summary.id}` : '';
  for (const [name, badge] of watermarkBadges) {
    const settings = watermarkSettings(name);
    const enabled = hasWatermark(settings);
    badge.hidden = !enabled;
    const selected = name === activeRun.name && tooltip;
    badge.title = enabled ? (selected || `Seed ${settings.seed} · Open the design to see gene substitutions`) : '';
  }
  $('isoform').disabled = busy || $('isoform').options.length < 2;
  renderAtacControls();
  renderSyntheticControls();
  renderUtr3Tools();
}

function renderLocus() {
  const { genes, strategy } = activeRun.run;
  const native = strategy === 'native';
  const { chrom, start, end } = activeRun.data.sources.region;
  const width = end - start;
  const rows = [];
  const ruler = document.createElement('div');
  ruler.className = 'locus-ruler';
  for (const tick of [start + 1, Math.floor((start + 1 + end) / 2), end]) {
    const label = document.createElement('span');
    label.textContent = format.format(tick);
    ruler.append(label);
  }
  function row(label, track) {
    const title = document.createElement('span');
    title.textContent = label;
    rows.push(title, track);
  }
  function place(mark, a, b) {
    mark.style.left = `${(a - start) / width * 100}%`;
    mark.style.width = `${(b - a) / width * 100}%`;
  }
  row(`hg38 ${chrom}`, ruler);
  const sequence = document.createElement('div');
  sequence.className = 'locus-track';
  const positions = document.createElement('div');
  positions.className = native ? 'locus-track native-loci' : 'locus-track';
  for (const gene of genes) {
    for (const [a, b] of retained(gene)) {
      const block = document.createElement('span');
      place(block, a, b);
      block.title = `${gene} · Retained chr21:${coordinateRange(a, b)}`;
      sequence.append(block);
    }
    const locus = native ? retained(gene)[0] : geneRow(gene).locus;
    const marker = document.createElement('button');
    marker.type = 'button';
    marker.tabIndex = -1;
    marker.title = `${gene} · chr21:${coordinateRange(...locus)}`;
    marker.setAttribute('aria-label', marker.title);
    marker.setAttribute('aria-pressed', String(gene === activeRun.gene));
    marker.addEventListener('click', () => selectGene(gene, true));
    place(marker, ...locus);
    positions.append(marker);
  }
  row('Retained', sequence);
  row('Gene loci', positions);
  $('run-locus').replaceChildren(...rows);
}

function setGeneControls() {
  $('run-genes').replaceChildren(...activeRun.run.genes.map(gene => {
    const control = document.createElement('button');
    control.type = 'button';
    control.dataset.gene = gene;
    control.textContent = gene;
    control.addEventListener('click', () => selectGene(gene));
    return control;
  }));
}

function plotly() {
  plotlyPromise ??= new Promise((resolve, reject) => {
    const script = document.createElement('script');
    script.src = plotlyUrl;
    script.onload = () => resolve(window.Plotly);
    script.onerror = () => reject(new Error('The track viewer could not load.'));
    document.head.append(script);
  }).catch(error => {
    plotlyPromise = undefined;
    throw error;
  });
  return plotlyPromise;
}

function retainedTrackValues() {
  const segments = annotatedSegments();
  const colors = segments.map(({ category }) => segmentColors[category]);
  return {
    base: segments.map(({ start }) => start),
    x: segments.map(({ start, end }) => end - start),
    y: segments.map(() => 0),
    customdata: segments.map(segment => [segment.start + 1, segment.end, segment.description,
      [...boundaryNotes(segment), ...watermarkNotes(segment)].map(note => `<br>${note}`).join('')]),
    marker: { color: colors, line: { color: colors, width: .6 } },
    hovertemplate: '%{customdata[2]} %{customdata[0]:,}–%{customdata[1]:,}<br>%{x:,} bp%{customdata[3]}<extra></extra>',
  };
}

function watermarkTrackValues() {
  const markers = activeMarkers();
  return {
    x: markers.map(mark => (mark.hg38Start + mark.hg38End) / 2),
    y: markers.map(() => 0),
    customdata: markers.map(mark => [
      mark.kind === 'CDS' ? 'Synonymous coding substitution' : 'Non-coding tag',
      watermarkSubstitutions(mark).map(formatWatermarkChange).join('<br>'),
    ]),
  };
}

function renderTrackControls(figure) {
  const group = $('track-controls');
  group.replaceChildren(...availableTracks(figure).map(([key, {label}]) => {
    const button = document.createElement('button');
    button.type = 'button';
    button.setAttribute('aria-expanded', String(!foldedTracks.has(key)));
    button.setAttribute('aria-controls', 'gene-tracks');
    const icon = document.createElement('span');
    icon.className = 'track-toggle-icon';
    icon.setAttribute('aria-hidden', 'true');
    button.append(icon, label);
    button.addEventListener('click', async () => {
      if (busy) return;
      if (foldedTracks.has(key)) foldedTracks.delete(key);
      else foldedTracks.add(key);
      button.setAttribute('aria-expanded', String(!foldedTracks.has(key)));
      const request = trackRequest;
      try {
        await drawTracks(window.Plotly, $('gene-tracks').layout?.xaxis.range);
      } catch (error) {
        if (request === trackRequest) $('track-status').textContent = error.message;
      }
    });
    return button;
  }));
  group.hidden = !group.children.length;
}

function drawTracks(viewer, range = trackEvidence.locus) {
  const chart = $('gene-tracks');
  const figure = layoutTracks(trackEvidence.figure, foldedTracks, range);
  Object.assign(figure.data.find(trace => trace.name === retainedTrackName), retainedTrackValues());
  figure.data.push({
    name: watermarkTrackName, type: 'scatter', mode: 'markers', xaxis: 'x', yaxis: 'y',
    marker: {symbol: 'line-ns', color: '#753da1', size: 14, line: {color: '#753da1', width: 2}},
    hovertemplate: '<b>Watermark</b><br>%{customdata[0]} · hg38 forward strand<br>%{customdata[1]}<extra></extra>',
    ...watermarkTrackValues(),
  });
  trackEvidence.shapes = figure.layout.shapes;
  figure.layout.shapes = plotShapes();
  const evidenceLabels = availableTracks(figure).map(([, {label}]) => label);
  const labels = ['RefSeq exons', 'retained sequence', ...evidenceLabels];
  chart.setAttribute('aria-label', `${labels.slice(0, -1).join(', ')} and ${labels.at(-1)} tracks`);
  chart.hidden = false;
  $('track-status').textContent = '';
  return viewer.react(chart, figure.data, figure.layout, {responsive: true, displayModeBar: false});
}

async function showTracks() {
  const request = ++trackRequest;
  const chart = $('gene-tracks');
  chart.hidden = true;
  $('track-controls').hidden = true;
  $('track-status').textContent = 'Loading tracks…';
  try {
    const gene = activeRun.gene;
    const {strategy} = activeRun.run;
    const row = designRow(geneRow(), strategy);
    const trackRow = strategy === 'native' ? {...row, designs: {...row.designs, native: currentDesign()}} : row;
    const response = loadTracks(gene, strategy, row.transcript, trackRow);
    const [viewer, figure] = await Promise.all([plotly(), response]);
    if (request !== trackRequest) return;
    trackEvidence = {figure, utr3: figure.layout.meta.utr3, locus: figure.layout.meta.coordinate_range};
    await drawTracks(viewer);
    if (request !== trackRequest) return;
    renderTrackControls(figure);
    renderUtr3Tools();
  } catch (error) {
    if (request !== trackRequest) return;
    chart.hidden = true;
    $('track-status').textContent = error.message;
  }
}

function selectGene(gene, focus = false) {
  if (busy) return;
  activeRun.gene = gene;
  for (const control of $('run-genes').children) {
    const selected = control.dataset.gene === gene;
    control.setAttribute('aria-pressed', String(selected));
    if (selected && focus) control.focus({ preventScroll: true });
  }
  refreshGene();
  showIsoformOptions(gene);
}

function renderGeneStats(row) {
  const {stats} = activeRun.data.syntheticConfig;
  const gene = stats.genes[row.gene];
  const isoform = gene.isoforms[row.transcript];
  const fitness = screen => Number.isFinite(gene.fitness[screen])
    ? `${gene.fitness[screen].toFixed(3)} (${gene.ranks[screen]})` : '—';
  const rna = isoform.rnaStatus === 'zero_positive_coverage'
    ? 'zero positive RNA signal' : `${(100 * isoform.rnaScore).toFixed(2)}% score`;
  const values = [row.gene, row.transcript, row.strand, format.format(isoform.cdsBp), rna,
    fitness('dgrna'), fitness('Toronto'), gene.tpm?.toFixed(2) ?? '—',
    gene.regulators == null ? '—' : format.format(gene.regulators), coordinateRange(isoform.start, isoform.end)];
  $('gene-stats-values').replaceChildren(...values.map(value => {
    const cell = document.createElement('td');
    cell.textContent = value;
    return cell;
  }));
}

function renderSyntheticControls() {
  const hidden = activeRun.run.strategy !== 'synthetic';
  $('synthetic-elements').hidden = hidden;
  $('promoter-evidence').hidden = hidden;
  if (hidden) return;
  const {parts} = activeRun.data.syntheticConfig;
  const design = currentDesign();
  const {selections, guidance} = design.synthetic_parts;
  for (const control of syntheticControls) {
    const field = control.dataset.syntheticPart;
    if (!control.options.length) {
      control.replaceChildren(...parts[field].map(part => {
        const band = parts.promoterCategories[part.strength_category];
        const name = part.bp ? `${part.name} · ${part.bp} bp` : part.name;
        return new Option(band ? `${name} · ${band.label}` : name, part.id);
      }));
    }
    if (field === 'promoter') {
      const bp = selections.promoter.id === 'native' ? selections.promoter.bp
        : design.nativePromoterSpans.reduce((total, [start, end]) => total + end - start, 0);
      control.querySelector('option[value="native"]').text = `Native · ${format.format(bp)} bp`;
    }
    control.value = selections[field].id;
    control.disabled = busy;
    control.title = selections[field].source_detail ?? '';
  }
  const info = $('promoter-guide');
  const target = Number.isFinite(guidance.target_tpm) ? `${guidance.target_tpm.toFixed(2)} TPM` : 'unavailable';
  const targetBand = parts.promoterCategories[guidance.target_category];
  const defaultName = parts.promoter.find(part => part.id === design.synthetic_parts.promoter_default).name;
  info.textContent = targetBand ? `${target} → ${targetBand.label} · Default ${defaultName}` : `Gene TPM ${target} · Default Native`;
  info.title = guidance.reason;
  const nativeBp = [...syntheticControls].find(control => control.dataset.syntheticPart === 'promoter')
    .querySelector('option[value="native"]').text.replace('Native · ', '');
  $('promoter-evidence-rows').replaceChildren(...parts.promoter.map(part => {
    const row = document.createElement('tr');
    row.setAttribute('aria-selected', String(part.id === selections.promoter.id));
    const band = parts.promoterCategories[part.strength_category];
    const category = band ? `${band.label} (${band.target_tpm_range} TPM)` : part.id === 'native' ? 'Gene-specific' : 'Reference window';
    for (const value of [part.name, part.bp ? `${part.bp} bp` : nativeBp, category]) {
      const cell = document.createElement('td');
      cell.textContent = value;
      row.append(cell);
    }
    const evidence = part.expression_evidence;
    const cell = document.createElement('td');
    cell.textContent = evidence.summary + ' ';
    for (const {label, url} of evidence.sources) {
      const link = document.createElement('a');
      link.textContent = label;
      link.href = url;
      link.target = '_blank';
      link.rel = 'noopener';
      cell.append(link, ' ');
    }
    row.append(cell);
    return row;
  }));
}

function refreshGene() {
  selectedSegment = undefined;
  watermarkPreview = undefined;
  trackEvidence = undefined;
  $('gene-tracks').hidden = true;
  $('utr3-zoom').setAttribute('aria-pressed', 'false');
  $('utr3-zoom').textContent = 'Zoom to 3′ UTR';
  const row = geneRow();
  $('gene-title').textContent = `${row.gene} · ${row.strand} strand`;
  renderGeneStats(row);
  $('action-status').textContent = '';
  renderLocus();
  renderSegments();
  renderDraft();
  showTracks();
  void refreshWatermark();
}

function showIsoformOptions(gene) {
  const picker = $('isoform');
  const {default: accession, options} = activeRun.data.isoforms[gene];
  picker.replaceChildren(...options.map(({ transcript, score }) => new Option(
    `${transcript} · ${(score * 100).toFixed(2)}%${transcript === accession ? ' · default' : ''}`, transcript)));
  picker.value = geneRow().transcript;
  picker.disabled = busy || options.length < 2;
}

async function selectIsoform(transcript) {
  const gene = activeRun.gene;
  if (geneRow().transcript === transcript) return;
  await whileBusy(async () => {
    if (transcript === defaultGene(gene).transcript) selectedIsoforms.delete(gene);
    else selectedIsoforms.set(gene, await loadGene(gene, transcript));
    refreshGene();
  });
  $('isoform').value = geneRow().transcript;
}

function highlightRun(name) {
  for (const control of designControls) {
    const active = control.dataset.design === name;
    control.setAttribute('aria-expanded', String(active));
    control.closest('td').classList.toggle('active', active);
  }
}

async function openRun(control, focus = false) {
  const name = control.dataset.design;
  try {
    const data = await loadDashboard();
    const run = data.runs[name];
    const previousGene = activeRun?.gene;
    const gene = run.genes.includes(previousGene) ? previousGene : run.genes[0];
    activeRun = {name, run, data, control};
    $('watermark-seed').value = watermarkSettings(name).seed;
    const scope = geneScope(run);
    $('draft-title').textContent = `${data.strategies[run.strategy].name} · ${scope}`;
    if (run.strategy === 'native') $('native-flank').value = nativeFlank(name);
    setGeneControls();
    if (run.strategy === 'inclusive') updateAtacMenu();
    panel.hidden = false;
    highlightRun(name);
    selectGene(gene, focus);
  } catch (error) {
    panel.hidden = false;
    $('action-status').textContent = error.message;
  }
}

for (const control of designControls) {
  control.addEventListener('click', () => {
    if (busy) return;
    if (activeRun?.control === control && !panel.hidden) closeDraft();
    else void openRun(control, true);
  });
}

function closeDraft() {
  ++trackRequest;
  panel.hidden = true;
  highlightRun(undefined);
  activeRun?.control.focus();
}

async function whileBusy(work) {
  if (busy) return;
  busy = true;
  $('action-status').textContent = '';
  if (activeRun) renderDraft();
  try {
    await work();
  } catch (error) {
    $('action-status').textContent = error.message;
    if (trackEvidence?.utr3 && activeRun.run.strategy === 'core') refreshTrackShapes();
  } finally {
    busy = false;
    if (activeRun) renderDraft();
  }
}

async function syncDraftView() {
  renderLocus();
  await refreshWatermark();
}

async function refreshRetainedTracks(request) {
  const chart = $('gene-tracks');
  const index = chart.data?.findIndex(trace => trace.name === retainedTrackName) ?? -1;
  if (chart.hidden || index < 0) return;
  const {marker, ...spans} = retainedTrackValues();
  const styles = {...spans, 'marker.color': marker.color, 'marker.line.color': marker.line.color};
  const values = Object.entries(styles).map(([field, value]) => [field, [value]]);
  await window.Plotly.restyle(chart, Object.fromEntries(values), [index]);
  if (request !== watermarkRequest || chart.hidden) return;
  const marksIndex = chart.data.findIndex(trace => trace.name === watermarkTrackName);
  if (marksIndex < 0) return;
  const marks = Object.entries(watermarkTrackValues()).map(([field, value]) => [field, [value]]);
  await window.Plotly.restyle(chart, Object.fromEntries(marks), [marksIndex]);
}

function updateEdits(edits) {
  return whileBusy(async () => {
    const {strategy} = activeRun.run;
    const design = refineDesign(designRow(geneRow(), strategy), strategy, edits, baseline());
    if (edits.length) draft().set(draftKey(activeRun.gene), {...design, edits});
    else draft().delete(draftKey(activeRun.gene));
    await syncDraftView();
  });
}

$('inclusive-atac-picker').addEventListener('change', renderAtacControls);
$('add-atac-source').addEventListener('click', () => {
  const id = $('inclusive-atac-picker').value;
  if (busy || !id) return;
  updateAtacSelection(id, true);
});

for (const control of syntheticControls) {
  control.addEventListener('change', () => {
    const {syntheticPart: field} = control.dataset;
    const selected = control.value;
    return whileBusy(async () => {
      const gene = activeRun.gene;
      const config = activeRun.data.syntheticConfig;
      const {selection: defaults} = syntheticDefaults(gene, config);
      const choices = {...syntheticOverrides(gene)};
      if (selected === defaults[field]) delete choices[field];
      else choices[field] = selected;
      const stock = syntheticDesign(geneRow(), config, choices);
      const edits = geneDraft()?.edits ?? [];
      const design = refineDesign(geneRow(), 'synthetic', edits, stock);
      const key = syntheticKey(activeRun.name, gene);
      if (Object.keys(choices).length) syntheticSelections.set(key, choices);
      else syntheticSelections.delete(key);
      if (edits.length) draft().set(draftKey(gene), {...design, edits});
      await syncDraftView();
    });
  });
}

function addEdit(edit) {
  return updateEdits([...(geneDraft()?.edits || []), edit]);
}

function deleteSegment() {
  if (canDeleteSegment()) addEdit({ action: 'remove', start: selectedSegment.start + 1, end: selectedSegment.end });
}

function undoEdit() {
  if (geneDraft()) updateEdits(geneDraft().edits.slice(0, -1));
}

function applyUtr3(bp) {
  const current = utr3State();
  if (bp !== current.bp || current.cut === undefined) addEdit({action: 'utr3', bp});
}

$('utr3-bp').addEventListener('input', event => {
  const bp = event.target.valueAsNumber;
  updateUtr3Length(bp, utr3Cut(bp));
  if (utr3PreviewFrame) return;
  const request = trackRequest;
  utr3PreviewFrame = requestAnimationFrame(() => {
    utr3PreviewFrame = undefined;
    if (request === trackRequest && !busy) refreshTrackShapes($('utr3-bp').valueAsNumber);
  });
});
$('utr3-bp').addEventListener('change', event => applyUtr3(event.target.valueAsNumber));
$('utr3-fwhm').addEventListener('click', () => applyUtr3(trackEvidence.utr3.retained_utr3_bp));
$('utr3-zoom').addEventListener('click', event => {
  const control = event.currentTarget;
  const zoom = control.getAttribute('aria-pressed') !== 'true';
  control.setAttribute('aria-pressed', String(zoom));
  control.textContent = zoom ? 'Full locus' : 'Zoom to 3′ UTR';
  const chart = $('gene-tracks');
  const range = zoom ? trackEvidence.utr3.focus : trackEvidence.locus;
  const axes = Object.keys(chart.layout).filter(key => /^xaxis\d*$/.test(key));
  window.Plotly.relayout(chart, Object.fromEntries(axes.map(key => [`${key}.range`, range])));
});

$('close-draft').addEventListener('click', closeDraft);
$('isoform').addEventListener('change', event => selectIsoform(event.target.value));
$('delete-segment').addEventListener('click', deleteSegment);
$('undo').addEventListener('click', undoEdit);
document.addEventListener('keydown', event => {
  if (panel.hidden || busy || activeRun?.run.strategy === 'native' ||
      event.target.closest('input, textarea, select, [contenteditable]')) return;
  if ((event.ctrlKey || event.metaKey) && !event.shiftKey && event.key.toLowerCase() === 'z' && geneDraft()) {
    event.preventDefault();
    undoEdit();
  } else if ((event.key === 'Delete' || event.key === 'Backspace') && event.target.closest('.segment-cell:not([data-category="synthetic"]) .segment-body')) {
    event.preventDefault();
    deleteSegment();
  }
});
async function refreshWatermark() {
  const request = ++watermarkRequest;
  const {name, run} = activeRun;
  const settings = watermarkSettings(name);
  watermarkPreview = undefined;
  if (hasWatermark(settings)) {
    const row = designRow(geneRow(), run.strategy);
    try {
      const design = currentDesign();
      const reader = run.strategy === 'inclusive' ? readNativeReference : readReference;
      const preview = await assembleGene(row, run.strategy, design, reader,
        {...settings, run: run.watermark_namespace ?? name}, run.genes.length);
      if (request !== watermarkRequest) return;
      watermarkPreview = preview;
    } catch (error) {
      if (request !== watermarkRequest) return;
      $('action-status').textContent = error.message;
    }
  }
  await renderSegments();
  if (request !== watermarkRequest) return;
  renderDraft();
  await refreshRetainedTracks(request);
}

function setWatermark(settings) {
  watermarks.set(activeRun.name, settings);
  const update = refreshWatermark();
  renderDraft();
  return update;
}

const inputSeed = () => $('watermark-seed').value.trim() || '1';

for (const {button, mode} of watermarkToggles) {
  button.addEventListener('click', () => {
    const settings = watermarkSettings(activeRun.name);
    setWatermark({...settings, [mode]: !settings[mode], seed: inputSeed()});
  });
}
$('watermark-seed').addEventListener('input', () => {
  const settings = {...watermarkSettings(activeRun.name), seed: inputSeed()};
  if (hasWatermark(settings)) setWatermark(settings);
  else watermarks.set(activeRun.name, settings);
});
$('watermark-seed').addEventListener('change', event => {
  event.target.value = inputSeed();
});

$('native-flank').addEventListener('input', ({target}) => {
  if (!target.validity.valid || target.valueAsNumber === nativeFlank()) return;
  nativeFlanks.set(activeRun.name, target.valueAsNumber);
  refreshGene();
});
$('native-flank').addEventListener('change', ({target}) => {
  if (!target.reportValidity()) target.value = nativeFlank();
});

async function buildRunFiles(name, data) {
  const run = data.runs[name];
  if (run.strategy === 'native') {
    if (!runHasChanges(name, run)) {
      const nativeDownload = document.querySelector(`td[data-run="${name}"] .design-links a`);
      const response = await fetch(nativeDownload.href);
      if (!response.ok) throw new Error('Could not load the Native ZIP.');
      return readZipEntries(new Uint8Array(await response.arrayBuffer()));
    }
    const rows = run.genes.map(gene => selectedIsoforms.get(gene) ?? data.genes[gene]);
    return exportNativeRun(run, data.sources, rows, readNativeReference, nativeFlank(name));
  }
  const choices = {};
  for (const gene of run.genes) {
    const {transcript} = selectedIsoforms.get(gene) ?? data.genes[gene];
    const key = draftKey(gene, transcript);
    const edits = runDraft(name)?.get(key)?.edits ?? [];
    const parts = run.strategy === 'synthetic' ? syntheticOverrides(gene, name, transcript) : undefined;
    if (selectedIsoforms.has(gene) || edits.length || parts) choices[gene] = {transcript, edits, parts};
  }
  const settings = watermarkSettings(name, run);
  const sources = run.strategy === 'inclusive' ? {...data.sources,
    atac: inclusiveAtacProvenance(data.sources.atac, atacIds(name), data.inclusiveAtac)} : data.sources;
  const selectedGene = async (gene, transcript) => designRow(await loadGene(gene, transcript), run.strategy, name, data);
  const reader = run.strategy === 'inclusive' ? readNativeReference : readReference;
  return exportRun(name, run, sources, choices, selectedGene, reader, {...settings, synthetic: data.syntheticConfig});
}

function downloadZip(name, files) {
  const url = URL.createObjectURL(zipFiles(files));
  const link = document.createElement('a');
  link.href = url;
  link.download = `${name}.zip`;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

async function downloadRuns(name, data, runs) {
  const files = await Promise.all(runs.map(async run =>
    Object.entries(await buildRunFiles(run, data)).map(([path, content]) => [`${run}/${path}`, content])));
  downloadZip(name, Object.fromEntries(files.flat()));
}

for (const button of columnDownloads) {
  button.addEventListener('click', () => {
    const count = Number(button.dataset.exportCount);
    return whileBusy(async () => {
      const data = await loadDashboard();
      const runs = Object.entries(data.runs).filter(([, run]) => run.genes.length === count).map(([name]) => name);
      await downloadRuns(count === 1 ? 'sod1-designs' : `${count}-gene-designs`, data, runs);
    });
  });
}

$('export-draft').addEventListener('click', () => {
  const {name, data} = activeRun;
  whileBusy(async () => downloadZip(name, await buildRunFiles(name, data)));
});

for (const link of document.querySelectorAll('.design-links a')) {
  link.addEventListener('click', event => {
    const name = link.closest('td').dataset.run;
    const data = activeRun?.data;
    if (data && !runHasChanges(name, data.runs[name])) return;
    event.preventDefault();
    whileBusy(async () => downloadZip(name, await buildRunFiles(name, await loadDashboard())));
  });
}

$('export-all').addEventListener('click', event => {
  const data = activeRun?.data;
  if (data && !Object.entries(data.runs).some(([name, run]) => runHasChanges(name, run))) return;
  event.preventDefault();
  whileBusy(async () => {
    const data = await loadDashboard();
    await downloadRuns('all', data, Object.keys(data.runs));
  });
});

void openRun([...designControls].find(control => control.dataset.design === initialRun));
