import {loadDashboard, loadGene, loadTracks, readReference} from './data.mjs?v=core-minimal-flanks';
import {assembleGene, exportRun, refineDesign} from './design.mjs?v=watermark1';
import {partitionSegments} from './segments.mjs';
import {zipFiles} from './zip.mjs';

const $ = id => document.getElementById(id);
const format = new Intl.NumberFormat('en-GB');
const drafts = new Map();
const selectedIsoforms = new Map();
const watermarks = new Map();
const panel = $('refinement');
const designControls = document.querySelectorAll('[data-design]');
const plotlyUrl = new URL('./plotly.min.js', import.meta.url).href;
const retainedTrackName = 'Retained sequence';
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

const draft = () => drafts.get(activeRun.name);
const defaultGene = gene => activeRun.data.genes[gene];
const geneRow = (gene = activeRun.gene) => selectedIsoforms.get(gene) || defaultGene(gene);
const draftKey = gene => `${gene}/${geneRow(gene).transcript}`;
const geneDraft = (gene = activeRun.gene) => draft().get(draftKey(gene));
const baseline = (gene = activeRun.gene) => geneRow(gene).designs[activeRun.run.strategy];
const retained = (gene = activeRun.gene) => geneDraft(gene)?.retained || baseline(gene).retained;
const watermarkSettings = name => watermarks.get(name) ?? {enabled: false, seed: '1'};
const runHasChanges = (name, run) => watermarkSettings(name).enabled || run.genes.some(gene =>
  selectedIsoforms.has(gene) || drafts.get(name)?.has(draftKey(gene)));
const activeMarkers = () => watermarkPreview?.markers ?? [];

function coordinateRange(start, end) {
  return `${format.format(start + 1)}–${format.format(end)}`;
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
  const insertions = new Set(Object.keys(baseline().events).map(Number));
  const segments = partitionSegments(retained(), geneRow().features, activeRun.run.strategy, insertions);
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
  const row = geneRow();
  const minus = row.strand === '-';
  const spans = row.features['3′ UTR'];
  for (const [start, end] of minus ? spans.toReversed() : spans) {
    if (bp <= end - start) return minus ? end - bp : start + bp;
    bp -= end - start;
  }
}

function utr3State() {
  const spans = geneRow().features['3′ UTR'];
  const present = spans.flatMap(([a, b]) => retained().map(([start, end]) =>
    [Math.max(a, start), Math.min(b, end)]).filter(([left, right]) => left < right));
  const bp = present.reduce((sum, [a, b]) => sum + b - a, 0);
  const total = spans.reduce((sum, [a, b]) => sum + b - a, 0);
  const cut = utr3Cut(bp);
  const minus = geneRow().strand === '-';
  const split = present.some(([a, b]) => minus ? a < cut : b > cut);
  return {bp, total, cut: split ? undefined : cut};
}

function editableUtr3() {
  return activeRun.run.strategy === 'core';
}

function plotShapes(previewBp) {
  const shapes = [...(trackEvidence?.shapes || []), ...segmentHighlight()];
  if (trackEvidence?.utr3 && editableUtr3()) {
    const cut = previewBp === undefined ? utr3State().cut : utr3Cut(previewBp);
    if (cut !== undefined && cut !== trackEvidence.utr3.boundary) {
      shapes.push({type: 'line', xref: 'x', yref: 'paper', x0: cut, x1: cut, y0: 0, y1: 1,
        line: {color: '#237369', width: 1.5}});
    }
  }
  for (const marker of activeMarkers()) {
    const center = (marker.hg38Start + marker.hg38End) / 2;
    shapes.push({type: 'line', xref: 'x', yref: 'y', x0: center, x1: center, y0: -.34, y1: .34,
      line: {color: '#753da1', width: 1.5}});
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
  const evidence = trackEvidence?.utr3;
  $('utr3-tools').hidden = !evidence;
  if (!evidence) return;
  const state = utr3State();
  const editable = editableUtr3();
  const measured = evidence.boundary !== null;
  $('utr3-edit').hidden = !editable;
  $('utr3-zoom').disabled = busy;
  const slider = $('utr3-bp');
  slider.max = state.total;
  slider.disabled = busy;
  if (!busy) {
    slider.value = state.bp;
    updateUtr3Length(state.bp, state.cut);
  }
  $('utr3-fwhm').hidden = !measured;
  $('utr3-fwhm').disabled = busy || (state.bp === evidence.retained_utr3_bp && state.cut !== undefined);
  const label = $('utr3-evidence');
  label.toggleAttribute('data-measured', measured);
  label.title = measured ? 'Transcript-side crossing at half the terminal-exon peak height' : evidence.reason;
  const fwhm = Number.isFinite(evidence.fwhm_bp) ? ` · FWHM ${format.format(Math.round(evidence.fwhm_bp))} bp` : '';
  label.textContent = measured ? `FWHM cut chr21:${format.format(evidence.boundary)}${fwhm}` : 'Measured FWHM cut unavailable';
}

function showSegmentSelection() {
  $('delete-segment').disabled = busy || activeRun.run.strategy === 'native' || !selectedSegment;
  $('segment-selection').textContent = selectedSegment
    ? `${selectedSegment.description} · chr21:${coordinateRange(selectedSegment.start, selectedSegment.end)}` : '';
  $('segment-boundaries').textContent = boundaryNotes(selectedSegment).join('\n');
  for (const tile of $('retained-segments').children) {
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
  const length = segment.end - segment.start;
  const scale = Math.max(1, length / tile.offsetWidth);
  const events = new AbortController();
  let start = segment.start, end = segment.end;
  function preview(move) {
    if (move.pointerId !== pointer) return;
    const delta = Math.round((move.clientX - origin) * scale);
    if (edge === 'left') start = Math.max(low, Math.min(segment.end - 1, segment.start + delta));
    else end = Math.min(high, Math.max(segment.start + 1, segment.end + delta));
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

function renderSegments() {
  const track = $('retained-segments');
  const segments = annotatedSegments();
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
    control.textContent = segment.label === 'rE2G enhancer' ? 'Enhancer' : segment.label;
    const label = `${segment.description} · ${count.textContent} · chr21:${coordinateRange(segment.start, segment.end)}`;
    const notes = boundaryNotes(segment);
    const marks = activeMarkers().filter(marker => segment.start <= marker.hg38Start && marker.hg38End <= segment.end);
    if (marks.length) {
      tile.dataset.watermarked = '';
      notes.push(marks[0].kind === 'CDS' ? `${marks.length} synonymous substitutions` : 'Non-coding sequencing tag');
    }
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
        handle.title = `Drag to resize the ${edge} boundary`;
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

function renderDraft() {
  const stock = baseline();
  const bp = geneDraft()?.bp ?? stock.bp;
  const total = activeRun.run.genes.reduce((sum, gene) => sum + (geneDraft(gene)?.bp ?? baseline(gene).bp), 0);
  const native = activeRun.run.strategy === 'native';
  $('edit-actions').hidden = native;
  const scope = native
    ? ` · Entire original locus chr21:${coordinateRange(...stock.bounds)}.` : '';
  const current = retained();
  const lostCds = geneRow().features.CDS.reduce((lost, [a, b]) =>
    lost + b - a - current.reduce((sum, [x, y]) => sum + Math.max(0, Math.min(b, y) - Math.max(a, x)), 0), 0);
  const coding = lostCds ? ` Draft removes ${format.format(lostCds)} coding bp.` : '';
  $('draft-info').textContent = `${activeRun.gene}: ${format.format(bp)} bp · Run: ${format.format(total)} bp${scope}${coding}`;
  $('delete-segment').disabled = busy || native || !selectedSegment;
  $('undo').disabled = busy || !geneDraft();
  const settings = watermarkSettings(activeRun.name);
  const toggle = $('toggle-watermark');
  toggle.disabled = busy;
  toggle.setAttribute('aria-pressed', String(settings.enabled));
  toggle.textContent = settings.enabled ? 'Remove watermark' : 'Add watermark';
  $('watermark-seed').disabled = busy;
  $('export-draft').disabled = busy;
  const status = $('watermark-status');
  const summary = watermarkPreview?.manifest.watermark;
  const skippedCds = summary && !summary.cds.translation_preserved && summary.cds.annotated_bp;
  const tags = summary?.noncoding;
  const chunkCount = tags && tags.tagged_chunks !== tags.eligible_chunks
    ? `${tags.tagged_chunks}/${tags.eligible_chunks}` : tags?.tagged_chunks;
  status.textContent = summary
    ? `${summary.cds.substitutions} CDS substitutions · ${chunkCount} non-coding tags${skippedCds ? ' · CDS skipped' : ''}`
    : '';
  status.title = summary ? `Watermark ID ${summary.id}` : '';
  for (const control of designControls) {
    control.closest('td').toggleAttribute('data-watermarked', watermarkSettings(control.dataset.design).enabled);
  }
  $('isoform').disabled = busy || $('isoform').options.length < 2;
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
    for (const [a, b] of native ? [] : retained(gene)) {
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
  if (!native) row('Retained', sequence);
  row(native ? 'Retained loci' : 'Gene loci', positions);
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
      boundaryNotes(segment).map(note => `<br>${note}`).join('')]),
    marker: { color: colors, line: { color: colors, width: .6 } },
    hovertemplate: '%{customdata[2]} %{customdata[0]:,}–%{customdata[1]:,}<br>%{x:,} bp%{customdata[3]}<extra></extra>',
  };
}

async function showTracks() {
  const request = ++trackRequest;
  const chart = $('gene-tracks');
  chart.hidden = true;
  $('track-status').textContent = 'Loading tracks…';
  try {
    const gene = activeRun.gene;
    const response = loadTracks(gene, activeRun.run.strategy, geneRow().transcript);
    const [viewer, figure] = await Promise.all([plotly(), response]);
    if (request !== trackRequest) return;
    Object.assign(figure.data.find(trace => trace.name === retainedTrackName), retainedTrackValues());
    trackEvidence = {utr3: figure.layout.meta.utr3, shapes: figure.layout.shapes || [],
      locus: figure.layout.meta.coordinate_range};
    figure.layout.shapes = plotShapes();
    chart.setAttribute('aria-label', figure.layout.meta.re2g
      ? 'RefSeq exons, retained sequence, rE2G and HAP1 RNA-seq tracks'
      : 'RefSeq exons, retained sequence and HAP1 RNA-seq tracks');
    chart.hidden = false;
    $('track-status').textContent = '';
    await viewer.react(chart, figure.data, figure.layout, { responsive: true, displayModeBar: false });
    if (request === trackRequest) renderUtr3Tools();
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

function refreshGene() {
  selectedSegment = undefined;
  watermarkPreview = undefined;
  trackEvidence = undefined;
  $('gene-tracks').hidden = true;
  $('utr3-zoom').setAttribute('aria-pressed', 'false');
  $('utr3-zoom').textContent = 'Zoom to 3′ UTR';
  const row = geneRow();
  $('gene-title').textContent = `${row.gene} · ${row.strand} strand`;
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

for (const control of designControls) {
  control.addEventListener('click', async () => {
    if (busy) return;
    const name = control.dataset.design;
    if (activeRun?.name === name && !panel.hidden) {
      closeDraft();
      return;
    }
    try {
      const data = await loadDashboard();
      const run = data.runs[name];
      const previousGene = activeRun?.gene;
      const gene = run.genes.includes(previousGene) ? previousGene : run.genes[0];
      activeRun = { name, run, data, control };
      $('watermark-seed').value = watermarkSettings(name).seed;
      if (!drafts.has(name)) drafts.set(name, new Map());
      $('draft-title').textContent = `${data.strategies[run.strategy].name} · ${run.genes.length} genes`;
      setGeneControls();
      panel.hidden = false;
      highlightRun(name);
      selectGene(gene, true);
    } catch (error) {
      panel.hidden = false;
      $('action-status').textContent = error.message;
    }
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
  renderDraft();
  try {
    await work();
  } catch (error) {
    $('action-status').textContent = error.message;
    if (trackEvidence?.utr3) refreshTrackShapes();
  } finally {
    busy = false;
    renderDraft();
  }
}

function updateEdits(edits) {
  return whileBusy(async () => {
    const gene = activeRun.gene;
    const { bp, retained } = refineDesign(geneRow(), activeRun.run.strategy, edits);
    if (edits.length) draft().set(draftKey(gene), { edits, bp, retained });
    else draft().delete(draftKey(gene));
    renderLocus();
    await refreshWatermark();
    const chart = $('gene-tracks');
    const index = chart.data?.findIndex(trace => trace.name === retainedTrackName);
    if (!chart.hidden && index >= 0) {
      const { marker, ...spans } = retainedTrackValues();
      const styles = {...spans, 'marker.color': marker.color, 'marker.line.color': marker.line.color};
      const values = Object.entries(styles).map(([field, value]) => [field, [value]]);
      await window.Plotly.restyle(chart, Object.fromEntries(values), [index]);
    }
  });
}

function addEdit(edit) {
  return updateEdits([...(geneDraft()?.edits || []), edit]);
}

function deleteSegment() {
  if (selectedSegment) addEdit({ action: 'remove', start: selectedSegment.start + 1, end: selectedSegment.end });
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
  } else if ((event.key === 'Delete' || event.key === 'Backspace') && event.target.closest('.segment-body')) {
    event.preventDefault();
    deleteSegment();
  }
});
async function refreshWatermark() {
  const request = ++watermarkRequest;
  const {name, run} = activeRun;
  const {enabled, seed} = watermarkSettings(name);
  watermarkPreview = undefined;
  if (enabled) {
    const row = geneRow();
    try {
      const design = refineDesign(row, run.strategy, geneDraft()?.edits ?? []);
      const preview = await assembleGene(row, run.strategy, design, readReference, {run: name, seed});
      if (request !== watermarkRequest) return;
      watermarkPreview = preview;
    } catch (error) {
      if (request !== watermarkRequest) return;
      $('action-status').textContent = error.message;
    }
  }
  await renderSegments();
  if (request === watermarkRequest) renderDraft();
}

function setWatermark(settings) {
  watermarks.set(activeRun.name, settings);
  const update = refreshWatermark();
  renderDraft();
  return update;
}

const inputSeed = () => $('watermark-seed').value.trim() || '1';

$('toggle-watermark').addEventListener('click', () => {
  const {enabled} = watermarkSettings(activeRun.name);
  setWatermark({enabled: !enabled, seed: inputSeed()});
});
$('watermark-seed').addEventListener('input', () => {
  const {enabled} = watermarkSettings(activeRun.name);
  const settings = {enabled, seed: inputSeed()};
  if (enabled) setWatermark(settings);
  else watermarks.set(activeRun.name, settings);
});
$('watermark-seed').addEventListener('change', event => {
  event.target.value = inputSeed();
});

async function buildRunFiles(name, data) {
  const run = data.runs[name];
  const choices = {};
  for (const gene of run.genes) {
    const edits = drafts.get(name)?.get(draftKey(gene))?.edits ?? [];
    if (selectedIsoforms.has(gene) || edits.length) choices[gene] = {transcript: geneRow(gene).transcript, edits};
  }
  const {enabled, seed} = watermarkSettings(name);
  return exportRun(name, run, data.sources, choices, loadGene, readReference, {seed: enabled ? seed : undefined});
}

function downloadZip(name, files) {
  const url = URL.createObjectURL(zipFiles(files));
  const link = document.createElement('a');
  link.href = url;
  link.download = `${name}.zip`;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

$('export-draft').addEventListener('click', () => whileBusy(async () => {
  const {name, data} = activeRun;
  downloadZip(name, await buildRunFiles(name, data));
}));

for (const link of document.querySelectorAll('.design-links a')) {
  link.addEventListener('click', event => {
    const name = link.closest('td').dataset.run;
    const data = activeRun?.data;
    if (!data || !runHasChanges(name, data.runs[name])) return;
    event.preventDefault();
    whileBusy(async () => downloadZip(name, await buildRunFiles(name, data)));
  });
}

$('export-all').addEventListener('click', event => {
  const data = activeRun?.data;
  if (!data || !Object.entries(data.runs).some(([name, run]) => runHasChanges(name, run))) return;
  event.preventDefault();
  whileBusy(async () => {
    const files = await Promise.all(Object.keys(data.runs).map(async name =>
      Object.entries(await buildRunFiles(name, data)).map(([path, content]) => [`${name}/${path}`, content])));
    downloadZip('all', Object.fromEntries(files.flat()));
  });
});
