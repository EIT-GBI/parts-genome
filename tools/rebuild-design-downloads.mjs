import {execFileSync} from 'node:child_process';
import {mkdir, mkdtemp, readFile, rm, writeFile} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {gunzipSync} from 'node:zlib';
import {withCoreRunTotals} from '../assets/core-introns.mjs';
import {withSyntheticRunTotals} from '../assets/synthetic.mjs';
import {exportRun, withIntermediateRunTotals} from '../assets/design.mjs';
import {exportNativeRun} from '../assets/native.mjs';
import {hap1Source, inclusiveAtacProvenance, inclusiveWithAtac, withInclusiveRunTotals} from '../assets/inclusive-atac.mjs';

const requested = process.argv.slice(2);
const site = new URL('../', import.meta.url);
const data = new URL('data/', site);
const downloads = new URL('downloads/', site);
const json = async name => JSON.parse(await readFile(new URL(name, data), 'utf8'));
const synthetic = {parts: await json('synthetic-parts.json'), stats: await json('gene-stats.json')};
const dashboard = withInclusiveRunTotals(
  withSyntheticRunTotals(withIntermediateRunTotals(withCoreRunTotals(await json('dashboard.json'))), synthetic),
  await json('atac-sources.json'));
const defaults = ['core', 'core-full-utr', 'native', 'synthetic', 'inclusive', 'regulatory-aware-three',
  'regulatory-aware-sod1', 'intermediate-sod1', 'miniec-v3-sod1'];
const selections = new Set(requested.length ? requested : defaults);
const supported = ['core', 'core-full-utr', 'native', 'synthetic', 'inclusive', 'regulatory-aware', 'intermediate', 'miniec-v3'];
for (const selection of selections) {
  const strategy = dashboard.runs[selection]?.strategy ?? selection;
  if (!supported.includes(strategy)) throw new Error(`Unsupported rebuild selection ${selection}.`);
}
const referenceTiles = new Map();
async function readReference(start, end) {
  const tile = dashboard.reference.find(chunk => chunk.start <= start && end <= chunk.end);
  if (!tile) throw new Error(`Missing hg38 interval ${start}–${end}.`);
  if (!referenceTiles.has(tile.file)) referenceTiles.set(tile.file, readFile(new URL(tile.file, data), 'utf8'));
  return (await referenceTiles.get(tile.file)).slice(start - tile.start, end - tile.start);
}
let regionalReference;
async function readRegionalReference(start, end) {
  const {region} = dashboard.sources;
  if (start < region.start || end > region.end || end <= start) throw new Error(`Missing hg38 interval ${start}–${end}.`);
  regionalReference ??= readFile(new URL(dashboard.runs.native.reference.file, data)).then(compressed => {
    const sequence = gunzipSync(compressed).toString('ascii');
    if (sequence.length !== region.end - region.start) throw new Error('The regional hg38 reference is incomplete.');
    return sequence;
  });
  return (await regionalReference).slice(start - region.start, end - region.start);
}

const scratch = await mkdtemp(join(tmpdir(), 'parts-genome-downloads-'));
const maxBuffer = 64 * 1024 * 1024;
const archive = (directory, files) =>
  execFileSync('zip', ['-q', '-9', '-X', '-', ...files], {cwd: directory, maxBuffer});

try {
  const matrix = new URL('index.html', site);
  let html = await readFile(matrix, 'utf8');
  const generate = {};
  const combined = new Map();
  for (const [name, run] of Object.entries(dashboard.runs)) {
    let files;
    if (selections.has(name) || selections.has(run.strategy)) {
      if (run.strategy === 'native') {
        files = await exportNativeRun(run, dashboard.sources, run.genes.map(gene => dashboard.genes[gene]),
          readRegionalReference);
      } else if (run.strategy === 'inclusive') {
        const ids = new Set([hap1Source.id]);
        const config = dashboard.inclusiveAtac;
        const sources = {...dashboard.sources, atac: inclusiveAtacProvenance(dashboard.sources.atac, ids, config)};
        const loadGene = gene => inclusiveWithAtac(dashboard.genes[gene], ids, config);
        files = await exportRun(name, run, sources, {}, loadGene, readRegionalReference);
      } else {
        files = await exportRun(name, run, dashboard.sources, {}, gene => dashboard.genes[gene], readReference, {synthetic});
      }
      const dir = join(scratch, name);
      await mkdir(dir);
      for (const [path, content] of Object.entries(files)) await writeFile(join(dir, path), content);
      generate[name] = archive(dir, Object.keys(files));
      const bp = run.bp.toLocaleString('en-GB') + ' bp';
      const control = new RegExp(`(data-design="${name}"[^>]+, )[\\d,]+ bp(">)[\\d,]+ bp`);
      if (!control.test(html)) throw new Error(`Missing ${name} design control.`);
      html = html.replace(control, (_, prefix, separator) => prefix + bp + separator + bp);
    } else {
      const stock = fileURLToPath(new URL(`${name}.zip`, downloads));
      const names = execFileSync('unzip', ['-Z1', stock], {encoding: 'utf8'}).trim().split('\n');
      files = Object.fromEntries(names.map(path => [path, execFileSync('unzip', ['-p', stock, path], {maxBuffer})]));
    }
    for (const [path, content] of Object.entries(files)) combined.set(`${name}/${path}`, content);
  }
  const dir = join(scratch, 'combined');
  for (const [path, content] of combined) {
    const target = join(dir, path);
    await mkdir(dirname(target), {recursive: true});
    await writeFile(target, content);
  }
  generate.all = archive(dir, [...combined.keys()]);
  for (const [name, buffer] of Object.entries(generate)) {
    await writeFile(new URL(`${name}.zip`, downloads), buffer);
  }
  await writeFile(matrix, html);
} finally {
  await rm(scratch, {recursive: true, force: true});
}
