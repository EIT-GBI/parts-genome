import {execFileSync} from 'node:child_process';
import {mkdir, mkdtemp, readFile, rm, writeFile} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {withCoreRunTotals} from '../assets/core-introns.mjs';
import {exportRun} from '../assets/design.mjs';

const site = new URL('../', import.meta.url);
const data = new URL('data/', site);
const downloads = new URL('downloads/', site);
const dashboard = withCoreRunTotals(JSON.parse(await readFile(new URL('dashboard.json', data), 'utf8')));
const referenceTiles = new Map();
async function readReference(start, end) {
  const tile = dashboard.reference.find(chunk => chunk.start <= start && end <= chunk.end);
  if (!tile) throw new Error(`Missing hg38 interval ${start}–${end}.`);
  if (!referenceTiles.has(tile.file)) referenceTiles.set(tile.file, readFile(new URL(tile.file, data), 'utf8'));
  return (await referenceTiles.get(tile.file)).slice(start - tile.start, end - tile.start);
}

const scratch = await mkdtemp(join(tmpdir(), 'parts-genome-core-'));
const archive = (directory, files) =>
  execFileSync('zip', ['-q', '-9', '-X', '-', ...files], {cwd: directory, maxBuffer: 8 * 1024 * 1024});

try {
  const matrix = new URL('index.html', site);
  let html = await readFile(matrix, 'utf8');
  const generate = {};
  const combined = new Map();
  for (const [name, run] of Object.entries(dashboard.runs)) {
    let files;
    if (run.strategy === 'core') {
      files = await exportRun(name, run, dashboard.sources, {}, gene => dashboard.genes[gene], readReference);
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
      files = Object.fromEntries(names.map(path => [path, execFileSync('unzip', ['-p', stock, path])]));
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
