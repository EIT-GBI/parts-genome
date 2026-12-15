import {createServer} from 'node:http';
import {readFile} from 'node:fs/promises';
import {extname} from 'node:path';

const root = new URL('../', import.meta.url);
const port = Number(process.argv[2] ?? 8058);
const mount = process.argv[3] ?? '/';

const contentTypes = {
  '.html': 'text/html; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.mjs': 'text/javascript; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.txt': 'text/plain; charset=utf-8',
  '.csv': 'text/csv; charset=utf-8',
  '.zip': 'application/zip',
};

createServer(async (request, response) => {
  try {
    const pathname = decodeURIComponent(new URL(request.url, 'http://localhost').pathname);
    if (!pathname.startsWith(mount)) throw new Error('Outside the site.');
    const path = pathname.slice(mount.length) || 'index.html';
    const segments = path.split('/');
    if (path !== 'index.html' && (!['assets', 'data', 'downloads'].includes(segments[0]) ||
        segments.some(segment => !segment || segment.startsWith('.') || segment.includes('\\')))) {
      throw new Error('Unknown asset.');
    }
    const data = await readFile(new URL(segments.map(encodeURIComponent).join('/'), root));
    response.writeHead(200, {'Content-Type': contentTypes[extname(path)] || 'application/octet-stream'});
    response.end(request.method === 'HEAD' ? undefined : data);
  } catch {
    response.writeHead(404);
    response.end('Page or asset unavailable.');
  }
}).listen(port, '127.0.0.1', () => {
  console.log(`Parts Genome is available at http://127.0.0.1:${port}${mount}`);
});
