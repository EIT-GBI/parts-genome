const utf8 = new TextEncoder();
const crcTable = Uint32Array.from({length: 256}, (_, byte) => {
  let crc = byte;
  for (let bit = 0; bit < 8; bit++) crc = crc & 1 ? (crc >>> 1) ^ 0xedb88320 : crc >>> 1;
  return crc;
});

function crc32(bytes) {
  let crc = 0xffffffff;
  for (const byte of bytes) crc = crcTable[(crc ^ byte) & 0xff] ^ (crc >>> 8);
  return (crc ^ 0xffffffff) >>> 0;
}

// Keep existing compressed entries intact when adding the baseline Native ZIP to a bundle.
export function readZipEntries(bytes) {
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const decoder = new TextDecoder();
  const incomplete = () => new Error('The Native ZIP is incomplete.');
  // The central directory supplies sizes even when a local header uses a data descriptor.
  let end = bytes.length - 22;
  const earliest = Math.max(0, end - 0xffff);
  while (end >= earliest && (view.getUint32(end, true) !== 0x06054b50 ||
    end + 22 + view.getUint16(end + 20, true) !== bytes.length)) end--;
  if (end < earliest || view.getUint32(end + 4, true)) throw incomplete();
  const count = view.getUint16(end + 10, true);
  const centralStart = view.getUint32(end + 16, true);
  if (!count || view.getUint16(end + 8, true) !== count || centralStart + view.getUint32(end + 12, true) !== end) {
    throw incomplete();
  }
  const entries = new Map();
  let offset = centralStart;
  for (let index = 0; index < count; index++) {
    if (offset + 46 > end || view.getUint32(offset, true) !== 0x02014b50) throw incomplete();
    const flags = view.getUint16(offset + 8, true);
    const method = view.getUint16(offset + 10, true);
    const nameLength = view.getUint16(offset + 28, true);
    const local = view.getUint32(offset + 42, true);
    if ((flags & ~0x80e) || ![0, 8].includes(method) || !nameLength) {
      throw new Error('The Native ZIP contains an unsupported entry.');
    }
    const nameStart = offset + 46;
    const next = nameStart + nameLength + view.getUint16(offset + 30, true) + view.getUint16(offset + 32, true);
    if (next > end || local + 30 > centralStart || view.getUint32(local, true) !== 0x04034b50) throw incomplete();
    const start = local + 30 + view.getUint16(local + 26, true) + view.getUint16(local + 28, true);
    const stop = start + view.getUint32(offset + 20, true);
    const name = decoder.decode(bytes.subarray(nameStart, nameStart + nameLength));
    if (stop > centralStart || entries.has(name)) throw incomplete();
    entries.set(name, {data: bytes.subarray(start, stop), method,
      crc: view.getUint32(offset + 16, true), originalSize: view.getUint32(offset + 24, true)});
    offset = next;
  }
  if (offset !== end) throw incomplete();
  return Object.fromEntries(entries);
}

export function zipFiles(files) {
  const local = [], central = [];
  let localSize = 0, centralSize = 0;
  for (const [path, content] of Object.entries(files)) {
    const name = utf8.encode(path);
    const data = typeof content === 'string' ? utf8.encode(content) : content.data;
    const crc = typeof content === 'string' ? crc32(data) : content.crc;
    const header = new Uint8Array(30 + name.length);
    const view = new DataView(header.buffer);
    view.setUint32(0, 0x04034b50, true);
    view.setUint16(4, 20, true);
    view.setUint16(6, 0x800, true);
    view.setUint16(8, typeof content === 'string' ? 0 : content.method, true);
    view.setUint16(12, 0x21, true);
    view.setUint32(14, crc, true);
    view.setUint32(18, data.length, true);
    view.setUint32(22, typeof content === 'string' ? data.length : content.originalSize, true);
    view.setUint16(26, name.length, true);
    header.set(name, 30);

    const entry = new Uint8Array(46 + name.length);
    const directory = new DataView(entry.buffer);
    directory.setUint32(0, 0x02014b50, true);
    directory.setUint16(4, 20, true);
    entry.set(header.subarray(4, 28), 6);
    directory.setUint32(42, localSize, true);
    entry.set(name, 46);

    local.push(header, data);
    central.push(entry);
    localSize += header.length + data.length;
    centralSize += entry.length;
  }
  const end = new Uint8Array(22);
  const view = new DataView(end.buffer);
  view.setUint32(0, 0x06054b50, true);
  view.setUint16(8, central.length, true);
  view.setUint16(10, central.length, true);
  view.setUint32(12, centralSize, true);
  view.setUint32(16, localSize, true);
  return new Blob([...local, ...central, end], {type: 'application/zip'});
}
