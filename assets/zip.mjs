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

// Keep existing compressed entries intact when adding the large Native region to a bundle.
export function readZipEntries(bytes) {
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const decoder = new TextDecoder();
  const entries = [];
  let offset = 0;
  while (offset + 30 <= view.byteLength && view.getUint32(offset, true) === 0x04034b50) {
    const flags = view.getUint16(offset + 6, true);
    const method = view.getUint16(offset + 8, true);
    const size = view.getUint32(offset + 18, true);
    const nameLength = view.getUint16(offset + 26, true);
    const nameStart = offset + 30;
    const dataStart = nameStart + nameLength + view.getUint16(offset + 28, true);
    const next = dataStart + size;
    if ((flags & ~0x800) || ![0, 8].includes(method) || !nameLength || next > bytes.length) {
      throw new Error('The Native ZIP contains an unsupported entry.');
    }
    const name = decoder.decode(bytes.subarray(nameStart, nameStart + nameLength));
    entries.push([name, {data: bytes.subarray(dataStart, next), method,
      crc: view.getUint32(offset + 14, true), originalSize: view.getUint32(offset + 22, true)}]);
    offset = next;
  }
  if (!entries.length || offset + 4 > bytes.length || view.getUint32(offset, true) !== 0x02014b50) {
    throw new Error('The Native ZIP is incomplete.');
  }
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
