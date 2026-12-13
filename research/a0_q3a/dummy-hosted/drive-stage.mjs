import { createHash } from 'node:crypto';
import { mkdir, mkdtemp, open, realpath, rm } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { sha256 } from './approval.mjs';

const completionName = 'completion_manifest.json';
const digests = /^[0-9a-f]{64}$/;
const records = ['trajectory', 'q3_cache', 'q3_drift'];
const members = new Set([
  'r.npy', 'sig.npy', 'run_record.json', 'tick_row_sha256.txt', 'SHA256SUMS',
  ...records.flatMap(name => [
    'chunks/' + name + '.manifest.json',
    ...Array.from({ length: 64 }, (_, i) => 'chunks/' + name + '.chunk' + String(i).padStart(4, '0') + '.bin'),
  ]),
]);

function requireValue(condition, message) {
  if (!condition) throw new Error(message);
}

function isDigest(value) {
  return typeof value === 'string' && value.length === 64 && digests.test(value);
}

function driveId(value) {
  return typeof value === 'string' && value.length <= 128 && /^[A-Za-z0-9_-]+$/.test(value)
    && value.trim() === value;
}

function validateLocators(bundle, onset, completionSha) {
  requireValue((onset === 80 || onset === 90) && bundle?.onset === onset, 'bundle onset');
  requireValue(isDigest(completionSha) && bundle.completion_sha256 === completionSha, 'completion pin');
  requireValue(Array.isArray(bundle.files) && bundle.files.length === members.size + 1, 'locator inventory');
  const byPath = new Map();
  const ids = new Set();
  for (const file of bundle.files) {
    requireValue((file.path === completionName || members.has(file.path)) && !byPath.has(file.path),
      'unexpected or repeated locator path');
    requireValue(driveId(file.drive_id) && !ids.has(file.drive_id), 'invalid or repeated Drive ID');
    requireValue(Number.isSafeInteger(file.size_bytes) && file.size_bytes > 0, 'invalid locator size');
    byPath.set(file.path, file);
    ids.add(file.drive_id);
  }
  const total = [...byPath.values()].reduce((sum, file) => sum + file.size_bytes, 0);
  requireValue(Number.isSafeInteger(total) && total === bundle.total_bytes, 'incorrect locator total');
  return byPath;
}

export function readDriveLocators(raw, mapSha, completionPins) {
  requireValue(Buffer.isBuffer(raw) && raw.length > 0 && raw.length <= (1 << 20)
    && isDigest(mapSha) && sha256(raw) === mapSha, 'locator map digest or size');
  const map = JSON.parse(raw.toString('utf8'));
  requireValue(map?.schema === 'q3a-drive-locators/1' && Array.isArray(map.bundles)
    && map.bundles.length === 2 && map.bundles[0]?.onset === 80 && map.bundles[1]?.onset === 90,
  'locator map identity');
  for (const bundle of map.bundles) validateLocators(bundle, bundle.onset, completionPins[bundle.onset]);
  return map.bundles;
}

function validateManifest(manifest, byPath, onset) {
  requireValue(manifest?.schema === 'a0-completion-manifest/1' && manifest.kind === 'capture'
    && manifest.onset === onset && (manifest.inert ?? false) === false, 'completion identity');
  const entries = manifest.files;
  requireValue(Array.isArray(entries) && entries.length === members.size, 'completion inventory');
  const seen = new Set();
  for (const entry of entries) {
    requireValue(members.has(entry.path) && !seen.has(entry.path), 'unexpected or repeated completion path');
    requireValue(isDigest(entry.sha256) && entry.bytes === byPath.get(entry.path).size_bytes, 'member metadata');
    seen.add(entry.path);
  }
  return entries;
}

async function checkedChunks(response, count, pin, write) {
  requireValue(response?.status === 200 && response.body, 'download response');
  const mediaType = (response.headers.get('content-type') ?? '').split(';', 1)[0].trim().toLowerCase();
  requireValue(mediaType !== 'text/html' && mediaType !== 'application/xhtml+xml', 'Drive returned HTML');
  const claimed = response.headers.get('content-length');
  const encoding = response.headers.get('content-encoding');
  if (claimed !== null && (encoding === null || encoding.toLowerCase() === 'identity')) {
    requireValue(/^[0-9]+$/.test(claimed) && Number(claimed) === count, 'download content length');
  }
  const digest = createHash('sha256');
  let size = 0;
  for await (const chunk of response.body) {
    size += chunk.byteLength;
    requireValue(size <= count, 'download exceeds pinned size');
    digest.update(chunk);
    await write(chunk);
  }
  requireValue(size === count && digest.digest('hex') === pin, 'download digest or size');
}

export async function fetchPublicDriveFile(id, request = fetch) {
  requireValue(driveId(id), 'Drive ID');
  const url = new URL('https://drive.usercontent.google.com/download');
  url.searchParams.set('id', id);
  url.searchParams.set('export', 'download');
  return request(url, { redirect: 'error', signal: AbortSignal.timeout(20000) });
}

export async function stageDriveBundle({ bundle, onset, completionSha, parent, getFile = fetchPublicDriveFile }) {
  const byPath = validateLocators(bundle, onset, completionSha);
  const completionFile = byPath.get(completionName);
  const parts = [];
  requireValue(completionFile.size_bytes <= (1 << 20), 'completion size');
  await checkedChunks(await getFile(completionFile.drive_id), completionFile.size_bytes, completionSha,
    chunk => parts.push(Buffer.from(chunk)));
  const raw = Buffer.concat(parts);
  const entries = validateManifest(JSON.parse(raw.toString('utf8')), byPath, onset);
  const canonicalParent = await realpath(parent);
  const staging = await mkdtemp(join(canonicalParent, 'q3a-drive-'));
  try {
    await mkdir(join(staging, 'chunks'), { mode: 0o700 });
    for (const entry of entries) {
      const handle = await open(join(staging, entry.path), 'wx', 0o600);
      try {
        await checkedChunks(await getFile(byPath.get(entry.path).drive_id), entry.bytes, entry.sha256, async chunk => {
          let offset = 0;
          while (offset < chunk.byteLength) {
            const { bytesWritten } = await handle.write(chunk, offset, chunk.byteLength - offset);
            requireValue(bytesWritten > 0, 'staging write made no progress');
            offset += bytesWritten;
          }
        });
        await handle.sync();
      } finally {
        await handle.close();
      }
    }
    const manifest = await open(join(staging, completionName), 'wx', 0o600);
    try {
      await manifest.writeFile(raw);
      await manifest.sync();
    } finally {
      await manifest.close();
    }
    return staging;
  } catch (error) {
    requireValue(dirname(await realpath(staging)) === canonicalParent, 'staging cleanup target moved');
    await rm(staging, { recursive: true, force: true });
    throw error;
  }
}
