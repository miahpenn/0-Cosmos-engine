import assert from 'node:assert/strict';
import { mkdtemp, readFile, readdir, realpath, rm } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { test } from 'node:test';
import { sha256 } from './approval.mjs';
import { fetchPublicDriveFile, stageDriveBundle } from './drive-stage.mjs';

const completionName = 'completion_manifest.json';
const fixturePaths = [
  'r.npy', 'sig.npy', 'run_record.json', 'tick_row_sha256.txt', 'SHA256SUMS',
  ...['q3_cache', 'q3_drift', 'trajectory'].flatMap(name => [
    'chunks/' + name + '.manifest.json',
    ...Array.from({ length: 64 }, (_, i) => 'chunks/' + name + '.chunk' + String(i).padStart(4, '0') + '.bin'),
  ]),
];

async function fixture(work, alterManifest = () => {}) {
  const base = await realpath(tmpdir());
  const parent = await mkdtemp(join(base, 'q3a-drive-test-'));
  const files = new Map(fixturePaths.map((path, i) => ['inert-' + i, Buffer.from('synthetic ' + path)]));
  const entries = fixturePaths.map((path, i) => {
    const raw = files.get('inert-' + i);
    return { path, bytes: raw.length, sha256: sha256(raw) };
  });
  alterManifest(entries);
  const completion = Buffer.from(JSON.stringify({
    schema: 'a0-completion-manifest/1', kind: 'capture', onset: 80, files: entries,
  }));
  files.set('inert-completion', completion);
  const locators = [...fixturePaths, completionName].map((path, i) => {
    const drive_id = i === fixturePaths.length ? 'inert-completion' : 'inert-' + i;
    return { path, drive_id, size_bytes: files.get(drive_id).length };
  });
  const expected = {
    onset: 80, parent, completionSha: sha256(completion),
    bundle: { onset: 80, completion_sha256: sha256(completion), files: locators,
      total_bytes: locators.reduce((sum, f) => sum + f.size_bytes, 0) },
  };
  const requests = [];
  const getFile = async id => {
    requests.push(id);
    return new Response(files.get(id));
  };
  try {
    await work({ expected, getFile, requests, files, completion });
  } finally {
    assert.equal(dirname(await realpath(parent)), base);
    await rm(parent, { recursive: true, force: true });
  }
}

test('stages the 200 inert members only after verifying the completion', () =>
  fixture(async ({ expected, getFile, requests, files, completion }) => {
    const source = await stageDriveBundle({ ...expected, getFile });
    assert.equal(requests.length, 201);
    assert.equal(requests[0], 'inert-completion');
    assert.equal(new Set(requests).size, 201);
    assert.deepEqual(await readFile(join(source, completionName)), completion);
    assert.deepEqual(await readFile(join(source, 'r.npy')), files.get('inert-0'));
    assert.equal((await readdir(join(source, 'chunks'))).length, 195);
  }));

test('rejects incorrect completion bytes before requesting any member', () =>
  fixture(async ({ expected, getFile, requests, files }) => {
    const bytes = files.get('inert-completion');
    bytes[0] ^= 1;
    await assert.rejects(stageDriveBundle({ ...expected, getFile }), /digest or size/);
    assert.deepEqual(requests, ['inert-completion']);
    assert.deepEqual(await readdir(expected.parent), []);
  }));

test('rejects a pinned manifest with inconsistent member sizes before any member request', () =>
  fixture(async ({ expected, getFile, requests }) => {
    await assert.rejects(stageDriveBundle({ ...expected, getFile }), /member metadata/);
    assert.deepEqual(requests, ['inert-completion']);
  }, entries => { entries[0].bytes++; }));

test('rejects a corrupted member and removes its incomplete stage', () =>
  fixture(async ({ expected, getFile, requests, files }) => {
    files.get('inert-0')[0] ^= 1;
    await assert.rejects(stageDriveBundle({ ...expected, getFile }), /digest or size/);
    assert.deepEqual(requests, ['inert-completion', 'inert-0']);
    assert.deepEqual(await readdir(expected.parent), []);
  }));

test('rejects HTML and oversized bodies', () =>
  fixture(async ({ expected, getFile }) => {
    const html = new Response('<html>Drive confirmation</html>', { headers: { 'content-type': 'text/html' } });
    await assert.rejects(stageDriveBundle({ ...expected, getFile: async () => html }), /returned HTML/);
    const oversized = async id => id === 'inert-completion' ? getFile(id) : new Response(Buffer.alloc(1000));
    await assert.rejects(stageDriveBundle({ ...expected, getFile: oversized }), /exceeds pinned size/);
    assert.deepEqual(await readdir(expected.parent), []);
  }));

test('public Drive request is limited to a file ID and refuses redirects', async () => {
  await fetchPublicDriveFile('inert-fixture', async (url, options) => {
    assert.equal(url.href, 'https://drive.usercontent.google.com/download?id=inert-fixture&export=download');
    assert.equal(options.redirect, 'error');
    assert.equal(options.headers, undefined);
    return new Response('inert');
  });
  await assert.rejects(fetchPublicDriveFile('../inert'), /Drive ID/);
});
