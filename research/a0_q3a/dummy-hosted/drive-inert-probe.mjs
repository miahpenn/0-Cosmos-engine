import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { fetchPublicDriveFile } from './drive-stage.mjs';

// Inert, public bytes only. This probe accepts no arguments or alternate file IDs.
assert.equal(process.argv.length, 2);
const fixtureId = '1-2_6hdgr6cQ05ljW13gumAbOs6kf2hOR';
const expected = '14ea10970cf0c1dfb2f52af710ed5251dca3df51d1b7d5a885062aad9b528621';
const response = await fetchPublicDriveFile(fixtureId);
assert.equal(response.status, 200);
assert.ok(response.body);
assert.doesNotMatch(response.headers.get('content-type') ?? '', /html/i);
const digest = createHash('sha256');
let length = 0;
for await (const chunk of response.body) {
  length += chunk.byteLength;
  assert.ok(length <= 50, 'unexpected response size');
  digest.update(chunk);
}
assert.equal(length, 50);
assert.equal(digest.digest('hex'), expected);
console.log(JSON.stringify({ result: 'PASS_DRIVE_INERT_ONLY', bytes: length, sha256: expected, capture_access: false }));
