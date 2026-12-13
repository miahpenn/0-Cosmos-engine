import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { generateKeyPairSync, sign } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';

const source = file => readFileSync(new URL(file, import.meta.url), 'utf8');
const base = source('approval.mjs');
const verifier = cli => base + '\n' + source(cli);
const preGo = verifier('check-pre-go-cli.mjs');
const observation = verifier('check-approval-cli.mjs');
const enrolled = generateKeyPairSync('ed25519');
const foreign = generateKeyPairSync('ed25519');
const rawPublic = pair => pair.publicKey.export({ type: 'spki', format: 'der' }).subarray(-32).toString('hex');
const key = rawPublic(enrolled);
const shared = {
  repository: 'example/q3a', run: '21', run_attempt: '1', job: 'q3a_live',
  boot: '12345678-abcd-4321-809a-0123456789ab', plan: '1'.repeat(64),
};
const pre = {
  ...shared, schema: 'q3a-signed-pre-go/1', ref: 'refs/heads/review/q3a',
  commit: '2'.repeat(40), workflow: '.github/workflows/q3a-live.yml', job_id: '89', finch_key: key,
};
const obs = {
  ...shared, schema: 'q3a-signed-approval/1', attempt: '3'.repeat(64), request: '4'.repeat(64),
  challenge: '5'.repeat(64), observation: '6'.repeat(64),
};
function envelope(fields, pair) {
  const record = Object.fromEntries(Object.entries(fields).sort(([a], [b]) => a < b ? -1 : 1));
  return JSON.stringify({ record, signature: sign(null, Buffer.from(JSON.stringify(record)), pair.privateKey).toString('hex') });
}
function accepts(script, signed, expected, publicKey = key) {
  const input = script + '\nverifyInput(' + JSON.stringify({ envelope: signed, expected, key: publicKey }) + ');';
  const run = spawnSync(process.execPath, ['--input-type=module', '-'], { input, encoding: 'utf8', timeout: 5000 });
  if (run.error) throw run.error;
  assert.ok(Number.isInteger(run.status));
  return run.status === 0;
}
test('both signed records verify only in their own verifier', () => {
  const a = envelope(pre, enrolled);
  const b = envelope(obs, enrolled);
  assert.ok(accepts(preGo, a, pre));
  assert.ok(accepts(observation, b, obs));
  assert.equal(accepts(observation, a, obs), false);
  assert.equal(accepts(preGo, b, pre), false);
  assert.equal(accepts(observation, a, pre), false);
  assert.equal(accepts(preGo, b, obs), false);
});
test('pre-go rejects foreign key, changed plan, replayed job, and noncanonical encoding', () => {
  const a = envelope(pre, enrolled);
  assert.equal(accepts(preGo, envelope(pre, foreign), pre), false);
  assert.equal(accepts(preGo, envelope(pre, foreign), pre, rawPublic(foreign)), false);
  assert.equal(accepts(preGo, a, { ...pre, plan: '7'.repeat(64) }), false);
  assert.equal(accepts(preGo, a, { ...pre, job_id: '90' }), false);
  assert.equal(accepts(preGo, a + '\n', pre), false);
});
