import assert from 'node:assert/strict';
import { fork } from 'node:child_process';
import { generateKeyPairSync, sign } from 'node:crypto';
import { once } from 'node:events';
import { closeSync, existsSync, fsyncSync, mkdtempSync, openSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { test } from 'node:test';
import { fileURLToPath } from 'node:url';
import { checkApproval, encodeApproval, schema, sha256 } from './approval.mjs';

const childScript = fileURLToPath(new URL('./child.mjs', import.meta.url));
const reviewer = generateKeyPairSync('ed25519');
const wrongReviewer = generateKeyPairSync('ed25519');
const publicKey = reviewer.publicKey.export({ format: 'der', type: 'spki' }).subarray(-32).toString('hex');

function signed(record, key) {
  const bytes = encodeApproval(record);
  const signature = sign(null, bytes, key).toString('hex');
  return Buffer.from('{"record":' + bytes.toString('ascii') + ',"signature":"' + signature + '"}');
}

async function fixture(work) {
  const directory = mkdtempSync(join(tmpdir(), 'q3a-approval-'));
  const spy = join(directory, 'download-spy');
  const journal = join(directory, 'accepted');
  const child = fork(childScript, [spy], { stdio: ['ignore', 'ignore', 'inherit', 'ipc'], execArgv: [] });
  const exit = once(child, 'exit');
  try {
    const [ready] = await once(child, 'message');
    assert.equal(ready.pid, child.pid);
    const expected = {
      schema, attempt: '1'.repeat(64), boot: 'd820b845-40cc-431e-b583-6a3426597cbe',
      challenge: '2'.repeat(64), job: 'offline_fixture', observation: sha256(Buffer.from(ready.observation, 'hex')),
      plan: '3'.repeat(64), repository: 'example/q3a', request: '4'.repeat(64), run: '100', run_attempt: '1',
    };
    const release = envelope => {
      const accepted = checkApproval(envelope, expected, publicKey);
      const fd = openSync(journal, 'wx');
      try {
        writeFileSync(fd, accepted);
        fsyncSync(fd);
      } finally {
        closeSync(fd);
      }
      child.send({ observation: expected.observation });
    };
    await work({ expected, release, exit, spy, journal, pid: child.pid });
  } finally {
    if (child.exitCode === null && child.signalCode === null) child.kill();
    await exit;
    rmSync(directory, { recursive: true, force: true });
  }
}

test('valid signature journals acceptance and releases the same child once', { timeout: 8000 }, () =>
  fixture(async ({ expected, release, exit, spy, journal, pid }) => {
    const approval = signed(expected, reviewer.privateKey);
    assert.equal(existsSync(spy), false);
    release(approval);
    assert.deepEqual(readFileSync(journal), approval);
    assert.throws(() => release(approval), { code: 'EEXIST' });
    assert.equal((await exit)[0], 0);
    assert.equal(readFileSync(spy, 'utf8'), String(pid));
  }));

test('valid signature for a changed observation leaves the download spy untouched', { timeout: 8000 }, () =>
  fixture(({ expected, release, spy, journal }) => {
    const changed = { ...expected, observation: 'f'.repeat(64) };
    assert.throws(() => release(signed(changed, reviewer.privateKey)), /does not bind/);
    assert.equal(existsSync(journal), false);
    assert.equal(existsSync(spy), false);
  }));

test('wrong signing key leaves the download spy untouched', { timeout: 8000 }, () =>
  fixture(({ expected, release, spy, journal }) => {
    assert.throws(() => release(signed(expected, wrongReviewer.privateKey)), /invalid approval signature/);
    assert.equal(existsSync(journal), false);
    assert.equal(existsSync(spy), false);
  }));
