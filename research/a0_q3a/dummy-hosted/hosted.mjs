import assert from 'node:assert/strict';
import { fork } from 'node:child_process';
import { randomBytes } from 'node:crypto';
import { once } from 'node:events';
import { closeSync, fsyncSync, mkdirSync, openSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { setTimeout as delay } from 'node:timers/promises';
import { fileURLToPath } from 'node:url';
import { checkApproval, encodeApproval, schema, sha256 } from './approval.mjs';

const repo = 'miahpenn/0-Cosmos-engine';
const ref = 'refs/heads/review/q3a-signed-dummy-20261213';
const job = 'dummy';
const env = process.env;
assert.equal(env.GITHUB_REPOSITORY.toLowerCase(), repo.toLowerCase(), 'repository');
assert.equal(env.GITHUB_REF, ref, 'branch');
assert.equal(env.GITHUB_JOB, job, 'job');
assert.equal(env.GITHUB_RUN_ATTEMPT, '1', 'no retries');
assert.match(env.GITHUB_SHA, /^[a-f0-9]{40}$/);
assert.ok(env.GITHUB_TOKEN, 'issue posting token unavailable');
const here = new URL('.', import.meta.url);
const config = JSON.parse(readFileSync(new URL('mailbox.json', here)));
assert.match(config.key, /^[a-f0-9]{64}$/);
assert.ok(Number.isSafeInteger(config.issue) && config.issue > 0, 'mailbox issue');
const issue = 'https://api.github.com/repos/' + repo + '/issues/' + config.issue + '/comments';
const marker = 'Q3A_DUMMY_APPROVAL_V1\n';
const bootId = () => readFileSync('/proc/sys/kernel/random/boot_id', 'utf8').trim();
const boot = bootId();
const nonce = () => randomBytes(32).toString('hex');
const challenge = nonce();
const fixture = readFileSync(new URL('dummy.json', here));
const request = Buffer.from(JSON.stringify({ synthetic: true, path: 'dummy.json', sha256: sha256(fixture) }));
const binding = {
  schema, attempt: nonce(), boot, challenge, job, repository: repo, request: sha256(request),
  run: env.GITHUB_RUN_ID, run_attempt: env.GITHUB_RUN_ATTEMPT,
};
const plan = {
  synthetic: true, boot, challenge, binding, issue: config.issue, key: config.key, commit: env.GITHUB_SHA,
  dummyBytes: fixture.length, dummySha: sha256(fixture),
  verifier: sha256(readFileSync(new URL('approval.mjs', here))),
};
const planBytes = Buffer.from(JSON.stringify(plan));
const directory = join(env.RUNNER_TEMP, 'q3a-dummy-' + binding.attempt);
mkdirSync(directory, { mode: 0o700 });
const writeExclusive = (filename, raw) => {
  const fd = openSync(join(directory, filename), 'wx', 0o600);
  try {
    writeFileSync(fd, raw);
    fsyncSync(fd);
  } finally {
    closeSync(fd);
  }
  const dirFd = openSync(directory, 'r');
  try { fsyncSync(dirFd); } finally { closeSync(dirFd); }
};
writeExclusive('plan.json', planBytes);
const headers = {
  authorization: 'Bearer ' + env.GITHUB_TOKEN, accept: 'application/vnd.github+json',
  'x-github-api-version': '2022-11-28',
};
async function fetchIssue(url, method, body) {
  const response = await fetch(url, {
    method, headers: { ...headers, 'content-type': 'application/json' },
    body: body && JSON.stringify(body), redirect: 'error', signal: AbortSignal.timeout(10000),
  });
  if (!response.ok) throw Error('issue ' + method + ' HTTP ' + response.status);
  if (method === 'GET' && /rel="next"/.test(response.headers.get('link') ?? '')) throw Error('mailbox page overflow');
  return response.json();
}
const child = fork(fileURLToPath(new URL('hosted-child.mjs', here)),
  [join(directory, 'plan.json'), join(directory, 'accepted.json')], {
    env: { PATH: env.PATH }, execArgv: [], stdio: ['ignore', 'inherit', 'inherit', 'ipc'],
  });
const messages = [];
child.on('message', message => messages.push(message));
const exit = once(child, 'exit');
try {
  const [hello] = await Promise.race([once(child, 'message'), exit.then(() => { throw Error('child ended before observation'); })]);
  const observation = Buffer.from(hello.observation, 'hex');
  const actual = JSON.parse(observation);
  assert.equal(actual.schema, 'q3a-dummy-observation/1');
  assert.equal(actual.access, false);
  assert.equal(actual.synthetic, true);
  assert.equal(actual.boot, boot);
  assert.equal(actual.pid, child.pid);
  assert.equal(actual.challenge, challenge);
  assert.equal(actual.plan, sha256(planBytes));
  const expected = { ...binding, observation: sha256(observation), plan: sha256(planBytes) };
  const canonical = encodeApproval(expected).toString('ascii');
  const started = new Date(Date.now() - 2000).toISOString();
  const posted = await fetchIssue(issue, 'POST', {
    body: 'Q3A_DUMMY_OBSERVATION_V1\n' + canonical + '\n' + observation.toString('ascii'),
  });
  console.log(JSON.stringify({ state: 'OBSERVED', issue_comment: posted.id, pid: child.pid, observation: expected.observation }));
  const seen = new Set();
  const deadline = Date.now() + 240000;
  let accepted;
  while (!accepted && Date.now() < deadline) {
    if (child.exitCode !== null || child.signalCode !== null || bootId() !== boot || messages.length !== 1) {
      throw Error('same-child wait failed');
    }
    const entries = await fetchIssue(issue + '?per_page=100&since=' + encodeURIComponent(started), 'GET');
    assert.ok(Array.isArray(entries), 'issue comment page');
    for (const entry of entries) {
      if (seen.has(entry.id) || typeof entry.body !== 'string' || !entry.body.startsWith(marker)) continue;
      seen.add(entry.id);
      try {
        accepted = checkApproval(Buffer.from(entry.body.slice(marker.length)), expected, plan.key);
      } catch {
        continue;
      }
      if (Date.now() >= deadline) throw Error('approval deadline');
      writeExclusive('accepted.json', accepted);
      console.log(JSON.stringify({ state: 'ACCEPTED', issue_comment: entry.id, acceptance: sha256(accepted), pid: child.pid }));
      break;
    }
    if (!accepted) await delay(2500);
  }
  assert.ok(accepted, 'approval expired');
  assert.equal(messages.length, 1, 'download before release');
  assert.equal(bootId(), boot, 'boot at release');
  child.send({ release: expected.observation });
  const [code] = await exit;
  assert.equal(code, 0);
  assert.equal(messages.length, 3, 'unexpected child message count');
  assert.deepEqual(messages[1], { first_request: true, pid: child.pid, observation: expected.observation });
  assert.deepEqual(messages[2], { done: true, pid: child.pid, bytes: fixture.length, dummy_sha256: sha256(fixture) });
  const receipt = { state: 'PASS_DUMMY_ONLY', release_count: 1, pid: child.pid, ...messages[2],
    observation: expected.observation, plan: expected.plan, acceptance: sha256(accepted), capture_access: false };
  writeExclusive('receipt.json', Buffer.from(JSON.stringify(receipt)));
  console.log(JSON.stringify(receipt));
} finally {
  if (child.exitCode === null && child.signalCode === null) child.kill();
}
