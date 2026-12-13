import { readFileSync } from 'node:fs';
import { checkApproval, sha256 } from './approval.mjs';

const boot = () => readFileSync('/proc/sys/kernel/random/boot_id', 'utf8').trim();
const [planPath, journalPath] = process.argv.slice(2);
const planBytes = readFileSync(planPath);
const plan = JSON.parse(planBytes);
const observation = Buffer.from(JSON.stringify({
  schema: 'q3a-dummy-observation/1', synthetic: true, boot: boot(),
  pid: process.pid, challenge: plan.challenge, plan: sha256(planBytes), access: false,
}));
process.send({ observation: observation.toString('hex') });
process.once('message', async message => {
  try {
    if (message?.release !== sha256(observation) || boot() !== plan.boot) throw Error('release or boot');
    const expected = { ...plan.binding, plan: sha256(planBytes), observation: sha256(observation) };
    checkApproval(readFileSync(journalPath), expected, plan.key);
    const url = 'https://raw.githubusercontent.com/' + plan.binding.repository + '/'
      + plan.commit + '/research/a0_q3a/dummy-hosted/dummy.json';
    process.send({ first_request: true, pid: process.pid, observation: sha256(observation) });
    const response = await fetch(url, { redirect: 'error', signal: AbortSignal.timeout(10000) });
    if (!response.ok) throw Error('dummy HTTP ' + response.status);
    const bytes = Buffer.from(await response.arrayBuffer());
    if (bytes.length !== plan.dummyBytes || sha256(bytes) !== plan.dummySha) throw Error('dummy integrity');
    process.send({ done: true, pid: process.pid, bytes: bytes.length, dummy_sha256: sha256(bytes) });
    process.disconnect();
  } catch (error) {
    console.error(error.message);
    process.exit(1);
  }
});
