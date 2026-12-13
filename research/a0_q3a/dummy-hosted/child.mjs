import { writeFileSync } from 'node:fs';
import { sha256 } from './approval.mjs';

const observation = Buffer.from(JSON.stringify({ synthetic: true, pid: process.pid, access: false }));
process.once('message', release => {
  if (release?.observation !== sha256(observation)) process.exit(2);
  writeFileSync(process.argv[2], String(process.pid), { flag: 'wx' });
  process.disconnect();
});
process.send({ pid: process.pid, observation: observation.toString('hex') });
