import { readFileSync } from 'node:fs';
import { checkApproval } from './approval.mjs';

try {
  const input = readFileSync(0);
  if (input.length > 16384) throw Error('verifier input too large');
  const { envelope, expected, key } = JSON.parse(input);
  if (typeof envelope !== 'string') throw Error('missing approval envelope');
  checkApproval(Buffer.from(envelope, 'utf8'), expected, key);
} catch (error) {
  console.error(error.message);
  process.exitCode = 1;
}
