import { createHash, createPublicKey, verify } from 'node:crypto';

export const schema = 'q3a-signed-approval/1';
const digest = /^[0-9a-f]{64}$/;
const decimal = /^[1-9][0-9]{0,19}$/;
const bootId = /^[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}$/;
const repository = /^[A-Za-z0-9_.-]+\/[A-Za-z0-9_.-]+$/;
const job = /^[A-Za-z0-9_-]{1,100}$/;
const spkiPrefix = '302a300506032b6570032100';

export function sha256(bytes) {
  return createHash('sha256').update(bytes).digest('hex');
}

function requireValue(condition, message) {
  if (!condition) throw new Error(message);
}

export function encodeApproval(record) {
  const fields = {
    attempt: digest,
    boot: bootId,
    challenge: digest,
    job: job,
    observation: digest,
    plan: digest,
    repository: repository,
    request: digest,
    run: decimal,
    run_attempt: decimal,
  };
  requireValue(record && Object.keys(record).length === Object.keys(fields).length + 1
    && record.schema === schema, 'approval fields');
  for (const [name, pattern] of Object.entries(fields)) {
    requireValue(typeof record[name] === 'string' && pattern.test(record[name])
      && !/\s/.test(record[name]), 'invalid ' + name);
  }
  const ordered = Object.fromEntries(Object.keys(record).sort().map(key => [key, record[key]]));
  return Buffer.from(JSON.stringify(ordered), 'ascii');
}

export function checkApproval(envelopeBytes, expected, pinnedKey) {
  const expectedBytes = encodeApproval(expected);
  requireValue(Buffer.isBuffer(envelopeBytes) && envelopeBytes.length > 0
    && envelopeBytes.length <= 4096, 'approval envelope size');
  requireValue(typeof pinnedKey === 'string' && digest.test(pinnedKey)
    && pinnedKey.length === 64, 'invalid pinned key');
  const envelope = JSON.parse(envelopeBytes.toString('utf8'));
  requireValue(envelope && Object.keys(envelope).length === 2
    && typeof envelope.signature === 'string' && envelope.signature.length === 128
    && /^[0-9a-f]+$/.test(envelope.signature), 'approval envelope fields');
  const recordBytes = encodeApproval(envelope.record);
  const canonicalEnvelope = Buffer.from('{"record":' + recordBytes.toString('ascii')
    + ',"signature":"' + envelope.signature + '"}', 'ascii');
  requireValue(canonicalEnvelope.equals(envelopeBytes), 'noncanonical approval envelope');
  requireValue(recordBytes.equals(expectedBytes), 'approval does not bind this observation');
  const key = createPublicKey({
    key: Buffer.from(spkiPrefix + pinnedKey, 'hex'),
    format: 'der',
    type: 'spki',
  });
  requireValue(verify(null, recordBytes, key, Buffer.from(envelope.signature, 'hex')),
    'invalid approval signature');
  return canonicalEnvelope;
}
