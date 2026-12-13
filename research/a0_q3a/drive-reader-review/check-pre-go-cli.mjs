// Appended to the checked approval.mjs source by signed_supervisor.Verifier.
function verifyInput({ envelope, expected, key }) {
  const fields = {
    boot: bootId,
    commit: /^[0-9a-f]{40}$/,
    finch_key: digest,
    job,
    job_id: decimal,
    plan: digest,
    ref: /^refs\/heads\/[A-Za-z0-9_.\/-]+$/,
    repository,
    run: decimal,
    run_attempt: decimal,
    schema: /^q3a-signed-pre-go\/1$/,
    workflow: /^\.github\/workflows\/[A-Za-z0-9_.-]+\.ya?ml$/,
  };
  const names = Object.keys(fields);
  requireValue(expected && Object.keys(expected).length === names.length
    && names.every(name => typeof expected[name] === 'string'
      && fields[name].test(expected[name]) && !/\s/.test(expected[name])), 'pre-go fields');
  requireValue(key === expected.finch_key, 'pre-go enrollment');
  requireValue(typeof envelope === 'string' && envelope.length > 0
    && envelope.length <= 4096, 'pre-go envelope size');
  const { signature } = JSON.parse(envelope);
  requireValue(typeof signature === 'string' && signature.length === 128
    && /^[0-9a-f]+$/.test(signature), 'pre-go signature encoding');
  const record = Object.fromEntries(names.sort().map(name => [name, expected[name]]));
  requireValue(envelope === JSON.stringify({ record, signature }), 'pre-go record binding');
  const publicKey = createPublicKey({
    key: Buffer.from(spkiPrefix + key, 'hex'), format: 'der', type: 'spki',
  });
  requireValue(verify(null, Buffer.from(JSON.stringify(record), 'ascii'), publicKey,
    Buffer.from(signature, 'hex')), 'invalid pre-go signature');
}
