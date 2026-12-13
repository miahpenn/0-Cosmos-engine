function verifyInput({ envelope, expected, key }) {
  if (typeof envelope !== 'string') throw Error('missing approval envelope');
  checkApproval(Buffer.from(envelope, 'utf8'), expected, key);
}
