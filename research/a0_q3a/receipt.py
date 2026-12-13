"""Independent pins for the two approved fresh completions. No directory search."""
import oracle
from oracle import require, checked, decode, digest

ORIGINAL='6b1519dc058cf6e8df784150544a4929eb4b68199e63895d8be81793d593cfce'
INDEX='badfa9c6c8d0666fbb19caff1a2c02229525ffca9abf473cd7a46a4a8f82dd83'
GIT='295cbd3b0ec352b891277f2690f8ae8e0b59410c'
RUNTIME='3002469ff68df6c09b57133eed98e0e12021cd801d1dd01a276d61ab71f34901'
FRESH = {
    90: 'ceb1222d21e23f9cd39f4f66c12f3f481515bda2beb860f0cfb7405f1a224392',
    80: 'a11264d98d06cdf5928756099e218697300f3933dabe99ba998c2c40f7e6d287',
}


def load(original, index, onset):
    require(type(onset) is int and onset in FRESH, 'ruler')
    require(type(original) is bytes and type(index) is bytes, 'receipt bytes')
    checked(original, ORIGINAL)
    table = decode(checked(index, INDEX))
    require(table['receipt_sha256']==ORIGINAL, 'receipt origin')
    block = original.split(b'## onset'+str(onset).encode()+b'\n',1)[1].split(b'\n## ',1)[0]
    entry = table[str(onset)]
    require(entry['onset']==onset and entry['git']==GIT and entry['pin_sha256']==RUNTIME
            and entry['verifier_sha256']==oracle.CODE['readback_verify'], 'external pins')
    for token in (GIT,RUNTIME,entry['verifier_sha256'],oracle.CONTRACT):
        require(token.encode() in original.split(b'## onset90')[0], 'receipt header')
    require(type(entry['exit']) is int and entry['exit']==0 and
            b'- Exit status: 0\n' in block, 'exit')
    stdout = entry['stdout'].encode('ascii')
    require(b'\n```\n'+stdout+b'```\n' in block and
            b'- Completion sha256: '+FRESH[onset].encode()+b'\n' in block, 'original stdout')
    expected = dict(command='verify-bundle', completion_sha256=FRESH[onset],
                    contract_sha256=oracle.CONTRACT, files=200, findings=[],
                    records={k:'READBACK VERIFIED' for k in oracle.START},
                    result='BUNDLE VERIFIED')
    require(decode(stdout)==expected,'verifier result')
    whole = entry['whole_sha256']
    require(set(whole)==set(oracle.START),'record inventory')
    for k,v in whole.items():
        require(oracle.validsha(v) and (k+' '+v).encode() in block, 'record pin')
    trusted = dict(onset=onset, completion=FRESH[onset], stdout_sha256=digest(stdout),
                   verifier=entry['verifier_sha256'], contract=oracle.CONTRACT,
                   runtime_pin=RUNTIME, exit=entry['exit'], git=GIT,
                   original_sha256=ORIGINAL, index_sha256=INDEX, whole_sha256=whole)
    return trusted, stdout
