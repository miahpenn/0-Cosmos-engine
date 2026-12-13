"""Read one explicitly selected, quiescent local directory. No engine imports."""
import hashlib
import json
import os
from pathlib import Path
import stat
from types import MappingProxyType

COMPLETION = 'completion_manifest.json'
RECORDS = ('trajectory', 'q3_cache', 'q3_drift')
MEMBERS = frozenset(
    ['r.npy', 'sig.npy', 'run_record.json', 'tick_row_sha256.txt', 'SHA256SUMS']
    + [f'chunks/{name}.manifest.json' for name in RECORDS]
    + [f'chunks/{name}.chunk{i:04d}.bin' for name in RECORDS for i in range(64)]
)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def valid_hash(s):
    return type(s) is str and len(s) == 64 and all(c in '0123456789abcdef' for c in s)


def unique(items):
    result = {}
    for key, value in items:
        require(key not in result, 'duplicate JSON field')
        result[key] = value
    return result


def parse(raw):
    require(type(raw) is bytes, 'immutable evidence required')
    return json.loads(raw.decode('utf-8'), object_pairs_hook=unique,
                      parse_constant=lambda _: require(False, 'nonfinite JSON'))


def stamp(info, directory=False):
    require(not (getattr(info, 'st_file_attributes', 0) & 0x400), 'reparse point')
    if directory:
        require(stat.S_ISDIR(info.st_mode), 'expected directory')
    else:
        require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, 'expected single regular file')
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)


def inventory(root):
    result = {}
    for directory in (root, root / 'chunks'):
        result[directory] = stamp(directory.lstat(), True)
        for child in directory.iterdir():
            if directory == root and child.name == 'chunks':
                continue
            name = child.relative_to(root).as_posix()
            require(name in MEMBERS or name == COMPLETION, 'unexpected file or marker')
            require(name not in result, 'duplicate member')
            result[name] = stamp(child.lstat())
    require(set(result) == MEMBERS | {COMPLETION, root, root / 'chunks'}, 'missing member')
    return result


def read_one(path, expected):
    require(stamp(path.lstat()) == expected, 'changed file')
    with path.open('rb') as stream:
        # Windows path and handle ctime can differ. Compare ctime only
        # within each interface. dev, inode, size and mtime must agree.
        opened = stamp(os.fstat(stream.fileno()))
        require(opened[:4] == expected[:4], 'changed open file')
        raw = stream.read()
        require(stamp(os.fstat(stream.fileno())) == opened, 'changed while reading')
    require(len(raw) == expected[2], 'short read')
    return raw


def read_bundle(directory, onset, completion_sha256):
    """Pin comes from independent receipt selection. Never infer it from the folder."""
    require(type(onset) is int and onset in (80, 90), 'onset')
    require(valid_hash(completion_sha256), 'completion pin')
    root = Path(directory).absolute()
    before = inventory(root)
    raw = read_one(root / COMPLETION, before[COMPLETION])
    require(digest(raw) == completion_sha256, 'wrong completion')
    cm = parse(raw)
    require(cm['schema'] == 'a0-completion-manifest/1' and cm['kind'] == 'capture'
            and cm.get('inert', False) is False and type(cm['onset']) in (int, float)
            and cm['onset'] == onset, 'completion identity')
    entries = cm['files']
    require(type(entries) is list and len(entries) == len(MEMBERS), 'manifest count')
    seen = set()
    for entry in entries:
        name = entry['path']
        require(type(name) is str and name in MEMBERS and name not in seen, 'duplicate or invalid path')
        seen.add(name)
        require(type(entry['bytes']) is int and entry['bytes'] == before[name][2]
                and valid_hash(entry['sha256']), 'member metadata')
    require(seen == MEMBERS, 'incomplete inventory')
    pairs = []
    for entry in entries:
        name = entry['path']
        data = read_one(root / name, before[name])
        require(digest(data) == entry['sha256'], 'member digest')
        pairs.append((name, data))
    require(inventory(root) == before, 'directory changed')
    return MappingProxyType(dict(pairs)), raw

def joined_inputs(directory, onset, completion_sha256):
    """Bridge to joined.candidate's exact dict interface without copying payloads."""
    view, completion = read_bundle(directory, onset, completion_sha256)
    return dict(view), completion
