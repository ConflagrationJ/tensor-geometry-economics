"""Check preprint files, archives and code against the released manifests.

Use Python 3.10+ from any directory. No dependencies or network access.
The signature of each timestamp is a separate check documented in RECORDS.md.
"""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
MANIFESTS = {
    'SHA256SUMS.txt': '8437bc0a6bb7ed57ea872182da243e31afc5c830e1aa12dfb7f794a879ae50a4',
    'SHA256SUMS-r2.txt': '856419a5d9e302c034fda3a43a215e907df6e895359dad464cadcf6fc90c1e7d',
}


def require(condition, filename):
    if not condition:
        raise SystemExit(f'File check failed for {filename}')


def parse_manifest(content):
    for row in content.decode('utf-8').splitlines():
        fingerprint, name = row.split('  ', 1)
        require(len(fingerprint) == 64 and (ROOT / name).resolve().is_relative_to(ROOT), name)
        yield name, fingerprint


def check_replication(archive):
    unpacked = ROOT / 'replication' / archive.stem.replace('-replication-', '-')
    with ZipFile(archive) as package:
        require(package.testzip() is None, archive)
        members = set(package.namelist())
        require(len(members) == len(package.namelist()), archive)
        entries = dict(parse_manifest(package.read('SHA256SUMS.txt')))
        require(set(entries) | {'SHA256SUMS.txt'} == members, archive)
        for name in members:
            target = (unpacked / name).resolve()
            require(target.is_relative_to(unpacked.resolve()), name)
            raw = package.read(name)
            if name in entries:
                require(sha256(raw).hexdigest() == entries[name], name)
            require(target.is_file() and target.read_bytes() == raw, target)
    return len(members)


def check_papers(archive):
    with ZipFile(archive) as package:
        require(package.testzip() is None, archive)
        entries = dict(parse_manifest(package.read('SHA256SUMS.txt')))
        require(set(entries) | {'SHA256SUMS.txt'} == set(package.namelist()), archive)
        require(len([k for k in entries if k.startswith('papers/')]) == 5, archive)
        require(len([k for k in entries if k.startswith('materials/')]) == 2, archive)
        for name, fingerprint in entries.items():
            data = package.read(name)
            require(sha256(data).hexdigest() == fingerprint, name)
            require((ROOT / name).read_bytes() == data, name)


def main():
    packages = set()
    for filename, pinned in MANIFESTS.items():
        data = (ROOT / filename).read_bytes()
        require(sha256(data).hexdigest() == pinned, filename)
        tag = 'v1' if filename == 'SHA256SUMS.txt' else 'r2'
        with ZipFile(ROOT / f'timestamp-{tag}.zip') as ts:
            require(ts.testzip() is None and ts.read(filename) == data, filename)
        entries = dict(parse_manifest(data))
        require(len(entries) == 24, filename)
        for name, expected in entries.items():
            file = ROOT / name
            require(file.is_file() and sha256(file.read_bytes()).hexdigest() == expected, name)
            if '-replication-' in name:
                packages.add(file)
            elif name.startswith('preprints-'):
                check_papers(file)
        print(f'{filename} OK ({len(entries)} files)')
    matched = sum(check_replication(z) for z in sorted(packages))
    print(f'{len(packages)} replication archives match {matched} unpacked files.')


if __name__ == '__main__':
    main()

