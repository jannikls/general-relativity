"""Exact certificate check and canonical comparison for fresh numerical runs."""
import hashlib
import json
from pathlib import Path
import sys

SEALED = {
    "cert/allm.json": "132a061f51adfe4e9c7892a5dccef90abec23a13251cacd83cb2e9f6374be779",
    "cert/analytic.json": "a135f2b75f57584518569c0e983b58da96094489279c57a08677ba7ca0760fd8",
    "cert/arb256.json": "123ba877f8cd8f8c35fd3fecde5835a65e4107eabecd3bbaf4df2cca48baa037",
    "cert/arb512.json": "a8c4a110911284915a1ae1d75afe120c1b6cc5a23328e308198646203a88685c",
    "cert/axioms.log": "ae459eaad1f7d3650865ff05d63bcd9becf17286660adbbc07c14147084e6255",
    "cert/beam.json": "028f176e22ab9be6a59b0f1e245821115ef54659a4d80670755ce4506a527c75",
    "cert/carter.json": "968cea5e44e68a310d800c8fb1e510f10befb8b9cf476fd1cee33f96b34ddf7b",
    "cert/check.json": "4f01c436f91f20a62a4e39cb007f9f595322c4c12bb62a2bd7c92dd348204f93",
    "cert/crossings.svg": "7f2b09a01dcf89b93eb19729977f971e196a2e4795596834296cd43640f2a2c7",
    "cert/errors.log": "5551dd1e3ffdaefeaec0c076869f14059d01168b196ac0eea83085c8ab83896e",
    "cert/final99.json": "219ac9c4b92e0aadbbfe6f8e9175bb9f48404b0bc4a1e853ac03d7943bd7d906",
    "cert/grid.json": "b2e4935a0875c0c5872f43e8594c9a26091aa279e48ff11dfd719b6038f4ef58",
    "cert/lean.json": "7a64cc87a6e23e2eb9ac4b91b388a30a19dc32b6de762d77f513e51d47ac0c62",
    "cert/modes.csv": "76d2e1cc2b4e1fd5a75bb041c8d26c914eedea197430add6306a34c7ee2726dd",
    "cert/outgoing.json": "4e9ebe910a77e906e86d6055b21403bb19c40d0f4ec742af179a0e26d0c3cf6c",
    "cert/poles256.json": "270bca011d64989f09ae79db85b1c4b29911d2b3d7b7cfeed1207b597ab12b16",
    "cert/poles512.json": "1c9a5a4eeab94340f84a4b874e096d39461de3acf374ce1b15375d24873bd511",
    "cert/rays.json": "a61c3a354ac12ba03bbc4daa51badc6e2664127883fc6b4a39511b968a15ff55",
    "cert/repeat.json": "4d7aec95f5ff022284ed27c54296f47850aafd1e8a00088186fc3c8e68bff3ae",
    "cert/sharp.json": "90a328e47b4e1ac72759e463e1b7564202522dff851da7a4a464e03fb779926e",
    "cert/stress.json": "8700f83487ff018600b9193de56b8b4f92f381cb5c25c483e3a50d636f7b901d",
    "cert/summary.json": "9188cce7d224b5b80ce3084b86b4ac9a2234c4ae9319812cbfba474601c5e686",
    "cert/tight.json": "c8094dd79478cb668ca59c804b6bbff1f58725c081be1671111186053d70747a",
    "cert/tighter.json": "7423476e578237fa22ff6b6c78a1917236ca00b4865e996529144e1bae9261b1",
    "cert/verify99.json": "f8ceaa6efb7185167e6b1f6cc00267aab0be30cd73308af21d418661fe1907ef",
}
# Only for scratch replay. Strip host-dependent memory and optional
# non-catalog odd amplitudes in old mode runs. Never strip outgoing response.
REPLAY = {
    "allm.json": "02688d891503af4146bd334de4e727a5aaaa288d4e6566ddc4390980ac0b8f2e",
    "analytic.json": "9891fd925972b8143ba5554586070bb9bf152b07c7d89b9ba207187ed1e277b3",
    "carter.json": "4a812ba0f83e1f4e8e78df5d432cc24b310696c5f65297ae1a2cd9eb644b3e03",
    "check.json": "3f6fa5046e0b928c74bdb63c12fbe7e2a4a5a6e27445942f4943b385ac410aa2",
    "final99.json": "54cbc7a24d6184fbb6751ca6a86f393dfe3b4c5b40a1a735e31b5b4a56c60541",
    "grid.json": "8ff0fba623b0afee7e407eaad8538b84aab70cafca7b2bd7d645c0a06de61ed2",
    "repeat.json": "086a9359d13f8f5bf89901dbbebab48f085c2dd739be73fe3389ca61e2f8a3d4",
    "sharp.json": "d882f055e5acac6ec3ecda4430ab52f82f97f6d1bd4098574a69236510cc030e",
    "stress.json": "2982b9485a9fc63fd0826d798d22f1d60c8feef6e76e5a6cff20beb87a3d9eb6",
    "tight.json": "24a6e65ceb59916c08fed1788c1c65e19db9e83e5d8990dfb3765d9d56046609",
    "tighter.json": "c2fee23520f7040b9b7406c1bb71ebeb3c17926b713133f6cc74e770d52d76f9",
    "verify99.json": "e23c6dbefa201b95dd3e49b0442a6e06f88c988c4a83c22445da021d353dbaeb"
}
PRODUCTS = {'summary.json', 'modes.csv', 'crossings.svg'}


def require(ok, label):
    if not ok:
        raise ValueError(f'Verification rejected {label}')


def digest(data):
    return hashlib.sha256(data).hexdigest()


def unique(items):
    result = dict(items)
    require(len(items) == len(result), 'duplicate JSON key')
    return result


def normalized(data, name):
    obj = json.loads(data, object_pairs_hook=unique)
    for row in obj if isinstance(obj, list) else [obj]:
        if 'rss_KiB' in row:
            rss = row.pop('rss_KiB')
            require(type(rss) is int and 0 < rss <= 990000, name)
        for wave in row.get('modes', []):
            wave.pop('odd_response', None)
    return digest(json.dumps(obj, sort_keys=True, allow_nan=False).encode())


def read_regular(path):
    require(path.is_file() and not path.is_symlink(), path)
    return path.read_bytes()


def sealed(root):
    require(root.is_dir() and not root.is_symlink(), root)
    seen = set()
    for path in root.iterdir():
        key = 'cert/' + path.name
        require(key in SEALED and digest(read_regular(path)) == SEALED[key], key)
        seen.add(key)
    require(seen == set(SEALED), 'certificate inventory')
    print('Exact certificate check passed')

def replay(root, complete=False, grid_only=False):
    for key, pin in SEALED.items():
        if not key.startswith('cert/'):
            continue
        name = key[5:]
        if grid_only and name != 'grid.json' and name not in PRODUCTS:
            continue
        path = root / name
        if not complete and name in PRODUCTS and not path.is_symlink() and not path.exists():
            continue
        data = read_regular(path)
        if digest(data) != pin:
            require(name in REPLAY and normalized(data, name) == REPLAY[name], name)
    extra = {p.name for p in root.iterdir() if p.suffix in {'.csv', '.json', '.svg', '.log'}
             and 'cert/' + p.name not in SEALED}
    require(not extra, sorted(extra))


if __name__ == '__main__':
    require(len(sys.argv) == 3 and sys.argv[1] in ('sealed', 'replay'), 'arguments')
    root = Path(sys.argv[2])
    if sys.argv[1] == 'sealed':
        sealed(root)
    else:
        replay(root, complete=True)
        print('Canonical replay comparison passed')
