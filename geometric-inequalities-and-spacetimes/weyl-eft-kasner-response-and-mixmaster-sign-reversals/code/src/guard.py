"""Verify the public distribution and exact Linux regeneration.
Authenticate SHA256SUMS and this verifier externally before execution."""
import hashlib
from pathlib import Path
MANIFEST = '13cf6f7eadfdb00448d117d4adf06175fe4164dd5b7d3c0f73aaf3d5fa3741c8'
SOURCES = {'src/balls.py': 'e37fedad319e4e83b0f4d31c128ceb5b9d87e02c685c6fe98857e81c4d14b93a', 'src/compare.py': '695591c5f84cd7eb3c30863cf40b0c45afa8a5faf90076249373c09a9ac944dd', 'src/crosshost.py': '2b401e13e782c22027802c6c111558fcc810294c21b6002df42f3729b86d6f3c', 'src/figure.py': '6d02180331b0e3f00c3d68ab4260e3cf34cebf59d143779a52393272c98f5f90', 'src/forces.py': '6dd157fbbbc312ed4eff335c463252bbc7a27317f76315612bcb3ced5a88dd32', 'src/frame.py': '22a5db623e6d7b50ef11faa8363608badb7f3fa9c4d058298699869f6a68c3a2', 'src/integrate.py': '083f0dd27c7f79707b1b051040b13c7f28ec54cd7a6bef561782f7eb4cf566bb', 'src/ix.cpp': '82acef9ff0246ca68bc5c35692293b274f07ed5a2164fdaab464879543d38fbd', 'src/raw_turn.py': 'ac4623e098d3563c4cdfb39eb4f385db3e618e9667fcd24c4644aed3efdbbbf7', 'src/signs.py': '1e7f73c1306eaa8c9e675526e3f89539a10793c5bbf32f37826044b23fa9845a', 'src/symbolic.py': '5c3819f960ac074e31ff314c301d73b44546b63348c05436be8d75e6586acca8', 'src/tensor_identity.py': '4559aab6edc989bb65b0e8f6842085821b11652f0b879efa6c0f66b5c09f2e15', 'src/turn.py': '5bfc76d793d9b8abc891a697801161750dd85e802407ef6c965fbf5ecf43ba48', 'src/turn_balls.py': 'b53513ba3fb63de863a95647f252ca3ad5f97f7906202caa2a0903ad019e8b83', 'src/verify.py': '3532cf657426c758f88721efb3a2d7ddf13600f588717272c10e1cdb5c156887'}
REPLAY = {'events.csv': '82b4bdbbcd4cdabb6387e11d309e9fc8769356de8cb125e667a45ad0aa826ee5',
 'forces.json': 'cadf9527922f453869b37cc4d4ed863e2a529f519542c098f4d56095543cfbca',
 'gr.csv': '2cba4beb3e71ffe63f55917f08c60377f15eb0f67f6224443a648031d2e874b8',
 'ix.so': '15fd8fba6ca3794f1ecc44ae4e0942c2b7e63b459ae41509b9d84e406b0939da',
 'orJ.csv': 'bbb1f0a4b77584084f2b47c277d9bb24e0f6085992bf267c2495afe9183f3165',
 'orQ.csv': 'af950f91026c15e6692eedfef9f9ed0300d28b454d32eb6dff66393318308e02',
 'orX2.csv': '5e743e3c59eed9065994b0e035961116753dfbd062400f3729ce0c5b8c3193a3',
 'orY2.csv': '289853760f1d9802babb086bf6d99c1f81778b64da941f1412c3441c06989fa2',
 'rawJ0.005.csv': '25f6fb5eff838dcd9a7592ecd3df08c4d90fb8d39d11a33482f122434e98ba14',
 'rawJ0.35.csv': 'e4e0b1bae73360a3190e0a4dcd3a50faf47c5a1007db2400b1d2f28b27776674',
 'rawM0.005.csv': '50da22c65a16732eec04f3bf1d6cb9f96d42949466df5506e73e7f370806e45b',
 'rawM0.35.csv': '7a128d1af47386763c713cf5ec8d481113a58b3fb4830714a1e866163fad4500',
 'rawQ0.005.csv': 'b77d0bb5efe245e918d6937fcfd6d700c31b3cb975c895bd1f5f49685eaec5e2',
 'rawQ0.35.csv': '54e76ef547bfeed45dba2a78fb91043a008d97f783ef7fa4de513f8ce7e5aa78',
 'turn.csv': '1a9073a3070e9bb65b17c2e7d77a198572cca3d874998b412a31663ab0f18ec2',
 'turn.svg': '215dc0852e35bfc8fb478fadebdf05ce3904739e28eb469d5b950be19c1637bf',
 'walls.json': 'ca4e6b34ef33744d9ca012ff291910e34bdbeb462dd6779ac96d9d863b7c186b'}


def check(path, digest):
    if (path.is_symlink() or not path.is_file() or
            hashlib.sha256(path.read_bytes()).hexdigest() != digest):
        raise ValueError(f'Integrity digest or type mismatch for {path}')


def files(*names):
    for name in names:
        check(Path(name), REPLAY[name])


def archive():
    check(Path('CONTENTS'), MANIFEST)
    expected = {name: digest for digest,name in
                (row.split(maxsplit=1) for row in Path('CONTENTS').read_text().splitlines())}
    if len(expected) != 85:
        raise ValueError('Integrity: manifest coverage')
    for name,digest in expected.items():
        check(Path(name),digest)
    expected['CONTENTS']=MANIFEST
    expected['src/guard.py']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    check(Path('src/guard.py'),expected['src/guard.py'])
    listing=''.join(f'{expected[n]}  {n}\n' for n in sorted(expected))
    check(Path('SHA256SUMS'), hashlib.sha256(listing.encode()).hexdigest())
    allowed=set(expected)|{'SHA256SUMS'}
    for path in Path('.').rglob('*'):
        if path.is_symlink() or (not path.is_dir() and str(path) not in allowed):
            raise ValueError(f'Integrity: unexpected path {path}')
for _name, _digest in SOURCES.items():
    check(Path(__file__).with_name(Path(_name).name), _digest)
