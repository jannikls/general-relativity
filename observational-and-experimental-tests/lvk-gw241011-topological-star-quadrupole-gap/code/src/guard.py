"""Byte-level checks for reference inputs and regenerated results."""
from pathlib import Path
import hashlib
import sys

pins = {
    'evidence/arb-first.log': 'd5e25a27aa8c70ef51fb4f57a052ecfb21693b7a3605bc8865343f09fb5fbb33',
    'evidence/arb-original.log': 'd5e25a27aa8c70ef51fb4f57a052ecfb21693b7a3605bc8865343f09fb5fbb33',
    'evidence/arb-second.log': 'd5e25a27aa8c70ef51fb4f57a052ecfb21693b7a3605bc8865343f09fb5fbb33',
    'evidence/catalog.log': '6d6b28c5d8a07ed7abce59a5fdd5c0efe9ced5fad5221f23f85612f6b260d833',
    'evidence/common.tsv': '03efca9a583f6e11cdaef3bbd8973f7e90a5a74ddb62baa8500aa5c5277b5b57',
    'evidence/design.log': '1d899fcaf63932f91a1d0f537b681757f055ce066f0eb88beac32a5b27718e51',
    'evidence/diagnostic.svg': 'f43671098f495a516bbbb7494bed3f9e0c194765a4886d791675510bdcac9694',
    'evidence/events.tsv': 'ccf55f3817b4a41832172bb4db73ae45ef44d0feb154f4b6194dad7278973d99',
    'evidence/exact.log': '2dc103e047b0cdef9499472bd35f87e12d2ce1b6b09e4962bc7a398966518df4',
    'evidence/fisher.log': '43e62c91a590a2cc47b705d6040c47e1de4f5a74b4a9969f96977a2792cc48ea',
    'evidence/fisher.tsv': '9e3625b19da01aa8c45df0c53a2ae1e8b7a88d1b7493c35a7a5b2ab2e9634df4',
    'evidence/highspin.log': '992ad047700f954e8ad90e4b99faebcca4f860b17199f47442112dc678b2d837',
    'evidence/hist.tsv': '8350b5ea522f4b583ce6395f3790ef91a03a4dcf52777c2f1229db627065169a',
    'evidence/input-faults.log': 'e26ea0dd3bdba1957e1ae20e97c6dfef643a65a31909f9cd22d11136ddafaf26',
    'evidence/inputs.txt': 'a8271a0f063394fb28ac21e1f800585714a211944d45163544d837a671e33ba1',
    'evidence/lean-isolated.log': 'dc39bb686638d87743d6a1b221e3778cd28bb37eef4cae1b6c764d1d7ccfd53f',
    'evidence/lean.log': '11101cd196d0d8c2b301a43eab7777e7b03487a2102f7ad51a620f36e66ba171',
    'evidence/math_ref.log': 'e70f99c874d475cae3ce450c879496914c1acd2129f99b1f65893f09fca51b97',
    'evidence/negative.log': 'c319fa9050c6bc69038e909523e40a99116234dfa6573861ebdf72595e3eef28',
    'evidence/population.tsv': 'b1792bf23f7aef9cbcd5f5f39e5e167d30752553d158f3227bc913a1e295d344',
    'evidence/posterior.log': '29dfc510336fb3be3b488b31bf250d19981e76a2b0e61b7a588dfb5bbaa63af5',
    'evidence/rational_fisher.tsv': '0efc0f0f55b4a49f4a6faefc56ce1113573880b64e2b028b7d83c297de43bef3',
    'evidence/second_run.log': '105d79ec64bc04d185b8258cf957b751049d142bf97b0c93bd5fa01a039a3365',
    'evidence/slice.tsv': '6b6ffb9c8e3d8893c7e5f7a349e1ab2bcc4e615dccd30ea1986cd225736215b7',
    'evidence/sources.log': '2f3245febfb2930c4f2fbc5a16a683976353becdd2b80300cb717165d19b6a80',
    'evidence/sources.tsv': '644bc5285a612aeacf0dc7ba7ab10277412ef11d5af8cb84e46dbee0eff7e7ca',
    'evidence/verification.log': '0a880066121c8d78bf1ec8fe54c03f676a8e88bcd2231f9ff828d456eb73491a',
    'src/Gap.lean': 'f5781d55c1101ac7a32e4e3f72c12db5a8fd9dcb478a10238fc1b2e6069422d4',
    'src/analyze.sh': '890ec0f7344ecd79a5028830c055250a4ee294522750d912d59160b10a87db46',
    'src/arb.sh': '1abff951bf6ef341158a2408c0fb69c4b4629eb5b43f9961a7932ee8227d22c3',
    'src/balls.py': 'f668b689deb577b747b302dce38e486f16e91572d5cd9654b2c49057e7c9bfc6',
    'src/catalog.py': 'a631539831a33cc9a5e1e72fa359c2931186d5a7a6553a61ac85552276ddb7cf',
    'src/check.py': '1599f5097893e2793a34ff3b73ef087c232fc1e2a38ed9eb9ccc8fbef9efa31b',
    'src/controls.py': 'b57a0c3d094d69e6184dee5c01962c48d579f47e7ae84520705f602f00568468',
    'src/design.py': '35aa10a5a4728aa459f3f1b85c9a250316ec058b50a894aed28f78c1b8eb7ea4',
    'src/exact.py': 'c78c77afae3b16e96d8ed691b4daa3b209798fb1b06b3fffe37b2fe5bd7e7777',
    'src/figure.py': '4e92acb9c862f574a4a505d0af2ee3db06964249799be635bf67c684c7e77283',
    'src/fisher.py': 'da8ebaa7f410e4d8802060310d803c020ecfb2776ad5ec796a25608e3f89512e',
    'src/highspin.py': 'd20a94d771b9c64e399bd2f6dc57a8f7493ce04b27046ae2ef23382b2fcba9fc',
    'src/lean.sh': '9a1da6f18931f4df1c11f538cf0e20c40c7a17e713c1385f9f978d4f2f353ae2',
    'src/math_ref.py': '4729855627ae0cf1d5c64d5f7ec1cb7c4b80af8eafa171d19090793824079346',
    'src/mutants.txt': 'cfe0655d842494211d78a72fd3d6de51e55ab1afa6697250233fa97adb35493a',
    'src/posterior.py': 'c8ec80db6fffb8b9eedee1829a9da759a66d27c864caa9535896eee039690267',
    'src/sources.py': '41a843f3d8784c84567ca7ffbab375485100a13c37fd24ca52735ea42199ae59',
    'replay.sh': 'c364e6063f10f2d8c786b77f070df75b42a79a114702a6a5c22ba9ab7f828d65',
    'requirements.txt': 'b953f03332170f485e1534c68e78ccf26db430ba863acacea75cfd5568ac78d9',
}

def match(path, key):
    p = Path(path)
    if p.is_symlink() or not p.is_file():
        raise ValueError(f"Missing or linked file: {p}")
    with p.open('rb') as fd:
        if hashlib.file_digest(fd, 'sha256').hexdigest() != pins[key]:
            raise ValueError(f"Digest mismatch: {p}")

def reference():
    for key in pins:
        match(key, key)

def verify(root, mode):
    names = "exact.log fisher.log fisher.tsv rational_fisher.tsv"
    if mode == "data":
        names += " sources.tsv events.tsv population.tsv hist.tsv common.tsv slice.tsv"
        names += " catalog.log highspin.log diagnostic.svg"
    elif mode != "science":
        raise ValueError(mode)
    for name in names.split():
        match(Path(root) / name, 'evidence/' + name)

if __name__ == '__main__':
    reference()
    if sys.argv[1] != 'reference':
        verify('.', sys.argv[1])
