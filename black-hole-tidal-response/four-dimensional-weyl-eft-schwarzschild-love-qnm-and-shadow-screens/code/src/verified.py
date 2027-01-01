"""Static inputs for the response study. Reject optimized Python before any checks."""
if not __debug__:
    raise RuntimeError("Python optimization disables certificate checks")
from hashlib import sha256
from pathlib import Path
import json

PINS = {
    'operators.json': '39c29b8206bb4981668ffabcc1506bca3b8e23d5eb6f3ca60ac61745fdfb05ea',
    'kerr.json': '8af0a78f9979218cd42f01c394d896d2642bad76e940389ad1322f1ac2d8bb5b',
}

def checked(name, data=None):
    if data is None:
        data = Path(name).read_bytes()
    if sha256(data).hexdigest() != PINS[name]:
        raise ValueError(f"unrecognized input: {name}")
    return json.loads(data)
