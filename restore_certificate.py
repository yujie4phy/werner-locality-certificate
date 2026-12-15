"""Restore the original compressed certificate and check its SHA-256 digest."""
from base64 import b64decode
from hashlib import sha256
from pathlib import Path

EXPECTED = "a6d892fdff2aab82de73c4fc0d515351d76741c542c3ca34ea3ac37d471e41f9"


def main():
    target = Path(__file__).with_name("tetrahedra.json.gz")
    encoded = target.with_suffix(".gz.b64").read_bytes()
    payload = b64decode(b"".join(encoded.split()), validate=True)
    if sha256(payload).hexdigest() != EXPECTED:
        raise SystemExit("The certificate digest does not match.")
    if target.exists():
        if target.read_bytes() != payload:
            raise SystemExit("A different tetrahedra.json.gz already exists.")
    else:
        with target.open("xb") as file:
            file.write(payload)
    print("Verified", target.name, EXPECTED)


if __name__ == "__main__":
    main()
