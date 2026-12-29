"""Download the published data that Table 3 compares with, into data/published/:

* Gladilin et al. (2025), Behavior Research Methods 57:132, doi:10.3758/s13428-025-02651-0:
  Participant_1.json ... Participant_4.json;
* Witt (1999), as used by Melgosa, Huertas & Berns (2008), JOSA A 25:1828, doi:10.1364/JOSAA.25.001828:
  witt.json.

Both come from the public repository of Gladilin et al., https://github.com/iitpvisionlab/StrictSubstitutionColorimetry.
They are not included in this package because that repository states no licence. The content of each
file is checked against that of the copy used for the paper (SHA-256 of the parsed JSON, data/published_sources.json).
"""
import hashlib
import json
import os
import sys
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
DEST = os.path.join(HERE, "data", "published")


def main():
    sources = json.load(open(os.path.join(HERE, "data", "published_sources.json")))
    os.makedirs(DEST, exist_ok=True)
    changed = []
    for name, src in sources.items():
        with urllib.request.urlopen(src["url"], timeout=60) as r:
            data = r.read()
        with open(os.path.join(DEST, name), "wb") as f:
            f.write(data)
        canonical = json.dumps(json.loads(data), sort_keys=True, separators=(",", ":")).encode()
        same = hashlib.sha256(canonical).hexdigest() == src["content_sha256"]   # content, not formatting
        print(f"{name}: {len(data)} bytes, " + ("same as the copy used for the paper" if same else "DIFFERENT from the copy used for the paper"))
        if not same:
            changed.append(name)
    if changed:
        print("The repository has changed since the paper was written; Table 3 may differ.")
    return 1 if changed else 0


if __name__ == "__main__":
    sys.exit(main())
