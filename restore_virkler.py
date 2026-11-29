"""Rebuild the published 48-specimen working matrix from the credited upstream R object."""
import argparse
from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
import pandas as pd
import rdata

UPSTREAM = "https://raw.githubusercontent.com/SimoneHermann/hierRegSDE/2f83658a4346c487a343814cccbecb3042fe6001/data/Virkler.rda"
DIGEST = "43f8c07e0dc6b5b0df236f9a15d3198846fe21e746908391deb5d1057af8712e"
ROOT = Path(__file__).resolve().parent
if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, help="Local copy of the pinned R object")
    p.add_argument("--out", type=Path, default=ROOT/"input/Virkler48.csv")
    arg = p.parse_args()
    raw = arg.source.read_bytes() if arg.source else urlopen(UPSTREAM,timeout=45).read()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Upstream object differs from the pinned input")
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as temp:
        cand = Path(temp)/"Virkler.rda"
        cand.write_bytes(raw)
        frame = rdata.read_rda(cand)["Virkler"]
    assert frame.shape == (164,69)
    assert list(frame.columns) == ["CrackLength"] + [f"CycleCount{k}" for k in range(1,69)]
    frame.columns = ["crack_mm"] + [f"V{k:02d}_cycles" for k in range(1,69)]
    roles = pd.read_csv(ROOT/"specimen_split.csv")
    names = roles.loc[roles.group=="development","specimen"].tolist()
    assert len(names)==len(set(names))==48
    arg.out.parent.mkdir(parents=True,exist_ok=True)
    frame[["crack_mm"]+[x+"_cycles" for x in names]].to_csv(arg.out,index=False)
    print("Restored 164 crack lengths and 48 complete specimens:",arg.out)

