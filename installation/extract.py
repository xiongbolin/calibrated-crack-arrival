"""Recover the numeric N and c1 columns of Appendix F from the university's scan."""
from pathlib import Path
import argparse, hashlib, re
import numpy as np
import pandas as pd
import pymupdf
URL = "https://carleton.scholaris.ca/server/api/core/bitstreams/6842e58b-90dc-40b2-a6e1-5f94dc1acc97/content"
DIGEST = "6d76aebad4113371ffe1b5afd24b87ab284b36110687c30ff58af87ecf668762"
BASE = Path(__file__).resolve().parent
RIVETS = ["A2","B3","B1","B3","B2","A1"]
# Independent transcription of the printed c1 columns, read in descending cycle order.
COLUMN_DIGESTS = [['5c9b55fd3901cb72d205db5117dd1e0b91a20012c4c35b7384441861b8276fe9', '46d0ce796ec29d80618216ff797a2edb4340694d9fb345f7d78f938c6054bf0e'], ['5d3bf8e0ce424f9810d77ece2f9dde14483698406eb1c67ef5d1b3f95d9d4df8', '8b00184ebd86c9e20989c2291aebf45579e7eb456e657974c2e56f34c3d6c104'], ['24aa18d15acba45fbe38e483c978d1a32091e3bf884cc5d985ba63c82a9879a7', '4825660025e81ac5dd30f39252f8452d17855da29ab611cc28ebfe49520966a0'], ['1eeccd1706bc68d4a341c34aa47cbba8ed5dd9aa55e6731cc5237622e0b5a99a', '4e54cdef6f58c0fc1c9071ed96742621726b35daae228ae1a387bdea97247418'], ['a4fe5a9891c4078d312e119990dbc6c1b6c4654859500245a70332d47a15e3ef', '6ed8715f830f8b4f8bed8981b37e4004ba6dbb4f4ea38d5887797d719946af5b'], ['18e52db93e4442f0fe755a9919c79ef0da375687a41ecdcd836d7d4c6ad3f5e2', '0e77ccce0a9a9c8181ff4bb90472fff665b702a5394a0190fc829103d129a56f']]
TIME_DIGESTS = [['eb49029a320395b1834234b17861d16ce34b9ec4fae91b4d8017e74909921ab2', '1affbaddf8fab2bda382d2f2e389a74d727c5683701d74f7ca8302cffb21de1f'], ['c93112331434c67446d4d5ec70740fb07cd7f1affb2f2eafe1b6b1b435a520e9', 'c93112331434c67446d4d5ec70740fb07cd7f1affb2f2eafe1b6b1b435a520e9'], ['bd04cae800fb0cf36b0b2c7058b23ea624fc698e040426f778e74c6048231a8c', '71cce583ae27ac66437f999cd3be9b385d82f2073def24f17cede667d22c098b'], ['8540717269a85611d14d53c1636ded073f30530c93cae64ff454cda06eb90115', '553cda0500bab60847e9902765c7a8643e549fa56276b7baf7a3c9a83ab6e031'], ['9a673b6f8cdacc24a017d66e0b658c134e7d494e91991504081f29fb7ab842e0', '93202f8a53ffa2afd6409d2b1c92aef180a66701e9a40e7b2c68fd38d664fdc1'], ['25628c66fa30eebc32e09b8ba2b026e9b29bfa2f9a339472f19b8d9fa940fc14', '3b73c7e734dc3115b57cd6a1f3de9d4f3699acd47bd423d7808ec4e189bbf73b']]
def extract(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=DIGEST: raise ValueError("Unexpected source PDF")
    rows=[]
    with pymupdf.open(pdf) as doc:
        for j in range(6):
            page=doc[198+j]; words=page.get_text('words')
            top=next(v[1] for v in words if v[4]=='Table')
            for side,(xmin,xmax,xlength) in enumerate([(125,205,235),(330,370,443 if j<2 else 398)]):
                times=[v for v in words if v[1]>top and xmin<v[0]<xmax and re.fullmatch(r'\d{5,6}',v[4])]
                timelength=[]
                for v in times:
                    z=[float(b[4]) for b in words if abs(b[1]-v[1])<3 and abs(b[0]-xlength)<6 and re.fullmatch(r'\d+\.\d+',b[4])]
                    assert len(z)==1,(j,v,z)
                    timelength.append((int(v[4]),z[0]))
                timelength.sort(reverse=True)
                digest=hashlib.sha256(','.join('%.3f'%a for _,a in timelength).encode()).hexdigest()
                assert digest==COLUMN_DIGESTS[j][side], (j+1,side)
                assert hashlib.sha256(" ".join(str(n) for n,_ in timelength).encode()).hexdigest()==TIME_DIGESTS[j][side],(j+1,side)
                for n,a in timelength:
                    rows.append(dict(specimen=f"CSK{2+j//3}.0-T1-SEM-0{j%3+1}",force_lbf=2000 if j<3 else 3000,
                                     hole=RIVETS[j],side=["left","right"][side],cycles=n,c1_mm=a,table=f"F.{j+1}",page=199+j))
    a=pd.DataFrame(rows).sort_values(['specimen','side','cycles'])
    assert not a.duplicated(['specimen','side','cycles']).any()
    assert a.groupby(['specimen','side']).c1_mm.apply(lambda y:(y.diff().dropna()>0).all()).all()
    return a
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("pdf",type=Path);ap.add_argument("--out",default=BASE/"observations.csv",type=Path)
    ap.add_argument("--download",action="store_true");args=ap.parse_args()
    if args.download and not args.pdf.exists():
        import requests
        response=requests.get(URL,timeout=90);response.raise_for_status();args.pdf.write_bytes(response.content)
    d=extract(args.pdf);d.to_csv(args.out,index=False);print(len(d),'reconstructed observations')

