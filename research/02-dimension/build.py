from reach import ladder,generate,ball_counts
from pathlib import Path
import json,csv
root=Path(__file__).resolve().parent
raw={}
for s in (4,6,8):
    raw[s**6]=[ball_counts(generate(s,d)[0] if d<=3 else ladder(s**6))[:25].tolist() for d in (1,2,3,4)]
for row in csv.DictReader((root/'reach.csv').open()):
    j=['Line','Sheet','Cubic grid','Two-row strip'].index(row['shape'])
    b=raw[int(row['nodes'])][j]
    assert all(int(row['ball_'+str(i)])==b[i] for i in (1,2,6,12))
(root/'dimension-lab.html').write_text((root/'template.txt').read_text().replace('DATAHERE',json.dumps(raw)))
