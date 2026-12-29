"""Second test. For each mixing, find a decay bias giving the same yield."""
from model import TARGET,Y0
from run_study import calc,save
import csv
from pathlib import Path
if __name__=='__main__':
    matched=[]
    with (Path(__file__).parent/'mixing.csv').open() as f:
        for row in csv.DictReader(f):
            ep=float(row['eps'])
            bias=TARGET/Y0*float(row['entropy_gain'])
            for attempt in range(5):
                trial=calc(ep,bias)
                if abs(trial['YB']/TARGET-1)<1e-7:
                    break
                bias*=TARGET/trial['YB']
            assert abs(trial['YB']/TARGET-1)<1e-7
            matched.append(trial)
            print(ep,bias,trial['YB'],trial['ratio'],trial['sigma_Ar_cm2'])
    save('matched.csv',matched)
