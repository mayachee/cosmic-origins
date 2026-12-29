import csv,json
from bound import OUT
runs=list(csv.DictReader((OUT/'runs.csv').open()))
hist=[[round(float(x),6) for x in row] for row in list(csv.reader((OUT/'one-history.csv').open()))[1:]]
(OUT/'expansion-lab.html').write_text((OUT/'template.txt').read_text().replace('DATAHERE',json.dumps([runs,hist],separators=(',',':'))))
