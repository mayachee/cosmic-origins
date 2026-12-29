import csv,json
from pathlib import Path
root=Path(__file__).resolve().parent
data=list(csv.DictReader((root/'comparison.csv').open()))
(root/'feedback-lab.html').write_text((root/'template.txt').read_text().replace('DATAHERE',json.dumps(data,separators=(',',':'))))
