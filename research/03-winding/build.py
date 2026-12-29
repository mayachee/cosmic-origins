from collisions import OUT,coefficients
from json import dumps
coeffs=[[coefficients(d,par) for d in range(1,10)] for par in (False,True)]
(OUT/'winding-lab.html').write_text((OUT/'template.txt').read_text().replace('DATAHERE',dumps(coeffs)))
