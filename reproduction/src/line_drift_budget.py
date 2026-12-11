"""Deterministic mass intervals under bounded reversible drift about an unknown constant."""
import json,sys
from pathlib import Path
from flint import arb as F
from causal_tags_inverse import records,optical_geometry,rad,box
from causal_correlated import Fit

def run(input_file,output_dir):
    result = {}
    raw = json.loads(Path(input_file).read_text())
    unit = raw['unit']
    freq = [max(F(y[1])/unit for y in tag['pair']) for tag in raw['tags']]
    rounding = F(raw['frequency_error'])
    for nominal in ('1e-9','1e-8','1e-7'):
        budget = F(nominal)
        error = rounding+(budget.exp()-1)*(max(freq)+rounding)
        # Convert original receiver data to an interval containing each standardized line.
        data = records(dict(raw,frequency_error=error.upper().str(60)),F(0))
        mass,_,carrier = optical_geometry(raw,data,F(0))
        means = [(F(t['pair'][0][1])+t['pair'][1][1])/(2*unit)+rad(error) for t in raw['tags']]
        tol = 30*budget
        frac,cells = Fit(carrier**2,[d[2] for d in data],means).enclose(tol)
        interior = mass*(1-frac)
        lm = budget/F('2.548')
        assert 2*mass.rad()>lm and 2*interior.rad()>lm*F('.55')
        assert 2*mass.rad()<budget*F(10000) and 2*interior.rad()<budget*F('1e5')
        result[nominal] = {'M':box(mass),'m':box(interior),'known_b_ambiguity_lower_M':box(lm),'known_b_ambiguity_lower_m':box(lm*F('.55'))}
        print(nominal,'outer diameters M,m',float(2*mass.rad()),float(2*interior.rad()),'lower witness',float(lm),float(lm*F('.55')),'cells',cells)
    (Path(output_dir)/'inferred.json').write_text(json.dumps(result,indent=2))
    print('PASS bounded reversible line drift with uncalibrated mean frequency')
if __name__=='__main__':run(*sys.argv[1:])
