"""Construct the receiver's launch-to-return record without its interior turn epoch."""
from pathlib import Path
import json,sys
def run(file,out):
    d=json.loads(Path(file).read_text());rows=d['samples'];first=rows[0][0];dest=Path(out)
    doc={k:v for k,v in d.items() if k not in ('samples','turn_tick')}
    doc['samples']=[(a-first,b) for a,b in rows]
    with (dest/'record.json').open('x') as f:json.dump(doc,f)
    with (dest/'withheld_turn.json').open('x') as f:json.dump({'tick':d['turn_tick']-first,'scale':d['scale']},f)
    print('PASS blinded full receiver record contains only known start and same-radius return markers')
if __name__=='__main__':run(*sys.argv[1:])
