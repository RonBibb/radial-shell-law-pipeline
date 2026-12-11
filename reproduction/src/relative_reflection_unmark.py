"""Remove the physical turn and absolute time origin from a synthetic relative-frequency observation."""
import json,sys
from pathlib import Path
def main(file,dest):
    d=json.loads(Path(file).read_text());rows=d['samples'][2:-2];a=rows[0][0];dest=Path(dest)
    out={'scale':d['scale'],'samples':[(u-a,y) for u,y in rows],'uniform_error':d['uniform_error']}
    with (dest/'relative.json').open('x') as f:json.dump(out,f)
    with (dest/'withheld.json').open('x') as f:json.dump({'true_turn':d['turn_tick']-a,'scale':d['scale']},f)
    print('PASS physical tags and time origin suppressed; truth stored separately')
if __name__=='__main__':main(*sys.argv[1:])
