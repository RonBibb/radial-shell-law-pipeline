"""A finite receiver-only feature experiment on unequally cropped legs. This is a diagnostic, not a jump certificate."""
import json,sys
from pathlib import Path
import numpy as np
from flint import arb as F
from full_phase_inverse import Record
def run(file,dest):
    d=json.loads(Path(file).read_text());rows=d['bins']
    # Remove different fractions of time from the two ends before calculating
    # anything. The receiver's first/last emissions no longer mark a common radius.
    i0=len(rows)//17;i1=len(rows)-len(rows)//41
    origin=rows[i0-1][0]
    crop={'unit':d['unit'],'stamp_error':d['stamp_error'],'bins':[[r[0]-origin,*r[1:]] for r in rows[i0:i1]]}
    z=Record(crop);u=np.array(z.tf);f=np.array([row[1] for row in crop['bins']]+[crop['bins'][-1][4]],dtype=float)/d['unit']
    dt=u[1]-u[0];step=2
    # Compare left & right second differences just outside a possible transition,
    # using nodal measurements only; local interpolation-error flags are unused.
    nodes=np.arange(3*step,len(u)-3*step-1);curv=lambda j:(f[j+step]-2*f[j]+f[j-step])/(step*dt)**2
    strength=(curv(nodes+2*step)-curv(nodes-2*step))/f[nodes]**3
    events=[]
    for sign in (1,-1):
        vv=sign*strength;indices=[]
        for _ in range(2):
            k=int(np.argmax(vv));indices.append(int(nodes[k]));center=u[nodes[k]]
            vv[np.abs(u[nodes]-center)<.12]=-np.inf
        indices.sort()
        # Refine the peak region by its signed finite third-difference centroid.
        centroids=[]
        for j in indices:
            q=np.arange(j-12,j+13)
            metric=sign*(curv(q+step)-curv(q-step))
            baseline=(metric[0]+metric[-1])/2
            ww=np.maximum(0,metric-baseline)
            assert ww.sum()>0
            uc=float(np.sum(u[q]*ww)/ww.sum())
            centroids.append(uc)
        # Integrate the observed frequency from crop start to each candidate,
        # retaining the true time normalization but no external turn label.
        def phase(T):
            j=int(np.searchsorted(z.tf,T))-1;h,co,ee,sl=z.cell[j];x=(F(T)-z.t[j])/h
            return z.area[j]+h*x*(co[0]+x*(co[1]/2+x*(co[2]/3+x*co[3]/4)))
        midpoint=(phase(centroids[0])+phase(centroids[1]))/2
        turn,_=z.lookup(midpoint/z.area[-1])
        events.append({'sign':sign,'centers':centroids,'turn':float(turn.mid()),'jumps':[float(strength[j-nodes[0]]) for j in indices]})
    with (Path(dest)/'result.json').open('x') as f:json.dump({'events':events,'origin':origin,'unit':d['unit'],'dt':dt},f)
    print('receiver-only candidate features, estimated common turn and normalized curvature contrasts',events)
    print('PASS finite diagnostic obtained from an unequal crop without a turn, radius, source law or same-radius endpoint labels')
def score(hidden,obtained):
    truth=json.loads(Path(hidden).read_text());got=json.loads(Path(obtained).read_text())
    shift=got['origin']/got['unit'];turn=float(F(truth['turn']))-shift
    for e in got['events']:
        target=0 if e['sign']>0 else 2
        u=[float(F(v))-shift for j,v in truth['features'] if j==target]
        err=max(abs(a-b) for a,b in zip(u,e['centers']));terr=abs(turn-e['turn'])
        print('true feature label, largest event error and turn error in receiver time',target,err,terr)
        assert err<3*got['dt'] and terr<3*got['dt']
    print('PASS four independently propagated event times located within three samples; this finite success is not proof of an exact kink')
if __name__=='__main__':
    if sys.argv[1]=='score':score(*sys.argv[2:])
    else:run(*sys.argv[2:])
