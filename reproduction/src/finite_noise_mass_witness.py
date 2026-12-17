"""Certify attainable mass intervals for the three-pair record at finite error.

Pass the optical JSON and the JSON of explicit candidate knots as arguments.
Units are fixed for all candidates. The wavelength carrier, masses, radii,
material response, and additive time origin need not agree. This forward
certificate has no dependency on the optimizer that selected the candidates.
All twelve readings must lie in their supplied bounded-error boxes.
"""
import argparse
import json
from pathlib import Path
from fractions import Fraction
from flint import arb as A, arb_series as S, ctx

def regular_on(fn,l,r):
    todo=[(l,r,0)]
    while todo:
        left,right,d=todo.pop()
        x=left.union(right)
        try:
            if fn(x)>0:continue
        except (ValueError,ZeroDivisionError):pass
        mid=(left+right)/2
        if fn(mid)<0:return 'blocked'
        if d>=20:return 'unresolved'
        todo.extend([(left,mid,d+1),(mid,right,d+1)])
    return 'regular'

def adaptive(f,l,r,tol):
    queue=[(l,r,0)]
    integral=A(0);count=0
    span=r-l
    while queue:
        lo,hi,depth=queue.pop()
        w=hi-lo;mid=(lo+hi)/2
        try:
            c=f(S([mid,1],prec=7))
            error=f(S([lo.union(hi),1],prec=9))[8]*(w/2)**8/9
            extension=w*(c[0]+sum(c[j]*(w/2)**j/(j+1) for j in (2,4,6))+error)
            if extension.is_finite() and extension.rad()<tol*w/span:
                integral+=extension;count+=1;continue
        except (ZeroDivisionError,ValueError):pass
        if depth>=32 or count>300000:return None,count
        queue.extend([(lo,mid,depth+1),(mid,hi,depth+1)])
    return integral,count

def check(values,raw,error):
    m,M,H,ri,rj,rk,z,w,d0,h0,offset=map(A,values)
    gap=M-m
    assert M>m>0 and H>0 and ri<rj<rk and w<z and h0>0
    hw=h0*(z/w)**2;dw=d0+hw-h0
    A0,C0=dw-hw/2,hw*w**4/2
    A1,C1=d0-h0,h0*z*z
    A2,C2=d0-h0/2,h0*z**4/2
    segments=[(A0,C0,2),(A1,C1,0),(A2,C2,2)]
    def fields(r,k):
        alpha,beta,powr=segments[k]
        E=alpha*r*r+beta/r**powr
        f=1-2*M/r
        B=gap/E-E/(2*r)
        return E,f,B
    def q(r,k):
        E,f,B=fields(r,k)
        return B**2-f
    lower,upper=A('.70'),A('.73')
    assert lower>2*M and q(lower,0)<0 and q(upper,0)>0
    for _ in range(180):
        c=(upper+lower)/2;v=q(c,0)
        if v<0:lower=c
        elif v>0:upper=c
        else:break
    rt=lower.union(upper)
    et,ft,bt=fields(rt,0)
    def divided(r):
        e,f,B=fields(r,0)
        ep=(r+rt)*(A0-C0/(r*rt)**2)
        bp=-gap*ep/(et*e)-(rt*ep-et)/(2*rt*r)
        return (B+bt)*bp-2*M/(rt*r)
    assert divided(rt)>0 and rt<min(w,ri)
    for low,hi,k in [(rt,w,0),(w,z,1),(z,rk,2)]:
        assert regular_on(lambda r:fields(r,k)[0],low,hi)=='regular'
        assert regular_on(lambda r:fields(r,k)[2],low,hi)=='regular'
        assert regular_on(divided if k==0 else (lambda r:q(r,k)),low,hi)=='regular'
    def first(s):
        r=rt+s*s;e,f,B=fields(r,0)
        return 2*B/(f*divided(r).sqrt())
    def dt(r,k):
        e,f,B=fields(r,k)
        return B/(f*(B*B-f).sqrt())
    largest=A(0);digits=raw['unit']
    tol=A('2e-16')
    for r,tag in zip((ri,rj,rk),raw['tags']):
        clock,_=adaptive(first,A(0),(min(w,r)-rt).sqrt(),tol)
        assert clock is not None
        if r>w:
            part,_=adaptive(lambda x:dt(x,1),w,min(r,z),tol);clock+=part
        if r>z:
            part,_=adaptive(lambda x:dt(x,2),z,r,tol);clock+=part
        k=0 if r<w else 1 if r<z else 2
        e,f,B=fields(r,k);V=(B*B-f).sqrt()
        tort=r+2*M*(r/(2*M)-1).log()
        for sign,row in zip([-1,1],tag['pair']):
            calculated=(offset+sign*clock-tort,H*(B+sign*V))
            for val,X in zip(calculated,row):
                diff=abs(val-A(X)/digits)
                assert diff<error,(val,diff,error)
                largest=max(largest,diff.upper())
    return largest,rt,divided(rt)

def primitive(y):
    m,M,H,ri,rj,rk,z,w,d,h,off=y
    hw=h*(z/w)**2;dw=d+hw-h
    co=[(dw-hw/2,hw*w**4/2,2),(d-h,h*z*z,0),(d-h/2,h*z**4/2,2)]
    def fields(r,j):
        c,s,q=co[j]
        E=c*r*r+s/r**q;B=(M-m)/E-E/(2*r)
        return E,1-2*M/r,B
    def Q(r,j):
        E,f,B=fields(r,j)
        return B*B-f
    return co,fields,Q

def root_jet(params):
    values=[v[0] for v in params]
    _,_,qvalue=primitive(values)
    _,_,qseries=primitive(params)
    lo,hi=A('.713'),A('.714')
    assert qvalue(lo,0)<0<qvalue(hi,0)
    r=lo.union(hi)
    for _ in range(8):
        qr=qvalue(S([r,1],prec=2),0)[1]
        assert qr>0
        mid=r.mid()
        r=r.intersection(mid-qvalue(mid,0)/qr)
    qr=qvalue(S([r,1],prec=2),0)[1]
    first=-qseries(r,0)[1]/qr
    second=-qseries(S([r,first],prec=3),0)[2]/qr
    return S([r,first,second],prec=3)

def bounded_jet(start,delta,side,counts,roles):
    p=[S([x+side*d,d],prec=3) for x,d in zip(start,delta)]
    m,M,H,ri,rj,rk,z,w,d,h,offset=p
    gap=M-m
    cs,fields,Q=primitive(p)
    rt=root_jet(p)
    assert M[0]>m[0]>0 and H[0]>0 and h[0]>0
    assert ri[0]<rj[0]<rk[0] and w[0]<z[0] and rt[0]>2*M[0]
    assert w[0]>rt[0] and ri[0]>rt[0]
    et,ft,bt=fields(rt,0)
    def inner_kernel(t):
        r=rt+t*t;E,f,B=fields(r,0);c,s,j=cs[0]
        ep=(r+rt)*(c-s/(r*rt)**2)
        bp=-gap*ep/(E*et)-(rt*ep-et)/(2*rt*r)
        dQ=(B+bt)*bp-2*M/(r*rt)
        assert dQ[0]>0 and E[0]>0 and B[0]>0 and f[0]>0
        return 2*B/(f*dQ.sqrt())
    def ordinary(r,k):
        E,f,B=fields(r,k);speed2=B**2-f
        assert speed2[0]>0 and E[0]>0 and B[0]>0 and f[0]>0
        return B/(f*speed2.sqrt())
    def integral(fn,span,left):
        total=A(0)
        for i in range(counts):
            u=(A(i)/counts).union(A(i+1)/counts)
            ans=span*fn(left+span*u)
            total+=ans[2]
        return total/counts
    second=[]
    for j,R in enumerate((ri,rj,rk)):
        k=roles[j]
        L=R if k==0 else w
        t2=integral(inner_kernel,(L-rt).sqrt(),0)
        if k>=1:
            end=R if k==1 else z
            t2+=integral(lambda r:ordinary(r,1),end-w,w)
        if k==2:
            t2+=integral(lambda r:ordinary(r,2),R-z,z)
        E,f,B=fields(R,k);V=(B*B-f).sqrt()
        tort=R+2*M*(R/(2*M)-1).log()
        for sign in (-1,1):
            second.extend([abs((offset-tort)[2]+sign*t2).upper(),abs((H*(B+sign*V))[2]).upper()])
    assert all(x.is_finite() for x in second)
    return max(second)

def validate(row,raw,central,panels):
    assert len(central)==len(row['parameters'])==11
    old,new=([Fraction(x) for x in vals] for vals in (central,row['parameters']))
    roles=[]
    for i in (3,4,5):
        signs=[]
        for j in (7,6):
            d0,d1=old[i]-old[j],new[i]-new[j]
            assert d0*d1>=0, 'A mark crosses a switch inside this linear knot segment'
            signs.append(d0+d1)
        roles.append(0 if signs[0]<0 else 1 if signs[1]<0 else 2)
    start=list(map(A,central))
    delta=[A(v)-x for v,x in zip(row['parameters'],start)]
    err=A(row['threshold'])
    vals={}
    def residual(num,den):
        key=Fraction(num,den)
        if key not in vals:
            t=A(key.numerator)/key.denominator
            # check directly computes the forward travel time from the simple turn.
            vals[key]=check([x+d*t for x,d in zip(start,delta)],raw,err)[0]
        return vals[key]
    todo=[(0,1,0)];passed=0;deepest=0;maximum=A(0)
    while todo:
        i,n,depth=todo.pop()
        left,right=A(i)/n,A(i+1)/n
        endpoints=max(residual(i,n),residual(i+1,n))
        try:
            c=bounded_jet(start,delta,left.union(right),panels,roles)
            maximum_cell=endpoints+c*(right-left)**2/4
        except (ZeroDivisionError,ValueError,AssertionError):
            maximum_cell=None
        if maximum_cell is not None and maximum_cell<err:
            passed+=1;deepest=max(deepest,depth);maximum=max(maximum,maximum_cell.upper());continue
        if depth>=18:raise RuntimeError(('unresolved',i,n,row['dm']))
        todo.extend([(2*i,2*n,depth+1),(2*i+1,2*n,depth+1)])
    return {'dm':row['dm'],'threshold':row['threshold'],'end_mass':row['parameters'][0],
       'start_mass':central[0],'cells':passed,'max_depth':deepest,
       'max_uniform_residual_bound':str(maximum.upper().str(18)),'integral_panels':panels}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('optical',type=Path)
    cli.add_argument('witnesses',type=Path)
    args=cli.parse_args()
    ctx.prec=224
    ctx.cap=10
    raw=json.loads(args.optical.read_text())
    data=json.loads(args.witnesses.read_text())
    assert len(raw['tags'])==3 and all(set(row)=={'pair'} for row in raw['tags'])
    assert all(len(t['pair'])==2 and all(len(x)==2 for x in t['pair']) for t in raw['tags'])
    assert Fraction(raw['timing_error'])==Fraction(raw['frequency_error'])
    for row in data['rows']:
        threshold=row['per_reading_error']
        assert Fraction(threshold)>=Fraction(raw['timing_error'])
        ends=[]
        worst=A(0)
        count=0
        for arm,sign in [('negative_arm',-1),('positive_arm',1)]:
            start=data['central']
            for end in row[arm]:
                assert sign*(A(end[0])-A(start[0]))>0
                result=validate({'parameters':end,'threshold':threshold,'dm':end[0]},raw,start,256)
                worst=max(worst,A(result['max_uniform_residual_bound']).upper())
                count+=result['cells']
                start=end
            ends.append(A(start[0]))
        print('Total error',threshold,'feasible mass interval',ends[0].str(17),ends[1].str(17),
              'width',(ends[1]-ends[0]).str(13),'max residual bound',worst.str(13),
              'certified path cells',count,flush=True)
    print('PASS all intermediate masses have physical witnesses in the same receiver boxes.')

if __name__=='__main__':
    main()
