"""Exact interval certificate for the limiting quadratic-window kernel.

The arithmetic is fixed-point outward interval arithmetic on Python integers.
No floating-point result is an acceptance criterion. Proofs of tails and
Lipschitz constants are in the accompanying note.
"""
from math import factorial
from fractions import Fraction
from pathlib import Path
import argparse, json, hashlib

BITS=320
SCALE=1<<BITS
TERMS=100
P=128
C=Fraction(1,5)

def need(v,msg):
    if not v: raise ArithmeticError(msg)

def ceildiv(a,b): return -((-a)//b)
def rat(n,d=1):
    need(d>0,'positive denominator')
    return (n*SCALE//d,ceildiv(n*SCALE,d))
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):
    z=[a[i]*b[j] for i in (0,1) for j in (0,1)]
    return(min(z)//SCALE,ceildiv(max(z),SCALE))
def sq(a):
    lo=0 if a[0]<=0<=a[1] else min(a[0]*a[0],a[1]*a[1])
    hi=max(a[0]*a[0],a[1]*a[1])
    return(lo//SCALE,ceildiv(hi,SCALE))
def coeff(n): return rat((-1)**n*6*(n+1),factorial(2*n+3))
COEFF=[coeff(n) for n in range(TERMS+1)]
# J(sqrt z)=sum (-1)^n 6(n+1)z^n/(2n+3)!.
# After n=100 all subsequent terms decrease for 0<=z<=1280.
TAIL=Fraction(6*(TERMS+2)*1280**(TERMS+1),factorial(2*TERMS+5))
TAIL_I=ceildiv(TAIL.numerator*SCALE,TAIL.denominator)
need(Fraction(TERMS+3,TERMS+2)*1280 < (2*TERMS+7)*(2*TERMS+6),'decreasing tail')

def j_interval(z):
    term=(SCALE,SCALE)
    acc=term
    for n in range(TERMS):
        num=-z.numerator*(n+2)
        den=z.denominator*(n+1)*(2*n+5)*(2*n+4)
        ends=(term[0]*num,term[1]*num)
        term=(min(ends)//den,ceildiv(max(ends),den))
        acc=add(acc,term)
    return(acc[0]-TAIL_I,acc[1]+TAIL_I)

def point_upper(t):
    total=(0,0)
    for s in range(1,P+1):
        total=add(total,sq(j_interval(Fraction(s,1)/t)))
    return Fraction(total[1],SCALE)/t

def run():
    # For 0<t<=1/10, 2C Phi(t)/t <= 129/200.
    small=2*C*(15*Fraction(1,10)+Fraction(45,4)*Fraction(1,100))
    need(small==Fraction(129,200),'small t bound')
    # Truncated Phi(t)/t has derivative magnitude <169 on [1/10,1/5].
    lip=Fraction(169)
    radius=Fraction(1,4000)
    # Integral tail after s=P, using |sin x-x cos x|^2<=1+x^2.
    tail=9*C/P + 9*C*C/(2*P*P)
    rows=[]
    for i in range(200):
        t=Fraction(401+2*i,4000)
        mid=point_upper(t)
        upper=2*C*(mid+lip*radius+tail)
        need(upper < Fraction(99,100),f'cell {i} failed')
        # Store a short RATIONAL UPPER summary, not a floating-point estimate.
        rounded=Fraction(ceildiv(upper.numerator*10**12,upper.denominator),10**12)
        rows.append({'cell':i,'midpoint':str(t),'certified_upper':str(rounded)})
    mx=max(Fraction(r['certified_upper']) for r in rows)
    return {'status':'PASS','claim':'sup_{0<t<=1/5} (2/(5t))*Phi(t) < 99/100',
        'method':'outward 320-bit integer intervals; spherical-Bessel Taylor series in x^2',
        'terms':TERMS+1,'series_tail_upper':str(Fraction(1,10**69)),
        'series_tail_check':TAIL<Fraction(1,10**69),
        'finite_cells':200,'terms_per_cell':P,'kernel_evaluations':200*P,
        'global_small_interval_upper':str(small),'lipschitz_bound':str(lip),
        'midpoint_radius':str(radius),'tail_upper_for_Phi_over_t':str(tail),
        'maximum_cell_upper':str(mx),'cells':rows,
        'scope':'Exact finite certificate plus the analytic covering, derivative and tail arguments in the note. Not a collision enumeration.'}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);a=p.parse_args()
    r=run();text=json.dumps(r,indent=2)+'\n'
    if a.out: a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(text)
    print(json.dumps({k:v for k,v in r.items() if k!='cells'},indent=2))
