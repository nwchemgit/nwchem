#!/usr/bin/env python3
# Builds the OCE input for the CCSDT quadratic-response hyperpolarizability
# terms from the coupled-cluster Lagrangian
#
#   L = <0|(1+Lambda) exp(-T) (H + sum_x eps_x O_x) exp(T)|0>
#
# Differentiating with respect to the fields (O = dipole) replaces
# (T,T,T) by (X,T,T), (T,X,T), (T,T,X), giving four contributions:
#   b4: <Lambda      [[[V,Ta],Tb],Tc]> + one ground-state T dressing
#   b3: <Lambda      [[O,Ta],Tb]>
#   b2: <Lambda(1)   [[H,Ta],Tb]>      dressed by up to two ground-state T
#   b1: <Lambda(1)   [O,Tb]>           dressed by up to one ground-state T
# A tensor T_k (or Lambda_k) must contribute at least one leg to V (or O, F),
# which bounds the number of ground-state T dressings, and the excitation
# ranks must satisfy |sum(rank T) - rank Lambda| <= 2 for V (1 for F and O).
#
# Usage: ccsdt_qr_gen.py OUTDIR
#   writes OUTDIR/b{1,2,3,4}/*.in, one file per rank combination.
# Then, with a Python 2 interpreter (oce.py and tce.py need one):
#   ccsdt_qr_gen_run.py OUTDIR/b4 ccsdt_lr_beta_4 t,tra,trb,trc v
#   ccsdt_qr_gen_run.py OUTDIR/b2 ccsdt_lr_beta_2 t,tra,trb f,v
#   ccsdt_qr_gen_run.py OUTDIR/b1 ccsdt_lr_beta_1 t,tr o
#   ccsdt_qr_gen_run.py OUTDIR/b3 ccsdt_lr_beta_3 tra,trb o
# and split the result with splitfiles.py.
import sys, itertools, math
from fractions import Fraction

class Lab:
    def __init__(s): s.n=0
    def new(s): s.n+=1; return s.n

def op_T(name, r, lab, kind='T'):
    """returns (coef Fraction, amp string, op string, summation list)"""
    p=['p%d'%lab.new() for _ in range(r)]
    h=['h%d'%lab.new() for _ in range(r)]
    if kind=='T':
        amp='%s( %s )'%(name,' '.join(p+h))
        ops='{ '+' '.join([x+'+' for x in p]+list(reversed(h)))+' }'
    else: # lambda: holes first
        amp='%s( %s )'%(name,' '.join(h+p))
        ops='{ '+' '.join([x+'+' for x in h]+list(reversed(p)))+' }'
    return Fraction(1,math.factorial(r)**2), amp, ops, p+h

def op_V(lab):
    g=['g%d'%lab.new() for _ in range(4)]
    amp='v( %s )'%' '.join(g)
    ops='{ g%s+ g%s+ g%s g%s }'%(g[0][1:],g[1][1:],g[3][1:],g[2][1:])
    return Fraction(1,4), amp, ops, g

def op_F(lab, name='o'):
    g=['g%d'%lab.new() for _ in range(2)]
    amp='%s( %s )'%(name,' '.join(g))
    ops='{ %s+ %s }'%(g[0],g[1])
    return Fraction(1), amp, ops, g

def comm_words(first, others):
    """[[[first,o1],o2],o3] as list of (sign, [labels in order])"""
    words=[(1,[first])]
    for o in others:
        nw=[]
        for sg,w in words:
            nw.append((sg,w+[o])); nw.append((-sg,[o]+w))
        words=nw
    return words


def line(sign, coef, parts):
    summ=[]; amps=[]; ops=[]
    for c,a,o,s in parts:
        coef*=c; summ+=s; amps.append(a); ops.append(o)
    c = sign*coef
    return '%s/%s Sum( %s ) %s %s '%(('-' if c<0 else '')+'%d.0'%abs(c.numerator), '%d.0'%c.denominator,' '.join(summ),' '.join(amps),''.join(ops)) if False else \
        '%s%d.0/%d.0 Sum( %s ) %s %s'%('-' if c<0 else '',abs(c.numerator),c.denominator,' '.join(summ),' '.join(amps),' '.join(ops))

def beta4_lines(k, ranks, r0):
    """ranks=(ra,rb,rc) for tra,trb,trc; r0 ground T rank or 0"""
    out=[]
    names=['tra','trb','trc']
    keys=['V','A','B','C']+(['T0'] if r0 else [])
    # words: [[[V,A],B],C] then [.,T0]
    words=comm_words('V',['A','B','C']+(['T0'] if r0 else []))
    for sg,w in words:
        lab=Lab()
        parts={}
        # lambda first (bra)
        L=op_T('y',k,lab,'L')
        parts['L']=L
        parts['V']=op_V(lab)
        for nm,r,key in zip(names,ranks,['A','B','C']):
            parts[key]=op_T(nm,r,lab)
        if r0: parts['T0']=op_T('t',r0,lab)
        out.append(line(sg,Fraction(1),[parts['L']]+[parts[x] for x in w]))
    return out

def gen_terms(kind, k, ranks, r0s):
    """kind: 'b2' [[H,Ta],Tb] dressed (H=F or V); 'b1' [[O,Tz]] dressed; 'b3' [[O,Ta],Tb].
    ranks: ranks of the perturbed T's; r0s: tuple of ground-T ranks (each factor 1/m! handled by caller)."""
    out=[]
    pert={'b2':['tra','trb'],'b1':['tr'],'b3':['tra','trb']}[kind]
    ops={'b2':('F','V'),'b1':('O',),'b3':('O',)}[kind]
    for first in ops:
        others=['P%d'%i for i in range(len(pert))]+['T0_%d'%i for i in range(len(r0s))]
        words=comm_words(first,others)
        m=len(r0s)
        for sg,w in words:
            lab=Lab()
            parts={}
            parts['L']=op_T('y',k,lab,'L')
            if first=='V': parts['V']=op_V(lab)
            elif first=='F': parts['F']=op_F(lab,'f')
            else: parts['O']=op_F(lab,'o')
            for i,(nm,r) in enumerate(zip(pert,ranks)):
                parts['P%d'%i]=op_T(nm,r,lab)
            for i,r in enumerate(r0s):
                parts['T0_%d'%i]=op_T('t',r,lab)
            ln=line(sg,Fraction(1,math.factorial(m)),[parts['L']]+[parts[x] for x in w])
            out.append(ln)
    return out

def write_all(outdir):
    import os
    for kind, npert, maxm in (('b1', 1, 1), ('b2', 2, 2), ('b3', 2, 0), ('b4', 3, 1)):
        d = os.path.join(outdir, kind)
        os.makedirs(d, exist_ok=True)
        for k in (1, 2, 3):
            for ranks in itertools.product((1, 2, 3), repeat=npert):
                for m in range(0, maxm + 1):
                    for r0s in itertools.product((1, 2, 3), repeat=m):
                        if m == 2 and r0s[0] > r0s[1]:
                            continue
                        if not (k - 2 <= sum(ranks) + sum(r0s) <= k + 2):
                            continue
                        if kind == 'b4':
                            lines = beta4_lines(k, ranks, r0s[0] if r0s else 0)
                        else:
                            lines = gen_terms(kind, k, ranks, r0s)
                            if m == 2 and r0s[0] != r0s[1]:
                                lines = lines + lines   # the (a,b) and (b,a) pairs
                        name = '%s/L%d_%s_t%s' % (d, k, ''.join(map(str, ranks)),
                                                  ''.join(map(str, r0s)) or '0')
                        # the OCE reads the last character of every line as the newline
                        with open(name + '.in', 'w') as f:
                            f.write('\n'.join(lines) + ' ')


if __name__ == '__main__':
    write_all(sys.argv[1])
