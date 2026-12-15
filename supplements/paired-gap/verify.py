#!/usr/bin/env python3
"""Exact checks for the periodic extension and matched zeta packets."""
import argparse
from fractions import Fraction as F
from math import factorial, isqrt
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"unique-two-fifths"))
from certificate import (Q, PI_LO, PI_HI, ceildiv, elementary,
                         exp_lower, grid, require, up)

D = 29*Q
S = 10**18
K = F(827,1000)
MAX_M = 689
NEAR = 24


def elementary_bounds():
    elementary()

    def exp_upper(x):
        return exp_lower(x)+2*x**50/factorial(50)

    def moment(degree, last, pi):
        # Integral from -1/2 to 1/2 of x^degree (1+2cos(2*pi*x/3))/3.
        c = F(1, (degree+1)*2**degree)
        for j in range(last+1):
            c += 2*(-1)**j*(pi/3)**(2*j)/(factorial(2*j)*(2*j+degree+1)*2**degree)
        return c/3

    require(moment(0,7,PI_HI)>F(".8846") and
            moment(2,8,PI_LO)<F(".06622"), "integrals")
    require((2*PI_LO*K)**2>27 and PI_HI**2<12,"kernel constant, derivative")
    require(F(29,2)/PI_HI>F("4.615") and F(29,2)/PI_LO<F("4.616"), "count slope")
    require(exp_upper(F("1.528"))<29*F(999,1000)/(2*PI_HI),"lower log shift")
    require(exp_lower(F("1.533"))>29*F(501,500)/(2*PI_LO),"upper log shift")
    require(exp_lower(F("3.369"))>29*F(1001,1000),"upper log n")
    require(exp_lower(F("3.37"))>29*F(501,500),"upper log m")
    require(exp_lower(F(".88"))>15/(2*PI_LO),"far log shift")
    require(exp_lower(F(2))>2*PI_HI and 1/(2*PI_LO)<F(".160"),"partial sum")
    require(exp_upper(F("6.2"))<500<exp_lower(F("6.22")),"log 500")
    require(exp_lower(F("6.54"))>690,"log 690")

    # Sum kernel bounds by telescoping all omitted j (including multiples of 3).
    r = 1024
    terms = [2*K/(j*j-F(1,4)) for j in range(1,r+1) if j%3]
    a0 = sum(terms)+2*K/(r+F(1,2))
    a1 = sum(2*K/(j*(j*j-F(1,4))) for j in range(1,r+1) if j%3)
    a1 += 2*K/(r*(r+F(1,2)))
    require(a0<F("3.001") and a1<F("2.481"),"kernel norms")

    # Linear-in-log envelopes: check constant and slope separately.
    lower = F(".9989")
    require(F(29*500,29*500+15)>lower and
            4*F(1000,999)<F("4.005"), "diagonal denominators")
    require(lower*(F(".8846")*F("4.615")-F(".56"))>F("3.518") and
            lower*(F(".8846")*F("4.615")*F("1.528")-F(".56")*F("3.369"))
            -F("4.005")>F(".341"), "diagonal")
    require(F("4.616")*F("1.533")+F(".56")*F("3.37")<F("8.97"),"count")
    require(F("4.616")/(4*F("249.5"))<F(".005"),"imbalance error")
    require(F(250,1)/F("249.5")<F("1.0021") and
            F("1.0021")/2<F(".53") and F(15,29)<F(".53"),"weight errors")
    require((F("1.12")+F(".53")*F("5.176")/250)/3<F(".3771") and
            (F("1.12")*F("3.37")+F(".005")+F(".53")*F("8.97")/250)/3<F("1.267"),
            "first envelope")
    require(F("1.0021")*(F(".06622")*F("4.616")+F(".56")/3)<F(".4934") and
            F("1.0021")*(F(".06622")*F("4.616")*F("1.533")
                          +F(".56")*F("3.37")/3)<F("1.101"),"second envelope")
    require(F("3.001")+2*K*(F("1.5")+F("6.22"))/500+K/749<F("3.029")
            and F("2.481")+F("3.001")/500+K/(749**2)<F("2.488"),"near sum")
    require(29*4*K/3<33 and
            33*(F(".160")*(F("6.22")+F(".88"))**2+F(".5"))/499<F(".57"),
            "far sum")
    a=F("3.518")-F("3.029")*F(".3771")-F("2.488")*F(".4934")
    b=F(".341")-F("3.029")*F("1.267")-F("2.488")*F("1.101")-F(".57")
    require(a>F("1.14") and F("6.2")*a+b>F(".31"),"infinite margin")
    require(F("1.0021")*(2+F("3.029"))/5 < F("1.009") and
            F(".31")-F("1.009")/5>F(".108"), "rank-loss margin")
    require(exp_lower(F(11))>32768 and F(5,32768)<F(".2")/500,
            "monotone envelope for rank loss")
    require((F("5.176")*F("6.54")+F("8.97"))/(87*F("689.5"))<F(".00073")
            and 2*K*F(".00073")/190 < F(".000007"),"omitted finite leakage")


def cos_bound(abs_offset,upper):
    # Fixed-point floors/ceilings of alternating Taylor polynomials.
    pi = PI_LO if upper else PI_HI
    step = 2*abs_offset*pi.numerator
    den = 3*D*pi.denominator
    degree = 8 if upper else 7
    scale = factorial(2*degree)*den**(2*degree)
    val = 0
    for i in range(degree+1):
        val += ((-1)**i*step**(2*i) *
                (factorial(2*degree)//factorial(2*i))*den**(2*degree-2*i))
    return ceildiv(S*val,scale) if upper else S*val//scale


def table(path):
    bins = [[] for _ in range(MAX_M+1)]
    count = 0
    for z in grid(path):
        l,u = z-1,z+2
        m = (l+D//2)//D
        require(m==(u+D//2)//D,"packet boundary")
        if m>MAX_M:
            continue
        count += 1
        lo,hi = l-D*m,u-D*m
        require(lo*hi>0,"offset sign")
        w0 = isqrt((2*S*Q)**2//(4*u*u+Q*Q))
        w1 = 1+isqrt((2*S*Q)**2//(4*l*l+Q*Q))
        d0 = (S+2*cos_bound(max(abs(lo),abs(hi)),False))//3
        d1 = ceildiv(S+2*cos_bound(min(abs(lo),abs(hi)),True),3)
        require(0<d0<=d1,"diagonal weight")
        bins[m].append((lo,hi,w0*d0//S,ceildiv(w1*d1,S),w1))

    # For a positive packet, sort both signs by descending absolute offset
    # and pair them, leaving the excess single. The first two are exceptions.
    groups = []
    for m,entries in enumerate(bins):
        if m==0:
            require(len(entries)==1,"central packet")
            s,t,a,b,c = entries[0]
            entries += [(-t,-s,a,b,c)]
        if m<2:
            pairs = [[e] for e in entries]
        else:
            left = [e for e in entries if e[1]<0]
            right = [e for e in entries[::-1] if e[0]>0]
            pairs = [left[i:i+1]+right[i:i+1] for i in range(max(len(left),len(right)))]
        require(sum(map(len,pairs))==len(entries)>0,"pair partition")
        groups.append(pairs)
    return groups,count


def rounded_ratio(t,j,lower,upper,upward):
    # (scaled diagonal strength) * t/(j*D-t).
    den = j*D-t
    num = t if den>0 else -t
    val = num*(upper if ((num>=0)==upward) else lower)
    return ceildiv(val,abs(den)) if upward else val//abs(den)


def near_cost(groups,j):
    # Each group shares a phase. Add signed bounds before taking magnitudes.
    value = 0
    for group in groups:
        lo = hi = 0
        for a,b,p,q,_ in group:
            l,u = (a,b) if j>0 else (b,a)
            lo += rounded_ratio(l,j,p,q,False)
            hi += rounded_ratio(u,j,p,q,True)
        require(lo<=hi,"ratio interval")
        value += max(abs(lo),abs(hi))
    return ceildiv(827*value,1000*abs(j))


def verify(path):
    elementary_bounds()
    data,count = table(path)
    caps,weights,near = [],[],{}
    for m,groups in enumerate(data):
        diag = sum(e[2] for group in groups for e in group)
        sacrifice = max(sum(e[3] for e in group) for group in groups) if m else 0
        caps.append(diag-2*sacrifice)
        weights.append(sum(e[4] for group in groups for e in group))
        for j in range(-NEAR,NEAR+1):
            if j%3:
                near[m,j] = near_cost(groups,j)

    defect = [sum(len(g) for g in groups)//13 if m and m<250 else 0 for m,groups in enumerate(data)]
    worst2,index2 = F(0),0
    worst, index = F(0),0
    for n in range(500):
        cost = S*7//10**6
        extra = 2*defect[n]*max(e[4] for group in data[n] for e in group)
        for m in range(-MAX_M,MAX_M+1):
            j = n-m
            if j%3==0:
                continue
            d = abs(j)
            if d<=NEAR:
                cost += near[abs(m),j if m>=0 else -j]
                extra += ceildiv(4*827*defect[abs(m)]*max(e[4] for group in data[abs(m)] for e in group),
                                 1000*(4*d*d-1))
            else:
                cost += ceildiv(2*827*weights[abs(m)],3000*d*(2*d-1))
        if F(cost+extra,caps[n]) > worst2:
            worst2,index2 = F(cost+extra,caps[n]),n
        require(caps[n]>0 and 100*cost<80*caps[n] and
                100*(cost+extra)<89*caps[n],"finite row "+str(n))
        if F(cost,caps[n]) > worst:
            worst,index = F(cost,caps[n]),n
    return {"finite_loss_quotas":sum(defect),
            "max_finite_row_ratio_upper_with_quotas":up(worst2),
            "worst_finite_row_with_quotas":index2,
            "positive_labels":count,"last_finite_packet":MAX_M,
            "finite_output_rows":500,"max_finite_row_ratio_upper":up(worst),
            "worst_finite_row":index,"margin_times_29n_from_500":"> 0.31",
            "margin_with_quotas_times_29n_from_500":"> 0.108",
            "spacing":29,"scaled_half_width":"2*pi/3",
            "log_length":"4*pi/87"}


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--zeros",type=Path,default=HERE.parents[1]/"replication"/"zeros-20000.tsv")
    print(json.dumps(verify(parser.parse_args().zeros),indent=2))
