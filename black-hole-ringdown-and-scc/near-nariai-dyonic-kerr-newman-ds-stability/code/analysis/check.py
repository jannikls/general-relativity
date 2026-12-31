"""Recompute the finite operand enclosures using exact fractions, offline."""
from copy import deepcopy
from fractions import Fraction as F
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
def check(ok,why):
    if not ok: raise ValueError(why)


def targets():
    x, X, c, C, a, A = map(F, '.21 .22 1.01 1.03 .20 .21'.split())
    d, D = c-1, C-1
    def w(u, v, b):
        return 1+u+u*u+v*(1+u+v)+b*b
    w0, w1 = w(x,c,a), w(X,C,A)
    W = F('3.50')
    l, L = 1+a*a, C*C+A*A
    check((w1, l, L) == (F('3.63'), F('1.04'), F('1.105')), 'endpoint ties')
    k, K, kp, kpp = map(F, '.69 .77 1.17 .572'.split())
    tau, y = F('.014'), F('.01')
    r, R = 1-D*y, C+D*y
    # Outward interval products over the extended radial box.
    kr = ((r-X)*(r+1+x+c)/w1, (R-x)*(R+1+X+C)/w0)
    ar = (r*r+a*a, R*R+A*A)
    E, rootK, B, az = map(F,'.225 .878 .329 1.007'.split())
    shift = 2*C*F('.307')*E
    tmax = L/(d*B)+A
    lower_sigma, upper_sigma = F('.16')*d, F('.60')*D
    speed = 340/lower_sigma
    check(speed == 212500 and 2*speed == 425000, 'speed ties')
    rate, slow, eta, alpha = map(F, '.74 .002 .000001 .000001'.split())
    horizon, horizon_ratio, Ed = map(F,'.003 .371 .395'.split())
    loss = eta + alpha
    margin = 6 - F(3,4) - alpha/horizon
    cases = {
        'W_min': (35000, 10000*w0),
        'Xi': (1 + A*A/W, F('1.013')),
        'sqrtXi': (F('1.013'), az**2),
        'charge_radius_sq': (F('.085'), x*c*(1+x+c)/w1-A*A),
        'unit_ratio': (w1/W, F('1.02')**2),
        'K_min': (k, (1-X)*(2+x+c)/w1),
        'K_max': ((C-x)*(1+X+2*C)/W, K),
        'K_prime': ((3*C+1)/W, kp),
        'K_second': (2/W, kpp),
        'D_concavity': (-2*k+2*D*kp+D**2*kpp/4, -F('1.30')),
        'tau_min': (-tau, D*(1/(C-x)+1/(1+X+2*C)-2*C/l)),
        'tau_max': (1/(1-X)+1/(2+x+c)-2/L,0),
        'stationary_center': (tau/8,F('.002')),
        'collar_K_min': (F('.68'),kr),
        'collar_K_max': (kr,1),
        'collar_A': (1,ar),
        'collar_beta_error': (2*tau*(1+2*y)+tau*tau/4,F('.04')),
        'collar_beta_orientation': (tau*y*(1+y),1),
        'temporal': (A*A,F('3.96')/(D*D)),
        'exit_D': (0,d*d*y*F('.68')),
        'Ed_squared': (D*D*K/(4*l),1),
        'convexity_cross': (4*A*az,F('.846')),
        'convexity_L': (F('1.11'),F('1.3')-F('.846')**2/4),
        'sqrtK': (K,rootK**2),
        'Emax': (D*rootK/2+A*az,E),
        'trap_location': (2*C*E*rootK+D*kp/4,k*F('.61')),
        'trap_B': (B*B,F('.195')*F('.805')*k),
        'trap_sign': (shift,B),
        'sigma_min': (F('.16'),(B-shift)/L),
        'sigma_max': ((rootK/2+shift)/l,F('.60')),
        'time_min': (78,2*l/(D*rootK)-A),
        'time_max': (tmax,340),
        'polar_J': (F('.88'),F('.987')-2*A*E*(az+A*E)),
        'polar_N': (0,a*a/w1),
        'normal_rate': (rate*rate,F('1.11')/2),
        'bracket': (F('.000015'),2*rate*(d*B)**2),
        'time_expansion': (slow,rate/340),
        'G_expansion': (70,2*rate/(L*upper_sigma)),
        'Mino_expansion': (41,rate/upper_sigma),
        'normalized_time_Mino': (tmax/lower_sigma,speed),
        'normalized_time_G': (2*tmax/lower_sigma,2*speed),
        'weight_contraction': (7,8),
        'time_skew': (loss,slow/2),
        'Mino_skew': (speed*loss,20),
        'G_skew': (2*speed*loss,35),
        'radial_beta0': (F('.006'),d*k/L),
        'surface_gravity_min': (horizon,d*k/(2*L)),
        'surface_gravity_max': (K/(2*l),horizon_ratio),
        'horizon_Ed': (Ed*Ed,k/(4*L)),
        'trace_coefficient': (0,1-F(1,16)),
        'horizon_W_rate': (horizon_ratio-Ed,0),
        'horizon_j_rate': (2*(horizon_ratio-Ed),0),
        'horizon_scalar_rate': (horizon_ratio-Ed,0),
        'horizon_Q_growth': (eta/horizon,F(1,4)),
        'primal_radial_margin': (5,margin),
        'dual_radial_margin': (0,margin-5),
    }
    balls = dict(time_margin=slow/2-loss, Mino_margin=F(41,2)-speed*loss,
                 G_margin=35-2*speed*loss, radial_margin=margin,
                 sigma_margin=(B-shift)/L-F('.16'))
    return cases, balls


def includes(arb, target, key):
    a,b,e = arb
    x,y = target if isinstance(target,tuple) else (target,target)
    check(all(isinstance(q,(int,F)) for q in (x,y)), 'inexact target')
    check(a*F(2)**e <= x <= y <= b*F(2)**e, key)


def replay(row):
    cases, balls = targets()
    check(cases.keys()==row['inequalities'].keys() and balls.keys()==row['balls'].keys(), 'labels')
    for key,pair in cases.items():
        for arb,target in zip(row['inequalities'][key],pair,strict=True):
            includes(arb,target,key)
    for key,target in balls.items():
        includes(row['balls'][key],target,key)
    expected = {'A_ties','chart_38','future_adapted_70','future_transport_54',
                'off_shell_principal_20','past_adapted_70','past_transport_54',
                'time_scale_ties','upper_W_tie'}
    check(row['predicates'].keys()==expected,'predicates')
    failures = dict(wrong_shift='stationary shift',drop_Lorenz='Maxwell principal')
    for key in ('wrong_weight_order','wide_strip','low_order','reverse_damping',
                'weak_coupling','large_trace'):
        failures[key]='undecided inequality '+key
    for side in ('plus','minus'):
        for key,reason in dict(drop_stress='stress jet',drop_connection_1='current jet',
                               drop_connection_2='current jet',reverse_cross='current jet',
                               drop_trace_reversal='metric constraint',reverse_scalar_damping='scalar constraint',
                               freeze_boost='moving flag',equal_screen_weights='screen energy').items():
            failures[key+'_'+side]=reason
    check(row['rejected']==failures,'controls')


def three_lines_and_slack(n, d, alpha, beta, eta):
    """Integer and rational side conditions in the weighted inverse."""
    check(0 < beta and 2*beta <= alpha and alpha < F(1,10**7), "lines")
    check(0 < eta < min(F(1,10**6), beta/8), "weak line growth")
    check(n-4 >= 64+2, "low norm for the final product")
    check(n+2 <= d, "coefficient pullback")
    check(2*d + 2 <= 3*d and d >= 7, "data and real-order slack")
    check(F(6) - F(3,2) - F(2,10**6)/F('.003') > 0, "generator radial threshold")
    return 16*d*d+43*d+24


def test_loss():
    for alpha in (F(1,10**8),F(1,10**120)):
        beta, eta = alpha/2, alpha/32
        check(three_lines_and_slack(70, 72, alpha, beta, eta)+4 == 86068,
              "Sobolev order")
        for (n,d,b,e,reason) in [(69,72,beta,eta,"low norm for the final product"),
                                 (70,71,beta,eta,"coefficient pullback"),
                                 (70,72,alpha,eta,"lines"),
                                 (70,72,beta,beta,"weak line growth")]:
            try:
                three_lines_and_slack(n,d,alpha,b,e)
            except ValueError as exc:
                check(str(exc)==reason, "wrong ledger failure")
            else:
                raise RuntimeError("accepted "+reason)
    print("loss d=72, smooth data small in H^86068, eight perturbed applications rejected")


def iteration_slack():
    check(65*72 <= 86064 and F(11-64,3)<-15 and 4-20<-15, "first iteration")
    check(F(11-(6*10-1),3)==4-2*10, "Taylor smoothing exponent")
    check(F(4,3)*(10-8)>10-8, "arbitrary order bootstrap")
    print("N.1 smoothing and Taylor exponents pass")


def scalar_path():
    """Exact comparisons in P2, including the a=0 end of the continuation."""
    x,X,c,C,a=map(F, ".21 .22 1.01 1.03 .21".split())
    W=1+x+x*x+c*(1+x+c)
    W1=1+X+X*X+C*(1+X+C)+a*a
    Xi, E, B, k, K, kp, kpp=map(F,"1.013 .205 .423 .69 .77 1.17 .573".split())
    check((W,W1)==(F("3.4963"),F("3.63")), "scalar path W")
    check(1+a*a/W < Xi and a*Xi/(1+a*a)<E and 2*C*E<B, "axial frequency")
    check(1-2*a*Xi*E>F(".91"), "angular coercivity")
    check((1-X)*(2+x+c)/W1>k and (C-x)*(1+X+2*C)/W<K, "K variation")
    delta=C-1
    check((3*C+1)/W<kp and 2/W<kpp, "K derivatives")
    check(-2*k+2*delta*kp+delta**2*kpp/4 < -F("1.30"), "D concavity")
    check(4*E*B*delta < F("1.30")*F(".91"), "V concavity")
    check(B*B/k<F(".26") and F(".26")*77/23<F(".91"), "barrier")
    t=F(".8")
    check(1+t+t*t/2+t**3/6>F(50,23), "log comparison")
    check(F(".54")*F(".91")>F(".52")*(t-F(".27")) and F(".54")>B,
          "transfer contradiction")
    tau=F(".017")
    check(delta*(1/(C-x)+1/(1+X+2*C)-2*C)>-tau, "chart lower")
    check(1/(1-X)+1/(2+x+c)-2/(C*C+a*a)<0, "chart upper")
    check(tau/8<F(".003") and 2*tau*F("1.02")+tau*tau/4<F(".04"), "chart center")
    r, R=1-delta/100, C+delta/100
    check((r-X)*(r+1+x+c)/W1>F(".68") and (R-x)*(R+1+X+C)/W<1, "collar K")
    check(F(".225")>delta*F(".439")+a*F("1.007"), "double root")
    shift=2*C*F(".308")*F(".225")
    check((F(".329")-shift)/(C*C+a*a)>F(".16") and F(".439")+shift<F(".60"),
          "normalized trap")
    check(1/(delta*F(".439"))-a > 75, "trap time")
    print("V2 scalar transfer and continuation comparisons pass as exact fractions")


def main():
    iteration_slack()
    scalar_path()
    test_loss()
    doc=json.loads(Path(__file__).with_name('wave.json').read_text())
    for raw in doc['runs'][0]['stdout'][0].splitlines()[:2]:
        row=json.loads(raw)
        replay(row)
        # Each changed operand still obeys its inequality. It fails coverage.
        for key in ('charge_radius_sq','sigma_min','Mino_skew','primal_radial_margin'):
            damaged=deepcopy(row)
            damaged['inequalities'][key][0]=[0,0,0]
            try:
                replay(damaged)
            except ValueError as exc:
                check(str(exc)==key,'unexpected negative control')
            else:
                raise RuntimeError('accepted forged left endpoint '+key)
        print(row['bits'],'bits, 112 operands and five margins enclosed, four false enclosures rejected')


if __name__ == '__main__':
    main()
