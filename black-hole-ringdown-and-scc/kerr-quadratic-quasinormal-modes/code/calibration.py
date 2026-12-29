"""Check quoted values using rational endpoints and high-precision reference differences."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
import csv, json
from pathlib import Path

def check(ok, *data):
    if not ok:
        raise ArithmeticError(*data)

def run():
    data = {Q(r['spin']):r for r in map(json.loads, Path('spins.jsonl').read_text().splitlines())}
    def bounds(a, key, j=2):
        return tuple(Q(x, 10**34) for x in data[a][key][j])
    check(bounds(Q('.999'), 'Y_total') == (Q('0.1059951538024702996665726746964725'),
                                             Q('0.1059951538024702996665726746964726')), 'upper spin')
    check(all(bounds(Q('-.12'),'Y_total')[0] > bounds(a,'Y_total')[1]
              for a in data if a<0 and a != Q('-.12')), 'negative maximum')
    rows = list(csv.DictReader(Path('independent/digitized.csv').read_text().splitlines()))
    coefficients = list(map(Q, '.137 -.00485 .0167 -.2604 .8975 -1.617 1.434 -.5063'.split()))
    errors = []
    for i, row in enumerate(rows):
        a = Q(row['chi'])
        f = sum(c*a**j for j,c in enumerate(coefficients))
        check(a==Q(i,20) and f==Q(row['TableII']), 'polynomial', a)
        for series, basis in [('blue','S'),('green','Y')]:
            for j,suffix,limit in [(2,'abs','7.4e-11'),(3,'arg','8.9e-11')]:
                value = Q(row[series+'_'+suffix])
                check(max(abs(value-x) for x in bounds(a,basis+'_dir',j)) < Q(limit), 'coordinate', a, series, suffix)
        y = bounds(a, 'Y_dir')
        s = bounds(a, 'S_dir')
        errors.append(max(abs(f/v-1) for v in y))
    check(len(rows)==20 and a==Q('.95') and f==Q('0.104572981581484375'), 'endpoint')
    check(max(errors[:-1]) < min(abs(f/v-1) for v in y), 'maximum')
    for num,den,digits in [((f,f),y,986573107),(s,y,920602870),((f,f),s,65368453)]:
        check(den[0]>0 and num[0]>0, 'quotient')
        interval = [num[0]/den[1],num[1]/den[0]]
        check([round((v-1)*100*10**9) for v in interval]==[digits,digits], 'percent', digits)
    print('PASS 20 rational fit values, both assignments after exchange, +0.986573107%, +0.920602870%, +0.065368453%')
    ref = json.loads(Path('independent/independent.jsonl').read_text().splitlines()[-1])
    check(D(ref['spin'])==D('.999999999999'), 'reference spin')
    fine = json.loads(Path('records/charts/12-112-22-52.jsonl').read_text())
    finite = json.loads(Path('records/finite/12-96-19-48.jsonl').read_text())
    with localcontext() as ctx:
        ctx.prec = 100
        delta = max(sum((D(x)-D(y))**2 for x,y in zip(ref[name],fine[name],strict=True)).sqrt()
                    for name in ('Y_dir','S_dir','Y_total','S_total'))
        check(delta<D('1.02e-27') and round(delta,31)==D('1.0134e-27'), 'chart difference',delta)
        l,u = finite['Y_total'][0]
        excess = (D(ref['Y_total'][0])*10**25-u)/(u-l)
        check(u==1022963589406079577647703 and u-l==1 and round(excess)==17679, 'finite box',excess)
        print(f'PASS maximum complex difference {delta:.10g}, excess {excess:.8f} finite widths')

if __name__ == '__main__':
    run()
