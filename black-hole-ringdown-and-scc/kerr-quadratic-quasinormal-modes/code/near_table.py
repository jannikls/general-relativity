"""Finite totals. Require identical rounding of the lower and upper endpoints."""
from pathlib import Path
from decimal import Decimal as D
import json
def rounded(pair):
    a,b=[format(D(t)/D(10**25),'.10f') for t in pair]
    if a!=b:raise ArithmeticError(pair)
    return a
if __name__=='__main__':
    print(r'''\begin{center}
\small
\begin{tabular}{rrrrrr}
\toprule
\(k\)&Elements&\(\Re T_Y\)&\(\Im T_Y\)&\(\Re T_S\)&\(\Im T_S\)\\
\midrule''')
    for k in range(4,13):
        v=json.loads(Path(__file__).with_name('records').joinpath(f'finite/{k}-96-19-48.jsonl').read_text())
        vals=[str(k),str(v['panels'])]+[rounded(t) for name in ('Y_total','S_total') for t in v[name]]
        print('&'.join('$'+z+'$' for z in vals)+r'\\')
    print(r'''\bottomrule
\end{tabular}
\end{center}''')
