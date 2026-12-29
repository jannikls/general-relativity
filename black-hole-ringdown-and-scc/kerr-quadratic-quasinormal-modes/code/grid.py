"""Generate the signed-spin appendix with rounding checked at both interval endpoints."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import json
getcontext().prec=60
def rounded(pair):
    low,high=[format(D(t)/D(10**34),'.7f') for t in pair]
    if low!=high:raise ArithmeticError('rounding ambiguity')
    return low
def grid():
    v=list(map(json.loads,Path(__file__).with_name('spins.jsonl').read_text().splitlines()))
    if len(v)!=96:raise ValueError('grid length')
    print(r'''\clearpage
\section{Signed-spin amplitude and phase table}\label{sec:grid}
The two panels list all 96 spins in increasing order. Magnitudes and principal phases in radians are rounded to seven decimal places. Both endpoints of each interval round to the same entry.''')
    for j in range(2):
        if j:print(r'''\clearpage
\noindent\textit{Signed-spin amplitude and phase table, continued.}''')
        print(r'''\begin{center}
\footnotesize
\renewcommand{\arraystretch}{0.83}
\setlength{\tabcolsep}{3.2pt}
\begin{tabular}{rrrrrrrrr}
\toprule
&\multicolumn{4}{c}{Spherical}&\multicolumn{4}{c}{Spheroidal}\\
\cmidrule(lr){2-5}\cmidrule(lr){6-9}
\(a\)&\(|D_Y|\)&\(\arg D_Y\)&\(|T_Y|\)&\(\arg T_Y\)&\(|D_S|\)&\(\arg D_S\)&\(|T_S|\)&\(\arg T_S\)\\
\midrule''')
        for i,row in enumerate(v[0 if j==0 else 50:50 if j==0 else 96]):
            if i and i%8==0:print(r'\addlinespace[2pt]')
            vals=[format(D(row['spin']),'.3f')]+[rounded(row[t][k]) for t in ('Y_dir','Y_total','S_dir','S_total') for k in (2,3)]
            print('&'.join('$'+z+'$' for z in vals)+r'\\')
        print(r'''\bottomrule
\end{tabular}
\end{center}''')
if __name__=='__main__':grid()
