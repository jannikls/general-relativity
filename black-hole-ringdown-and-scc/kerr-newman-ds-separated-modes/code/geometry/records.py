"""Generate the numerical appendix directly from integer enclosure endpoints."""
from pathlib import Path
from fractions import Fraction as Q
import re,sys
root=Path(__file__).resolve().parents[1]
def rows(rel):
    return [s.split() for s in (root/rel).read_text().splitlines()]
def parse(s):
    l,r,k=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s).groups())
    if l>r:raise ValueError(s)
    return Q(l,10**k),Q(r,10**k)
def low(s,k):
    return parse(s)[0]*10**k//1
def high(s,k):
    return -((-parse(s)[1]*10**k)//1)
def interval(s,k):
    return r'\(['+str(low(s,k))+','+str(high(s,k))+r']\)'
def coordinates():
    r,a,slope,n=rows('r3/results/rate.txt')[0]
    if n!='1024' or parse(slope)[0]<=Q('.029'):raise ArithmeticError('rate test')
    for s in (r,a):
        if high(s,68)-low(s,68)!=1:raise ArithmeticError('root bracket')
    return str(low(a,68))
def make():
    modes=rows('r2/results/modes.txt')
    wedge=rows('r2/results/connect.txt')
    panels=rows('r3/coupled/results/branch.txt')
    if (len(modes),len(wedge),len(panels))!=(10,10,25):raise ValueError('table size')
    A=coordinates()
    text=r"""\clearpage
\section{Numerical enclosures}\label{app:records}

The spin comparison in Sec.~\ref{sec:orbit} uses the root on the positive sheet. For a more precise specification than the decimal in the text, define integers
\[
 A_1=@first,\qquad A_2=@second .
\]
Then \(A_*=10^{34}A_1+A_2\) satisfies \(A_*<10^{68}\aps<A_*+1\). These are the digits of the lower endpoint in \texttt{rate.txt}. The independent rational calculation gives the same prefix.

\subsection{Local coupled solutions}

Table~\ref{tab:roots} lists the ten local solutions in order of increasing spin. The identifiers preserve the original order in the files \texttt{modes.txt} and \texttt{connect.txt}, beginning at zero. Each interval shown is rounded outwards from the integer endpoint pair. A spin marked by a symbol uses its whole defining enclosure. In particular the row at \(a_2\) lies on the half-index line by construction.

\begin{table}[h]
\centering
\caption{\label{tab:roots}Joint roots with \(m=2\). The final column is a lower bound for the scaled modulus of the interior wedge in the step normalization of Sec.~\ref{sec:system}.}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rrccr@{}}
\toprule
Row & Spin & \(10^8\Re\omega\) & \(10^8\beta\) & \(10^9|I|\)\\
\midrule
""".replace('@first',A[:34]).replace('@second',A[34:])
    for j in sorted(range(10),key=lambda j:parse(modes[j][3])[0]):
        M=modes[j];i,det,W=wedge[j]
        assert int(i)==j and parse(det)[0]>Q('.161') and parse(W)[0]>Q('3e-7')
        a={0:r'a_2',7:r'\aps'}.get(j)
        if not a:
            v=high(M[3],25)
            k=(v+10**22//2)//10**22
            assert parse(M[3])[0]<=Q(k,1000)<=parse(M[3])[1]
            a=f'.{k:03d}'
        data=[str(j),r'\('+a+r'\)',interval(M[4],8),interval(M[8],8),str(low(W,9))]
        text+=' & '.join(data)+r'\\'+'\n'
    text+=r"""\bottomrule
\end{tabular*}
\end{table}

Only the last two rows in spin order are identified with the uniform branch by the common predictor. The local slope at the crossing belongs to a different continuation calculation. The high index at the smallest listed spin likewise provides information about a particular solution, leaving open which mode is least damped there.

For the branch panels, the dimensionless contraction and displacement columns are upper bounds. The index and slope columns enclose the entire real panel, including both ends. The direct intervals in Table~\ref{tab:panels} are wider than the final Bernstein bounds because the predictor and surface gravity are evaluated separately on each interval.
\clearpage
\subsection{The overlapping spin disks}

\begin{table}[h]
\centering
\caption{\label{tab:panels}Panel enclosures from \texttt{branch.txt}. Each center has real half-width \(20\) and complex radius \(22\) in the spin units of the second column. The last two columns bound the norms in \eqref{eq:panelcontract}.}
\small
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rrccrr@{}}
\toprule
\(j\) & \(10^6 a_j\) & \(10^9\beta\) & \(10^9\beta'\) & \(10^6 q\) & \(10^6 e_0\)\\
\midrule
"""
    for j,P in enumerate(panels):
        center=434020+40*j
        assert int(P[0])==j and parse(P[1])[0]<=Q(center,10**6)<=parse(P[1])[1]
        assert high(P[6],6)<3000 and high(P[7],6)<2000 and parse(P[8])[0]>1000
        data=[str(j),str(center),interval(P[2],9),interval(P[3],9),str(high(P[6],6)),str(high(P[7],6))]
        text+=' & '.join(data)+r'\\'+'\n'
        if j%5==4 and j<24:text+=r'\addlinespace[2pt]'+'\n'
    return text+r"""\bottomrule
\end{tabular*}
\end{table}
"""
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without Python optimization')
    sys.stdout.write(make())
