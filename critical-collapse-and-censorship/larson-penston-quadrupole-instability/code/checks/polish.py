"""Refinement sweep. Increase Taylor order during secant iteration."""
from trials import jobs
from pathlib import Path
src=Path('focused.cpp').read_text()
src=src.replace('R a=residual(p,x),b=residual(p,y);','int top=N; N=90; R a=residual(p,x),b=residual(p,y);')
src=src.replace('x=y;y=z;a=b;b=residual(p,y);','''N=min(top, j<2?90:j==2?140:j==3?200:top);
        if(N==top)worst_tail=0;
        x=y;y=z;a=b;b=residual(p,y);''')
Path('polished.cpp').write_text(src)
Path('polished.trials').write_text(''.join(f'{i} {p[0]} 282 s 7\n' for i,p in enumerate(list(jobs())[21:])))
