"""Index source displays, including custom TeX delimiters. Input arXiv TeX tree, no execution of TeX."""
import pathlib as p, re, hashlib, sys
pattern=re.compile(r'(?:\$\$|\\(?:begin\{(?:equation|eqnarray|align|gather|multline|displaymath)\*?\}|be[aq]?\b|ba\b|bg\b|bm\b|\[))(?P<body>.*?)(?:\$\$|\\(?:end\{(?:equation|eqnarray|align|gather|multline|displaymath)\*?\}|ee[aq]?\b|ea\b|eg\b|em\b|\]))',re.S)
for name in ('2605.03015/Arxiv_V2','2504.00920/main','2504.00920/EucAlt',
             '2504.00920/Reduction','2504.00920/dSpMqLorAlt'):
    if not p.Path(name+'.tex').is_file():
        raise FileNotFoundError(name+'.tex')
for ident,start in [('2605.03015',344),('2504.00920',142)]:
    folder=p.Path(ident)
    for path in sorted(folder.glob('*.tex')):
        name=path.stem
        data=path.read_text()
        data=re.sub(r'(?<!\\)%[^\n]*','',data)
        data=re.sub(r'\\begin\{comment\}.*?\\end\{comment\}',lambda m:'\n'*m.group().count('\n'),data,flags=re.S)
        for obj in pattern.finditer(data):
            i=data.count('\n',0,obj.start())+1
            j=data.count('\n',0,obj.end())+1
            if name in ('main','Arxiv_V2') and i<start:continue
            s=obj.group(1).strip()
            lab=','.join(re.findall(r'\\(?:la|label)\{([^{}]+)\}',s))
            if len(sys.argv)>1:
                if name!=sys.argv[1] or not int(sys.argv[2])<=i<=int(sys.argv[3]):continue
                s=re.sub(r'\\(?:la|label)\{[^{}]+\}|\\(?:left|right|qquad|quad|nonumber|notag|bigg?|Bigg?|mathrm|rm|text|mathcal|mathbf|hat|tilde|displaystyle|operatorname|cal)\b|\\[,!;: ]|\s+|&','',s)
                print(i,s.replace('\\frac','F').replace('\\','').replace('nabla','∇').replace('partial','∂').replace('alpha','α').replace('beta','β').replace('gamma','γ').replace('lambda','λ').replace('omega','ω').replace('delta','δ').replace('sigma','σ').replace('theta','θ').replace('Lambda','Λ').replace('epsilon','ε').replace('varphi','φ').replace('phi','φ').replace('mu','μ').replace('nu','ν'))
            else:print(ident,name,i,j,hashlib.sha256(obj.group().encode()).hexdigest(),lab or '-',sep='\t')
