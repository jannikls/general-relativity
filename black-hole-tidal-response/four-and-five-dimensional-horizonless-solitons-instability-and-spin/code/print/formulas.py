"""Cross-check the digits of the displayed formulae in reading order."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
from pathlib import Path
import re,sys
P=Path(sys.argv[1])
raw=(P/'raw.txt').read_text()
s=(P/'manuscript.tex').read_text()
source_text=s
rate=re.search(r'\\newcommand\{\\ratem\}\{([.0-9]+)\}',s)[1]
s=s.replace(r'\ratem',rate)
s=re.sub(r'\\label\{[^}]+\}', '',s)
s=re.sub(r'\\text\{[^}]*~?\\ref\{[^}]+\}\}', '',s)
dig=lambda x:''.join(re.findall(r'[0-9]',x))
start=0
total=0
for roman,part in zip('I II III IV V VI VII VIII IX X XI XII'.split(),s.split(r'\section{')[1:],strict=True):
    n=0
    for env,body in re.findall(r'\\begin\{(align|equation)\}(.*?)\\end\{\1\}',part,re.S):
        if env=='align':
            body=body.replace(r'\nonumber\\','')
            pieces=body.split(r'\\')
        else: pieces=[body]
        for piece in pieces:
            n+=1
            label='('+roman+'.'+str(n)+')'
            # PDF text operators emit upper limits and superscripts first.
            piece=re.sub(r'(_(?:\d|\{i=1\}))(\^(?:\d|\{-1\}))',r'\2\1',piece)
            digits=dig(piece)
            if label=='(II.5)':
                assert r'\ref{th:komar}' in source_text and 'Theorem 1 (One-ended' in raw
                digits+='1'
            pos=[m.start()+start for m in re.finditer(re.escape(label),raw[start:])]
            assert pos,label
            def prev(i):
                return dig(raw[start:i])[-len(digits):] if digits else ''
            ix=next((x for x in pos if prev(x)==digits),pos[0])
            assert prev(ix)==digits,(label,digits,prev(ix))
            print('display',label,'digits',digits or 'none','matched',ix)
            start=ix+len(label)
            total+=1
assert total==130
print('PASS',total,'numbered displays')
