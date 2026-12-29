"""Re-extract all 20 coordinates in both panels of the unmodified v3 PDF."""
import csv,hashlib,io,re,sys,zlib
from itertools import accumulate
from pathlib import Path
from decimal import Decimal as D,getcontext
getcontext().prec=54
def extract(pdf):
    data=Path(pdf).read_bytes()
    if hashlib.sha256(data).hexdigest()!='6878ea900f720003f5081e44a6624893c7f6a7b423da71e36734cd37417150e8':
        raise ValueError('v3 PDF digest')
    def coords(token):
        for m in re.finditer(rb'\bstream\r?\n',data):
            try: s=zlib.decompress(data[m.end():]).decode('latin1')
            except zlib.error:continue
            if token not in s:continue
            w=' '.join(s.split())
            out=[]
            for j,(color,label) in enumerate([('0.1215686275 0.4666666667 0.7058823529','spherical'),('0 0.5019607843 0','spheroidal')]):
                marker='/M'+str(j)+' Do'
                if color+' rg' not in w[:w.index(marker)][-160:] or color+' rg' not in w[:w.index('('+label+') Tj')][-880:]:
                    raise ValueError('color/legend')
                xy=re.findall(r'1 0 0 1 ([-\d.]+) ([-\d.]+) cm '+marker,w)
                if len(xy)!=20 or len(set(a for a,b in xy[1:]))!=1: raise ValueError('grid')
                out.append(list(accumulate(D(v) for _,v in xy)))
            return out
        raise ValueError('no panel')
    amp=coords('77.441973313 280.0665013248')
    ph=coords('81.4617198202 53.3154027864')
    lines=['spin,blue_abs,blue_arg,green_abs,green_arg']
    for k in range(20):
        row=[str(D(k)/20)]
        for j in range(2):
            row.append(format(D('.105')+D('.03')*(amp[j][k]-D('63.114486'))/D('202.931622'),'.12f'))
            row.append(format(D('.08')*(ph[j][k]-D('262.994185'))/D('200.774668'),'.12f'))
        lines.append(','.join(row))
    return '\n'.join(lines)+'\n'
def residuals(rows):
    result=[]
    for p in csv.DictReader(open('fig3.csv')):
        a=p['spin']
        row=rows[a]
        def distance(c,b,j):
            x=D(p[c+('_abs' if j==2 else '_arg')])
            return max(abs(x-D(y)/10**34) for y in row[b+'_dir'][j])
        result.append((a,*[max(distance(c,b,j) for c,b in zip(['blue','green'],bases)) for bases in ['SY','YS'] for j in (2,3)]))
    return result
if __name__=='__main__':print(extract(sys.argv[1]),end='')
