"""Optional online provenance only. Read selected arXiv TeX from memory, never extract or run it."""
import hashlib,io,tarfile,urllib.request,re
from common import finish
targets={
 '2112.09444v2':{'ClocalExtKN':'3.47'},
 '2403.11823v2':{'el10':'4.45','el11':'4.46'},
 '2210.16230v2':{'holo8i':'B.16','holo8j':'B.17','ebh5':'4.22'},
 '2312.08909v2':{'eq:Cloc-TN':'4.32','eq:CT-def':'4.33','eq:CT-gen':'4.34'},
 '2009.05904v3':{'cubic':'33','Crit':'38','rho_app':'39'}}
def sha(b):return hashlib.sha256(b).hexdigest()
res={}
for version,labs in targets.items():
    src='https://arxiv.org/src/'+version
    with urllib.request.urlopen(src,timeout=45) as f:
        blob=f.read(32000000)
    assert len(blob)<32000000
    found={}
    with tarfile.open(fileobj=io.BytesIO(blob)) as tar:
        for member in tar:
            if not member.isfile() or not member.name.endswith('.tex'):continue
            assert member.size<5000000
            raw=tar.extractfile(member).read()
            txt=raw.decode('utf-8','replace')
            for label,number in labs.items():
                tag=r'\label{'+label+'}'
                if tag not in txt:continue
                assert label not in found and txt.count(tag)==1
                pos=txt.index(tag)
                window=txt[max(0,pos-260):pos+260]
                found[label]={'equation':number,'file':member.name,'tex_sha256':sha(raw),
                              'label_line':1+txt[:pos].count('\n'),'window_sha256':sha(window.encode())}
                needles={'cubic':r'x^3-24Q^2x^2+448aQ^4=0','Crit':r'\frac{a}{432\piQ^3}',
                    'rho_app':r'\frac{3}{8}-3.02\times10^{-4}\frac{a}{Q^2}+2.22\times10^{-4}\frac{a^2}{Q^4}'}
                if label in needles:
                    assert needles[label] in re.sub(r'\s','',window)
                    found[label]['whitespace_free_match']=needles[label]
    assert set(labs)==set(found)
    res[version]={'url':src,'labels':found}
    print(version,'OK')
finish('sources',res)
