"""Parse generated C++ arithmetic independently and compare operator trees.

Restricted grammar: names, decimal integers, calls and members, indexing,
unary minus, ordered binary expressions, conjunction, ternary. Operands
are never reassociated or commuted. This checks syntax, not C++ overloads.
"""
import re,ast
from functools import reduce
from generate import read,emit,here
prec={'?':1,'&&':2,'==':3,'<':4,'>':4,'+':5,'-':5,'*':6,'/':6,'%':6}
def parse(raw):
    tokens=re.findall(r'[a-zA-Z_]\w*|\d+|==|&&|--|\+\+|[^\s]',raw)
    tokens.append('')
    i=0
    def take(match=None):
        nonlocal i
        t=tokens[i]
        assert match is None or t==match,(raw,t,match)
        i+=1
        return t
    def expr(minimum=1):
        a=take()
        if a=='(':a=expr();take(')')
        elif a=='-':a=('neg',expr(7))
        else:assert re.fullmatch(r'\w+',a),(a,raw)
        while True:
            op=tokens[i]
            if op=='.':take();a=('.',a,take())
            elif op=='[':take();a=('[]',a,expr());take(']')
            elif op=='(':
                take()
                args=[]
                if tokens[i]!=')':
                    args.append(expr())
                    while tokens[i]==',':take();args.append(expr())
                take(')')
                a=('call',a,*args)
            elif prec.get(op,0)<minimum:break
            elif op=='?':
                take();b=expr();take(':');a=('?',a,b,expr())
            else:
                take();a=(op,a,expr(prec[op]+1))
        return a
    tree=expr()
    assert tokens[i]=='',raw
    return tree
def spec(e):
    if isinstance(e,ast.Name):return e.id
    if isinstance(e,ast.Constant):return str(e.value)
    if isinstance(e,ast.Attribute):return ('.',spec(e.value),e.attr)
    if isinstance(e,ast.Subscript):return ('[]',spec(e.value),spec(e.slice))
    if isinstance(e,ast.Call):
        args=[spec(x) for x in e.args]
        f=spec(e.func)
        return ('?',*args) if f=='pick' else ('call',f,*args)
    if isinstance(e,ast.UnaryOp):return ('neg',spec(e.operand))
    if isinstance(e,ast.BoolOp):return reduce(lambda a,b:('&&',a,b),map(spec,e.values))
    if isinstance(e,ast.Compare):
        assert len(e.ops)==1
        return ({ast.Gt:'>',ast.Lt:'<',ast.Eq:'=='}[type(e.ops[0])],spec(e.left),spec(e.comparators[0]))
    return ({ast.Add:'+',ast.Sub:'-',ast.Mult:'*',ast.Div:'/',ast.Mod:'%'}[type(e.op)],spec(e.left),spec(e.right))
count=0
for name in ['paths','det','rows','damping']:
    for line in (here/(name+'.in')).read_text().splitlines():
        assert '@' not in line.partition('//')[2]
    for k,v in read(name).items():
        a=spec(ast.parse(v,mode='eval').body)
        b=parse(emit(v))
        assert a==b,(k,v,a,b)
        count+=1
assert count==394
for a,b in [('x*(y/z)','x*y/z'),('u+v*w','(u+v)*w'),('x?y:z','x?z:y')]:
    assert parse(a)!=parse(b)
print(count,'operator trees matched. Three altered trees distinguished.')
