"""Generate interval evaluation from straight-line symbolic expressions.
The order of binary operations is significant for enclosure widths.
"""
import ast,sys,re
from pathlib import Path
here=Path(__file__).resolve().parent
def read(name):
    lines=(here/(name+'.expr')).read_text().splitlines()
    result=dict(line.split(' = ',1) for line in lines)
    assert len(result)==len(lines)
    return result
def emit(src):
    node=ast.parse(src,mode='eval').body
    for v in ast.walk(node):
        if isinstance(v,ast.Constant): assert type(v.value)==int
        assert type(v).__name__ in ('Constant','Name','Load','Add','Sub','Mult','Div','Mod','BinOp','UnaryOp','USub','Call','Attribute','Subscript','BoolOp','And','Lt','Gt','Eq','Compare')
    class Printer(ast.NodeTransformer):
        def visit_Call(self,v):
            self.generic_visit(v)
            if isinstance(v.func,ast.Name) and v.func.id=='pick':
                c,a,b=map(ast.unparse,v.args)
                return ast.Name(id='('+c+'?'+a+':'+b+')',ctx=ast.Load())
            return v
    out=ast.unparse(Printer().visit(node))
    return out.replace(' and ','&&').replace(' ','').replace('--','- -')
def render(name):
    expr=read(name)
    template=(here/(name+'.in')).read_text()
    assert sorted(expr)==sorted(re.findall(r'@(\w+)@',template))
    for k,v in expr.items():
        template=template.replace('@'+k+'@',emit(v))
    assert '@' not in template
    return template
def main():
    for name in ('det','paths','rows','damping'):
        f=here.parent/('damping' if name=='damping' else 'modes')/(name+'.cpp')
        out=render(name)
        if '--write' in sys.argv:f.write_text(out)
        assert f.read_text()==out,name
        print('Generated',name,len(read(name)),'expressions')
if __name__=='__main__':main()
