"""Generate a local verifier twin with runtime guards against implicit binary floats."""
import ast,shutil
from pathlib import Path
src=Path('.')
out=Path('instrumented')
out.mkdir(exist_ok=True)
class Guard(ast.NodeTransformer):
    def visit_BinOp(self,node):
        self.generic_visit(node)
        if isinstance(node.op,(ast.Div,ast.Pow)):
            return ast.Call(func=ast.Name(id='_guard',ctx=ast.Load()),args=[node],keywords=[])
        return node
    def visit_AugAssign(self,node):
        assert not isinstance(node.op,(ast.Div,ast.Pow))
        return self.generic_visit(node)
for name in 'core models points chain samples scatter band cover bridge rectangle verify_all algebra'.split():
    f=name+'.py'
    root=Guard().visit(ast.parse((src/f).read_text()))
    root.body[0:0]=ast.parse('def _guard(t):\n    assert not isinstance(t,(complex,float)),type(t)\n    return t').body
    (out/f).write_text(ast.unparse(ast.fix_missing_locations(root)))
for pattern in ['path*.csv','vertical*.csv','ep.csv','bandpaths.csv']:
    for f in src.glob(pattern):shutil.copyfile(f,out/f.name)
