from pathlib import Path
from experiment import base
def inputs(stage):
    assert stage=='angular'
    return {'sphere.cpp':Path('sphere.cpp').read_bytes(),'labels':(base/'low').read_bytes()+(base/'high').read_bytes()},'''clang++ $flags sphere.cpp -lflint -lgmp -o sphere
./sphere <labels'''
def controls():
    import experiment
    data=experiment.make()
    d=data.pop('dynamic.cpp')
    data['cut.hpp']=d[:d.rindex(b'int main(){')]
    data['stress.cpp']=(base/'stress.cpp').read_bytes().replace(b'8,13',b'9,14').replace(b'11,17',b'14,19')
    data['challenges.cpp']=Path('challenges.cpp').read_bytes()
    data['original.dat']=(base/'original.dat').read_bytes()
    data['formal.hpp']=Path('sphere.cpp').read_bytes().split(b'int main(){')[0]
    data['work.cpp']=Path('work.cpp').read_bytes()
    return data,'''for name in challenges stress work; do
    clang++ $flags "$name.cpp" -lflint -lgmp -o run
    cat low high >labels
    ./run <labels
done'''
def terminal():
    import experiment
    data=experiment.make()
    return {'bulk.cpp':data['bulk.cpp'],'curvature.hpp':data['curvature.hpp'],'enclose.hpp':data['enclose.hpp'],
            'boundary.cpp':Path('boundary.cpp').read_bytes()},'''clang++ $flags boundary.cpp -lflint -lgmp -o run
./run'''
