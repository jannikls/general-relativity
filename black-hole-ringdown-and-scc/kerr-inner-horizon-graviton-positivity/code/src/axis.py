from deck import *
def split_axis():
    edges=[0,145,220,260,290]
    for l in [4,5]:
        for x,y in zip(edges,edges[1:]):
            yield 0,l,x,y,72,168,16,168,a,b,28
if __name__=='__main__':write('axis',split_axis())
