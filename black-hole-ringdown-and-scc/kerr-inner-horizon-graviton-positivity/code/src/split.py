from deck import *
chunks=[('west',0,420),('east',420,800),('north',800,1200),('south',1200,1536)]
if __name__=='__main__':
    for name,i,j in chunks:write(name,field()[i:j])
if __name__=='__main__':
    from peaks import peak
    write('summit',[peak(m)for m in range(558,721)])
