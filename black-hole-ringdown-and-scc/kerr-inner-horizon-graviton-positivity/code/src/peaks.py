from deck import *
def peak(m):
    return m,m,-275,275,40 if m<260 else 36,304 if m<290 else 416 if m<490 else 560 if m<780 else 720,36 if m<260 else 40,128,a,b,30 if m<260 else 27 if m<500 else 24
if __name__=='__main__':write('peaks',[peak(m)for m in range(165,721)])
