from deck import *
ed=[2,10,15,19,23,26,29,32,35,38,44,52,62,76,92,120,180,300,480,640,840]
def low():
    for i in [8,6,4,2,0]:
        for m in range(1,8):
            for l in range(last[m]+1,92,8):
                yield spans()[i][0],spans()[i+1][1],m,l,min(91,l+7)
if __name__=='__main__':
    write('wings',spans());write('wings',pairs(),'inc')
    write('rest',[(i,j,l,r)for i,j in reversed(spans())for l,r in zip(ed,ed[1:])])
    write('low',low())
