import re
def pages(n):
 for j,page in enumerate(open('work/'+n+'.xml').read().split('<page ')[1:]):
  w=[(v,float(x),float(y)) for x,y,v in re.findall(r'<word xMin="(.*?)" yMin="(.*?)" .*?>(.*?)</word>',page)]
  t=[r for r in w if str(r[0]).startswith('GW') and r[1]<110]
  if len(t)<4:continue
  yield j+1,w,t
import csv,sys
def main():
 rows=[]
 for n in ('2111.03606','2508.18082'):
  for j,w,t in pages(n):
   if (n,j) not in [('2111.03606',29),('2508.18082',21),('2508.18082',22)]:continue
   for event,x,y in sorted(t,key=lambda p:p[2]):
    old=j==29
    if old:
     time=[v for v,xx,yy in w if 97<xx<110 and abs(yy-y)<.5 and re.fullmatch(r'\d{6}',v)]
     if not time: continue
     event+='_'+time[0]
    assert re.fullmatch('GW[0-9]{6}_[0-9]{6}',event),event
    row=[event,n,j]
    for xx in ([233,273,436,479] if old else [272,333,565,625]):
     cells=sorted([(round(yy-y,2),v) for v,x0,yy in w if abs(x0-xx)<(19 if old else 23) and abs(yy-y)<4.95 and v!='+'])
     if len(cells)!=3:
      raise ValueError((event,xx,cells))
     up,mid,lo=[c[1].lstrip('−+') for c in cells]
     assert all(re.fullmatch(r'[0-9]+(?:\.[0-9]+)?',z) for z in [mid,lo,up]),cells
     row+=[mid,lo,up]
    rows.append(row)
 out=csv.writer(sys.stdout);out.writerow(['event','arxiv','pdf_page']+[k+s for k in ('m1','m2','Mf','chif') for s in ('','_minus','_plus')]);out.writerows(rows)
if __name__=='__main__':main()
