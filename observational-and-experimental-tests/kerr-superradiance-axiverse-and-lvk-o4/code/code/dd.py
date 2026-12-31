from scout import *
with open('dd_edges.csv','w') as fe,open('fourth.csv','w') as fs:
    E=csv.writer(fe);S=csv.writer(fs)
    E.writerow('id m threshold cf_low cf_high cf_peak_alpha cf_peak_wI det_low det_high det_peak_alpha det_peak_wI'.split())
    S.writerow('id m label alpha nuR nuI'.split())
    for d in csv.DictReader(open('dd.csv')):
        for m in range(1,5):
            e,rs=scan(d,m);E.writerow(e);S.writerows(rs)
