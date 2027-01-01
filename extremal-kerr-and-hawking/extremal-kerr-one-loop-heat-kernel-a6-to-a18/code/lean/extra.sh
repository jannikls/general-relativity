set -euo pipefail
python3 -c 'if not __debug__: raise SystemExit("Disable optimized Python before verification")'
source env.sh
python3 - <<'PY'
from pathlib import Path
src=Path('Implications.lean').read_text()
cases=[('matter_value','-20.252','-20.251'),('matter_box','0.065','0.064'),
       ('changes_grav','45*c','44*c'),('regulator_gap','51/4000','50/4000')]
positive='import Implications\n'+'namespace Extra\nopen KerrHeat\n'
bad=positive
for key,old,new in cases:
 body='theorem '+key+' '+src.split('theorem '+key+' ')[1].split('\n\n')[0]
 if body.count(old)!=1: raise ValueError(key)
 positive+=body+'\n'
 bad+=body.replace(old,new)+'\n'
for k in ('scalar','weyl','photon'):
 line=next(l for l in Path('Series.lean').read_text().splitlines() if l.startswith('theorem '+k+'_6_q '))
 positive+=line+'\n';bad+=line.replace('= (0)','= (1)')+'\n'
Path('Good.lean').write_text(positive+'end Extra\n')
Path('Bad.lean').write_text(bad+'end Extra\n')
PY
"$lean" -j2 -o Laws.olean Laws.lean
"${lean}" -j2 -o Implications.olean Implications.lean
"$lean" -j2 Good.lean
echo 'positive 7 OK'
cat -n Bad.lean
rc=0
"$lean" -j2 Bad.lean > neg 2>&1 || rc=$?
cat neg
test "$rc" = 1
test "$(grep 'error:' neg | cut -d: -f2 | sort -u | wc -l)" = 7
grep -E '^Bad\.lean:[0-9]+:[0-9]+: error: (unsolved goals|linarith failed|Tactic .decide.)' neg > ../logs/extra.log
test "$(cut -d: -f2 ../logs/extra.log | sort -nu | paste -sd, -)" = "4,8,9,10,11,12,13"
