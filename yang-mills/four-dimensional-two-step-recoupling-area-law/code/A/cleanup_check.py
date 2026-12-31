import re,subprocess
from pathlib import Path
for h in ['nodeB','nodeC','leanhost','nodeA']:
 dirs=set()
 for p in Path('logs').iterdir():
  if p.is_file():
   s=p.read_text()
   if s.startswith(h+' ') or 'cleaned '+h+' ' in s:dirs.update(re.findall(r'/tmp/(?:rclip|latticecut)\.[A-Za-z0-9]{10}',s))
 assert dirs
 cmd='set -e; for d in '+' '.join(sorted(dirs))+'; do test ! -e "$d"; done; echo OK'
 assert subprocess.check_output(['ssh',h,cmd],text=True).strip()=='OK'
 print(h,len(dirs),'absent',*sorted(dirs))
