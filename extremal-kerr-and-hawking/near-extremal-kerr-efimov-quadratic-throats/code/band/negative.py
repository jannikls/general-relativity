
import re
from pathlib import Path
from verify_all import check_block
import sys
after=True
block=Path('evidence/studio.log').read_text().split('RUN release 256\n',1)[1].split('COMPLETE\n',1)[0]
check_block(block,'256')
changes=[
 ('cover','KERR_COVER 64','KERR_COVER 0'),
 ('gauge count','boxes 33','boxes 0'),
 ('same m','-292.6747487290598','292.6747487290598'),
 ('derivative','9.26e-38','9.26e+01'),
 ('phase','0.98453412854904','0.88453412854904'),
 ('mass anchor','35- 40+','35- 41+'),
 ('band width','4.43e-40','4.43e-37'),
 ('area width','1.65e-46','1.65e-44'),
 ('physical width','3.96e-30','3.96e-29'),
 ('ghost curvature','4.40e-6','4.40e-5'),
 ('thermal width','9.54e-76','1.10e-75')]
for tag,a,b in changes:
    assert block.count(a)==1,(tag,a)
    try:check_block(block.replace(a,b),'256')
    except ValueError as exc:
        assert after,(tag,exc)
        print('REJECT',tag,str(exc))
    else:
        assert not after,tag
        print('ACCEPT',tag)
