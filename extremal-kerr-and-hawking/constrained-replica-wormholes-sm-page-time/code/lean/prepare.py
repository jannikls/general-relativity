from pathlib import Path
from mutations import test_cases, CHANGES
src=Path('Replica.lean').read_text()
Path('Attack.lean').write_text(test_cases(src)[0])
Path('Report.lean').write_text('import Replica\n'+''.join('#print axioms Replica.'+name+'\n' for name in CHANGES))
