"""Additional resolution test with the same cubic peak finder."""
from refine import write, run
write(20,2.5,'scratch/finer.txt',[10,20,40])
run('scratch/finer.txt',1/48)
