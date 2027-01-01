"""Reprint the short complex ball with separate, fixed component bounds."""
exec(open('src/match.py').read().replace('result.str(30)','result.str(65)').replace("print('PASS 12", """assert abs(result.real-B('.15312262696374359'))<B('2e-17')
 assert abs(result.imag+B('.010443911003069255'))<B('2.5e-17')
 print('component checks PASS. real center .15312262696374359 radius 2e-17. imaginary center -.010443911003069255 radius 2.5e-17')
 print('PASS 12"""))
