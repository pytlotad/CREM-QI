# Audit 1106: force1106.cpp = force1102.cpp + env MAS3 (1: Maslov phase of chi spread smoothly, -theta' / 2 with theta' the angle in the apsis frame, instead of the jumps -pi/2; the total per radial cycle stays -pi).
#   python3 -B mk1106.py OUT.cpp
import os, sys, subprocess
D = os.path.dirname(os.path.abspath(__file__)); subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1102', 'runs', 'mk1102.py'), sys.argv[1]], check=True); s = open(sys.argv[1]).read()
def rep(a, b):
    global s; assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
rep('- (apo ? M_PI / 2 : 0) - (k > 0 ? M_PI / 2 : 0);', '- (MAS3 ? thT / (2 * (1 + p_)) : (apo ? M_PI / 2 : 0) + (k > 0 ? M_PI / 2 : 0));')
rep('struct S { double r, th', 'static const bool MAS3 = std::getenv("MAS3") && std::atoi(std::getenv("MAS3"));\nstruct S { double r, th')
open(sys.argv[1], 'w').write(s)
