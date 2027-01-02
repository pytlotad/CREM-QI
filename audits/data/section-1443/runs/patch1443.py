# Audit 1443: patch a COPY of modules/ (argv[1]): full Ps magnetic-dipole (loop) sector when X1443 is set.
import sys
p = sys.argv[1] + '/electrodynamics.hpp'
L = open(p).read().split('\n')
def sub(n, old, new):
    assert old in L[n - 1], (n, L[n - 1]); L[n - 1] = L[n - 1].replace(old, new, 1)
sub(3517, 'inline double magneticDipoleRadius() {',
    'inline bool x1443() { static const bool v=std::getenv("X1443")!=nullptr; return v; }\ninline double magneticDipoleRadius() {')
sub(3519, 'if(!(floor>0.0)) return 0.0;', 'if(!(floor>0.0)&&!x1443()) return 0.0;')
sub(3658, 'if(const double floor=separationFloor(); floor>0.0) {', 'if(const double floor=separationFloor(); floor>0.0||x1443()) {')
sub(3697, 'if(const double floor=separationFloor(); floor>0.0) {', 'if(const double floor=separationFloor(); floor>0.0||x1443()) {')
sub(3830, 'if(modelFloor>0.0)', 'if(modelFloor>0.0||x1443())')
sub(3934, 'if(const double floor=separationFloor(); floor>0.0)', 'if(const double floor=separationFloor(); floor>0.0||x1443())')
sub(3950, 'if(!(floor>0.0))', 'if(!(floor>0.0)&&!x1443())')
sub(4521, 'const double radialFactor = floor > 0.0', 'const double radialFactor = (floor > 0.0 || x1443())')
sub(5101, 'bool poleSectorActive=analyticPoleRate&&separationFloor()>0.0', 'bool poleSectorActive=analyticPoleRate&&(separationFloor()>0.0||x1443())')
open(p, 'w').write('\n'.join(L)); print('patched 9')
