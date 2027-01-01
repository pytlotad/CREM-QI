# Audit 1437: patch a COPY of modules/ (argv[1]); argv[2] = K1 or K2.
import sys
d, kind = sys.argv[1], sys.argv[2]
def sub(path, old, new, count=1):
    s = open(path).read(); assert s.count(old) == count, (path, old, s.count(old)); open(path, 'w').write(s.replace(old, new))
sub(d + '/physical_constants.hpp', 'inline constexpr double nuclearCutoff = 1.0e-14;\n',
    'inline constexpr double nuclearCutoff = 1.0e-14;\n'
    'inline double cut1437() { static const double v=[]{ const char* t=std::getenv("CREM1437_CUT_M"); return t?std::atof(t):nuclearCutoff; }(); return v; }\n')
sub(d + '/retarded_charge_kinematics.hpp', 'const double fieldDistance=std::max(distance,nuclearCutoff);', 'const double fieldDistance=std::max(distance,cut1437());')
sub(d + '/electrodynamics.hpp', '1.0e-4*separation(state),1.0e-3*nuclearCutoff)', '1.0e-4*separation(state),1.0e-3*cut1437())', 5)
if kind == 'K2':
    sub(d + '/electrodynamics.hpp', '?std::max(1.0,std::max(nuclearCutoff,softening)', '?std::max(1.0,std::max(cut1437(),softening)')
    sub(d + '/electrodynamics.hpp', 'Dual{std::max(nuclearCutoff,softening),0.0}/rawReference', 'Dual{std::max(cut1437(),softening),0.0}/rawReference')
print('patched', kind)
