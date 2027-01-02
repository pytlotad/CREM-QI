# Audit 1441: patch a COPY of modules/ (argv[1]): magneticDipoleRadius() switch X1441 (unset / loop / zero).
import sys
d = sys.argv[1]
p = d + '/electrodynamics.hpp'; s = open(p).read()
old = '    if(!(floor>0.0)) return 0.0;\n'
assert s.count(old) == 1, s.count(old)
new = ('    static const int x1441=[]{ const char* t=std::getenv("X1441"); if(!t) return 0; return t[0]==\'l\'?1:(t[0]==\'z\'?2:0); }();\n'
       '    if(x1441==2) return 0.0;\n'
       '    if(x1441!=1&&!(floor>0.0)) return 0.0;\n')
open(p, 'w').write(s.replace(old, new)); print('patched')
