# Audit 1313, POST HOC (not a verdict): (a) closure with the spin sector alone, |dE - W_spin| / |dE|; (b) the conservative balance
# up to the periapsis, |W_spin_in + dU_in| / |W_spin_in| (dU = charge-dipole + dipole-dipole energies); (c) the charge-only part W_q.
import re, statistics as st
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1313/out/runs'
for b in (30,60):
    S=[{k:(float(v) if k!='out' else v) for k,v in kv(l).items()} for l in open(O+'/L_b%d/worksum.txt'%b)]
    sc=[d for d in S if d['out']=='Scattering']
    a=[abs(d['dE']-d['Wspin'])/abs(d['dE']) for d in sc]
    c=[abs(d['Wspin_in']+d['dUcd_in']+d['dUdd_in'])/abs(d['Wspin_in']) for d in sc]
    sw=[abs(d['Wspin_in']) for d in sc]; net=[abs(d['Wspin']) for d in sc]
    wq=[d['Wq'] for d in sc]; wqi=[d['Wq_in'] for d in sc]
    print('b=%d: n=%d  median |dE-Wspin|/|dE| %.3f | swing |Wspin_in| median %.4g eV, net |Wspin| median %.4g eV | defect at periapsis |Wspin_in+dU_in|/|Wspin_in| median %.4f (max %.4f) | Wq median %.4g eV (in %.4g)'%(
        b,len(sc),st.median(a),st.median(sw),st.median(net),st.median(c),max(c),st.median(wq),st.median(wqi)))
    bd=[d for d in S if d['out'] in ('Ortho-Positronium','Para-Positronium')]
    for d in bd: print('   %s: dE %+.3f  Wspin %+.3f  Wq %+.3f'%(d['out'],d['dE'],d['Wspin'],d['Wq']))
