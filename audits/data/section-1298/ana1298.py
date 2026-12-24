# audit 1298: probe increments new - old vs the preregistered values; switch = old; Lamb vs measurements
import filecmp
out=[]
def P(s): out.append(s); print(s)
def rd(f):
    v={}
    for l in open('out/'+f):
        t=l.split()
        if len(t)>=2:
            try: v[t[0]]=float(t[1])
            except ValueError: pass
    return v
pred={'H':(0.000286,-0.000143,2e-6),'Mu':(0.149268,-0.074634,2e-6),'mup':(13896.336,-6948.168,1e-3),'etau':(0.000603,-0.000301,2e-6)}
r1=True; r2=True; MHz_meV=4.135667696e-9*1e3
for t,(p12,p32,tol) in pred.items():
    o=rd(f'p1298_{t}_old.txt'); n=rd(f'p1298_{t}_new.txt')
    d12=n['F_2P1/2']-o['F_2P1/2']; d32=n['F_2P3/2']-o['F_2P3/2']
    dS=max(abs(n[k]-o[k]) for k in o if k.startswith('F_') and k.endswith('S'))
    ok=abs(d12-p12)<=tol and abs(d32-p32)<=tol and dS==0.0; r1&=ok
    same=filecmp.cmp(f'out/p1298_{t}_old.txt',f'out/p1298_{t}_off.txt',shallow=False); r2&=same
    P(f"{t}: d2P1/2 {d12:+.6f} (pred {p12:+.6f}), d2P3/2 {d32:+.6f} (pred {p32:+.6f}) MHz; S max |d| {dS:.1e}; off = old {same}"
      +(f"  [{d12*MHz_meV:+.6f} / {d32*MHz_meV:+.6f} meV]" if t=='mup' else ""))
P(f"R1: {'TAK' if r1 else 'NIE'}   R2: {'TAK' if r2 else 'NIE'}")
# R5
o=rd('p1298_H_old.txt'); n=rd('p1298_H_new.txt')
for lab,v in (('old',o),('new',n)):
    L=v['F_2S']-v['F_2P1/2']; ps=v['F_2P3/2']-v['F_2S']; fs=v['F_2P3/2']-v['F_2P1/2']
    P(f"H {lab}: F-level Lamb(no centroid offset) 2S-2P1/2 {L:.6f}, 2P3/2-2S {ps:.6f}, 2P3/2-2P1/2 {fs:.6f} MHz")
dL=(n['F_2S']-n['F_2P1/2'])-(o['F_2S']-o['F_2P1/2']); dP=(n['F_2P3/2']-n['F_2S'])-(o['F_2P3/2']-o['F_2S'])
Lnew=1057.8344+dL     # 1030 engine Lamb 1057.8344 MHz (probe 1030 / ana 1046), plus the increment
P(f"H Lamb engine 1057.8344 {dL*1e3:+.3f} kHz -> {Lnew:.5f} MHz = {299792458/(Lnew*1e6)*1e3:.4f} mm = {Lnew*MHz_meV*1e3:.6f} ueV;"
  f" vs Bezginov 1057.8298(32) {(Lnew-1057.8298)*1e3:+.2f} kHz = {(Lnew-1057.8298)/0.0032:+.2f} sigma; vs YPP 1057.83412 {(Lnew-1057.83412)*1e3:+.2f} kHz")
P(f"H 2P3/2 - 2S1/2: engine 9911.2104 {dP*1e3:+.3f} kHz -> {9911.2104+dP:.4f} MHz vs Hagley-Pipkin 9911.200(12): {(9911.2104+dP-9911.2)/0.012:+.2f} sigma")
P(f"H 2P3/2 - 2P1/2 (validation row, engine 1030 10969.0448): {10969.0448+(dP+dL)*1:.5f} MHz (table 10969.044 +- 0.0005)")
om=rd('p1298_mup_old.txt'); nm=rd('p1298_mup_new.txt')
Lm=(201.3207+((nm['F_2P1/2']-nm['F_2S'])-(om['F_2P1/2']-om['F_2S']))*MHz_meV)
P(f"mu- p Lamb E(2P1/2)-E(2S1/2): 201.3207 -> {Lm:.4f} meV = {Lm/MHz_meV:.0f} MHz = {299792458/(Lm/MHz_meV*1e6)*1e6:.4f} um vs 202.3706(23): {Lm-202.3706:+.4f} meV")
fsm=(nm['F_2P3/2']-nm['F_2P1/2'])*MHz_meV
P(f"mu- p 2P3/2 - 2P1/2: {fsm:.6f} meV (was {(om['F_2P3/2']-om['F_2P1/2'])*MHz_meV:.6f})")
r5=abs(Lnew-1057.8298)/0.0032<1.44 and abs(9911.2104+dP-9911.2)/0.012<=1
P(f"R5: {'TAK' if r5 else 'NIE'}")
open('out/ana1298.txt','w').write('\n'.join(out)+'\n')
