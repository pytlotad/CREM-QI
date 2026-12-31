# Audit 1417: EM-field ledger of the 1325 (base, SAVG return) and 1404 (field account LLACC) runs from their FEM columns (audit 921).
# Offline, archived data only.  Usage: LC_ALL=C python3 -B ana1417.py  (extracts 16 run files to the scratch dir X below).
import os, math, subprocess, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__))
X = '/tmp/claude-1000/s/069245006898/scratchpad/x1417'
A1325H = os.path.join(HERE, '..', 'section-1325', 'runs', 'runs1325_H.tar.xz')
A1325P = os.path.join(HERE, '..', 'section-1325', 'runs', 'runs1325_Ps.tar.xz')
A1404 = os.path.join(HERE, '..', 'section-1404', 'runs', 'runs1404.tar.xz')
CH = ['H_F0', 'H_F1', 'Ps_p', 'Ps_o']
CHN = {'H_F0': 'wodor F=0', 'H_F1': 'wodor F=1', 'Ps_p': 'p-Ps', 'Ps_o': 'o-Ps'}
RUNS = []   # (variant, state, channel, archive, member)
for ch in CH:
    arch = A1325H if ch.startswith('H') else A1325P
    RUNS += [('baza', '1S', ch, arch, 'runs/R_' + ch), ('baza', '2P', ch, arch, 'runs/A_' + ch),
             ('konto', '1S', ch, A1404, 'runs/S1_' + ch), ('konto', '2P', ch, A1404, 'runs/P2_' + ch)]
HA_MHZ = 6.579683920502e9; HA_UEV = 27.211386245988e6; AU_S = 2.418884326585747e-17
TAU2P = 1.600e-9   # Bickel, Goodman 1966 (hydrogen 2P, measured)
TAU2P_PS_TH = 3.19e-9   # Ps 2P: theory, not a reference

def extract():
    os.makedirs(X, exist_ok=True)
    for arch in (A1325H, A1325P, A1404):
        mem = [m + e for (_, _, _, a, m) in RUNS if a == arch for e in ('.txt', '.err')]
        mem = sorted(set(mem)); dirs = ('1404' if arch == A1404 else '1325')
        d = os.path.join(X, dirs); os.makedirs(d, exist_ok=True)
        subprocess.run(['tar', '-xJf', arch, '-C', d] + mem, check=True)

def load(path):
    hdr = None; rows = []; meta = {}; end = False; stop = False
    for l in open(path):
        if l.startswith('# 871 '):
            w = l.split()
            for key in ('M1', 'M2', 'TEND', 'C'):
                meta[key] = float(w[w.index(key) + 1])
        elif l.startswith('# k t J_tot'): hdr = l[2:].split()
        elif l.startswith('# END'): end = True
        elif l.startswith('# STOP'): stop = True
        elif l.startswith('#') or not l.strip(): continue
        else: rows.append([float(z) for z in l.split()])
    return hdr, rows, meta, end, stop

def analyse(var, state, ch, arch, mem):
    d = os.path.join(X, '1404' if arch == A1404 else '1325')
    hdr, rows, meta, end, stop = load(os.path.join(d, mem + '.txt'))
    err = os.path.getsize(os.path.join(d, mem + '.err'))
    need = ['t', 'E', 'rmin', 'rmax', 'Wg', 'Wrr', 'WE', 'WB', 'WX', 'WL', 'WS', 'Wp', 'Wc', 'Kev']
    ix = {n: hdr.index(n) for n in need if hdr and n in hdr}
    T2 = meta['TEND'] / 2
    win = [r for r in rows if len(r) == len(hdr) and r[ix['t']] >= T2] if len(ix) == len(need) else []
    k1 = end and not stop and len(ix) == len(need) and len(win) >= 101
    out = {'var': var, 'state': state, 'ch': ch, 'k1': k1, 'n': len(win) - 1, 'err': err, 'end': end, 'stop': stop}
    if not k1: return out
    g = lambda r, n: r[ix[n]]
    mu = meta['M1'] * meta['M2'] / (meta['M1'] + meta['M2'])
    U = [g(r, 'E') - g(r, 'Kev') for r in win]
    WEM = [g(r, 'WE') + g(r, 'WB') + g(r, 'WX') + g(r, 'WL') for r in win[1:]]
    WN = [g(r, 'WS') + g(r, 'Wg') for r in win[1:]]
    WL = [g(r, 'WL') for r in win[1:]]
    dK = g(win[-1], 'Kev') - g(win[0], 'Kev'); dU = U[-1] - U[0]
    sWEM = sum(WEM); sWN = sum(WN); PLL = -sum(WL)
    res = dK - (sWEM + sWN)
    Q = -sWEM - dU
    q = [-WEM[i] - (U[i + 1] - U[i]) for i in range(len(WEM))]
    fpos = sum(1 for z in q if z > 0) / len(q)
    Tw = g(win[-1], 't') - g(win[0], 't')
    sw = st.median([1 / g(r, 'rmin') - 1 / g(r, 'rmax') for r in win[1:]])
    Eg = 0.375 * mu
    Emean = st.mean(g(r, 'E') for r in win)
    clip = sum(g(r, 'Wp') + g(r, 'Wc') - g(r, 'Wg') for r in win[1:])
    out.update(mu=mu, dK=dK, dU=dU, sWEM=sWEM, sWN=sWN, PLL=PLL, res=res, k2=abs(res) <= 1e-2 * PLL, Q=Q, fpos=fpos, Tw=Tw,
               P=Q / Tw, ret=1 - Q / PLL, swing=sw, Eg=Eg, Emean=Emean, qcyc=Q / (len(win) - 1), clip=clip,
               tau=(Eg / (Q / Tw)) * AU_S if Q > 0 else float('nan'))
    out['a'] = out['k2'] and Q > 0 and fpos >= 0.99
    return out

def main():
    extract()
    R = [analyse(*r) for r in RUNS]
    yn = lambda b: 'TAK' if b else 'NIE'
    print('Audyt 1417 -- bilans pola EM z kolumn FEM (okno: t >= TEND/2).  Energie w Ha; czasy w j.a. i ns.')
    print('K1 (dane):')
    for o in R:
        print('  %-5s %s %-10s END %s STOP %s .err %d B obiegow w oknie %d -> %s' % (o['var'], o['state'], CHN[o['ch']], o['end'], o['stop'], o['err'], o['n'], yn(o['k1'])))
    print('K1: %s' % yn(all(o['k1'] for o in R)))
    print('K2 (domkniecie: |dK - (sum W_EM + sum W_N)| <= 1e-2 P_LL):')
    for o in R:
        if not o['k1']: print('  %-5s %s %-10s NIEROZSTRZYGNIETE (K1)' % (o['var'], o['state'], CHN[o['ch']])); continue
        print('  %-5s %s %-10s dK %+.6e  W_EM %+.6e  W_N %+.6e  reszta %+.3e = %.2e P_LL -> %s   (Wp+Wc-Wg %+.3e)' %
              (o['var'], o['state'], CHN[o['ch']], o['dK'], o['sWEM'], o['sWN'], o['res'], abs(o['res']) / o['PLL'], yn(o['k2']), o['clip']))
    print('H1417a (GLOWNA: Q > 0 i q_k > 0 w >= 99 % obiegow):')
    for o in R:
        if not o['k1']: continue
        v = yn(o['a']) if o['k2'] else 'NIEROZSTRZYGNIETE (K2)'
        print('  %-5s %s %-10s P_LL %.6e  G_EM %+.6e  dU %+.6e  Q %+.6e  zwrot pola EM 1-Q/P_LL %+.4e  q_k>0 %.4f -> %s' %
              (o['var'], o['state'], CHN[o['ch']], o['PLL'], -o['sWEM'], o['dU'], o['Q'], o['ret'], o['fpos'], v))
    print('H1417a: %s' % yn(all(o.get('a', False) for o in R)))
    print('H1417t (tau_acc = E_gamma / (Q/T), konto 1404, wodor 2P; pomiar tau_2p = 1,600(4) ns):')
    tv = []
    for o in R:
        if o['state'] != '2P' or not o['k1']: continue
        if o['ch'].startswith('H'):
            ok = abs(math.log(o['tau'] / TAU2P)) <= math.log(2)
            if o['var'] == 'konto': tv.append(ok)
            tag = ('-> ' + yn(ok)) if o['var'] == 'konto' else '(raport, bez werdyktu)'
            print('  %-5s %-10s E_gamma %.6f Ha  moc Q/T %.6e Ha/j.a.  tau_acc %.4e j.a. = %.4f ns  stosunek do pomiaru %.3f %s' %
                  (o['var'], CHN[o['ch']], o['Eg'], o['P'], o['tau'] / AU_S, o['tau'] * 1e9, o['tau'] / TAU2P, tag))
        else:
            print('  %-5s %-10s E_gamma %.6f Ha  moc Q/T %.6e Ha/j.a.  tau_acc %.4f ns  (teoria 3,19 ns, nie odniesienie: stosunek %.3f)' %
                  (o['var'], CHN[o['ch']], o['Eg'], o['P'], o['tau'] * 1e9, o['tau'] / TAU2P_PS_TH))
    print('H1417t: %s' % (yn(all(tv)) if len(tv) == 2 else 'NIEROZSTRZYGNIETE'))
    print('RAPORT (bez werdyktu):')
    for o in R:
        if not o['k1']: continue
        print('  %-5s %s %-10s okno %.0f j.a., %d obiegow; <E> %.9f Ha; Q na obieg %.4e Ha = %.4e |E| = %.4e MHz = %.4e ueV; W_N/Q %+.4f;'
              ' wahanie pola zwiazanego 1/rmin-1/rmax %.4e Ha = %.4e E_gamma' %
              (o['var'], o['state'], CHN[o['ch']], o['Tw'], o['n'], o['Emean'], o['qcyc'], o['qcyc'] / abs(o['Emean']), o['qcyc'] * HA_MHZ,
               o['qcyc'] * HA_UEV, o['sWN'] / o['Q'] if o['Q'] != 0 else float('nan'), o['swing'], o['swing'] / o['Eg']))

if __name__ == '__main__':
    main()
