# Audit 946 POST HOC (po wynikach): linia 1S-2S z Darwinem z dynamiki -- poprawiona podmiana.
# ana946 (wg preregu) odejmowal cale I = F_eng - F_cl, a I zawiera oprocz importu 17 (Darwin + kontakt orbita-orbita) takze Lamba / odrzut.
# Tu podmieniamy tylko import 17: nu_dyn = nu(923) - s^2 (dE_c(2S) - dE_c(1S)) + s^2 (dE(2S) - dE(1S)); rozklad I - dE_c per stan.
import os, io, contextlib
D946 = os.path.dirname(os.path.abspath(__file__))
with contextlib.redirect_stdout(io.StringIO()): exec(open(os.path.join(D946, 'ana946.py')).read())
P = lambda *a: print(*a, flush=True)
P("=== POST946: I = F_eng - F_cl wobec importu 17 dE_c (silnik, wodor Z) ===")
for n in (1, 2):
    k = f"n{n}_L1"; I = EA['H']['F_' + k] - EB['H']['F_' + k]; dc = s2 * R[('Z', n)]['dEc'] * HA_MHZ if 'dEc' in R[('Z', n)] else None
    P(f"  {n}S: I {I:+,.3f} MHz" + (f" | s^2 dE_c {dc:+,.3f} MHz | I - dE_c {I - dc:+,.3f} MHz = {MZ2E(I - dc):+.3f} ueV" if dc is not None else ''))
P("=== POST946: linia 1S-2S, podmiana tylko importu 17 ===")
for ch in HCH:
    R00 = {n: lq('B', ch, n, 'R0') for n in (1, 2)}
    def part(n):
        k = f"n{n}_L1"; Fe, Fc = EA['H']['F_' + k], EB['H']['F_' + k]; u = EA['H'][U[ch] + '_' + k] if U[ch] else 0.0
        return s2 * R00[n] * HA_MHZ + Fe + u - Fc
    nu = 0.75 * EA['H']['binding_MHz'] + part(2) - part(1); m = MEAS[ch]
    d = {n: s2 * (R[(ch, n)]['dE'] - R[(ch, n)]['dEc']) * HA_MHZ for n in (1, 2)}
    nun = nu + d[2] - d[1]
    P(f"  {ch:3s}: dE - dE_c 1S {d[1]:+,.3f} MHz ({MZ2E(d[1]):+.4f} ueV), 2S {d[2]:+,.3f} MHz ({MZ2E(d[2]):+.4f} ueV); zmiana linii {d[2] - d[1]:+,.3f} MHz = {MZ2E(d[2] - d[1]):+.4f} ueV")
    for lab, v in (('import (923)', nu), ('dynamika', nun)):
        P(f"       {lab:12s}: {v:,.3f} MHz = {2.99792458e11 / v:.6f} nm = {v / HA_MHZ * HA_EV:.8f} eV; wobec Parthey 2011 {v - m:+,.3f} MHz = {(v - m) / m:+.3e} = {MZ2E(v - m):+.3f} ueV")
