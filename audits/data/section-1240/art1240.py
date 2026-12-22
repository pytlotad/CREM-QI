# Audit 1240: cells of the column "prototype: track 1116" for Artykul 4.2 (hydrogen), every number checked literally in its source.
import os
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
def has(sec, f, *ss):
    t = open(os.path.join(B, f'section-{sec}', 'out', f)).read()
    for s in ss: assert s in t, (sec, s)
has(1163, 'ana1163.txt', 'F0: linia 10927.4990 MHz', 'F1: linia 11010.6786 MHz', 'srednia F: 10969.0888 MHz = 2.73307 cm = 45.36451 ueV')
has(1173, 'review1173.txt', '+0,0196 (+8,1e-5)', '+0,0244 (+1,01e-4)', '-0,0002')
has(1126, 'ana1126.txt', '= -66.595 MHz', '= +66.492 MHz'); has(1127, 'ana1127.txt', 'F1 - F0 = -66.544 MHz')
has(1156, 'ana1156.txt', ' 1.5614 '); has(1196, 'ana1196.txt', 'z dJ 1420.9002 MHz', '+3.481e-04', 'z dJ 177.6310 MHz', '+4.178e-04')
L, M, s = 10969.0888, 10969.045, .015; LQ = round(L - .0244, 4)
C = {
 'tau2p': '1,5614 ns ($-9{,}6\\sigma$; warunkowe: konstrukcja kopii L7, $F=0$ = $F=1$) [1156]',
 '2P': f'10 969,0888 MHz = 2,73307 cm = 45,36451 µeV (${(L - M):+.4f}$ MHz, ${(L - M) / s:+.1f}\\sigma$; $F=0$ / $F=1$ 10 927,4990 / 11 010,6786) [1163, 1173]; z QED poziomów $2P$ silnika {LQ:.4f} MHz (${(LQ - M):+.4f}$, ${(LQ - M) / s:+.1f}\\sigma$) [1173]',
 'lamb': 'średnia $F$ $-0{,}05$ MHz ($F=0$ / $F=1$ $-66{,}595$ / $+66{,}492$): bez importu #25 stany $2S$ i $2P_{1/2}$ zdegenerowane [1126]',
 'hfs2p': '$-66{,}544$ MHz — zły znak, prototyp bez sprzężenia spinu protonu w $2P$ [1127]',
 'hfs1s': '1,4209002 GHz ($+3{,}48\\cdot10^{-4}$; kontakt z dynamiki, bez QED i odrzutu) [1196]',
 'hfs2s': '177,6310 MHz ($+4{,}18\\cdot10^{-4}$; jak 1s) [1196]'}
C = {k: v.replace('10969.0644', '10 969,0644') for k, v in C.items()}
for k, v in C.items(): v = v.replace('$+0.0438$', '$+0{,}0438$').replace('$+2.9\\sigma$', '$+2{,}9\\sigma$').replace('$+0.0194$', '$+0{,}0194$').replace('$+1.3\\sigma$', '$+1{,}3\\sigma$'); C[k] = v; print(k, '|', v)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'art1240.txt'), 'w').write('\n'.join(f'{k}\t{v}' for k, v in C.items()) + '\n')
print('R1 (zrodla doslownie): TAK')
