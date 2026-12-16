# Audit 1098 POST HOC: recoil.  Thomas-BMT with a finite proton mass (c2 of section-957): spin-orbit level = mu^2 / (n^3 C^2 <L>) s [(g - 1)/2 M1/MT + g/2 M2/MT] x 2 / 2 M2,
# so the anomalous part goes with mu^2, while the law (5) and AE() of ana1097 use mu^1: ratio mu = 1 - 5.4e-4.  Compared with the J change read from the runs (REF as in ana1098.py).
import io, contextlib, os
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ana1098.py'); s = open(P).read()
__file__ = P
with contextlib.redirect_stdout(io.StringIO()): exec(s)
for a, (L, sg, nm, t) in ST.items():
    for q in (2, 1):
        for ch in ('F0', 'F1'):
            f = 1 if q == 2 else (L - sg) / L; full = AE(2, L, sg) / a_e * -.5 * f; dj = E[q, a, ch, 'x'][1] + AE(2, L, sg) * mu   # run: phase at g = 1 (archive a_e phase added back)
            pr(f"{nm} {ch} AEPSI {q}: faza g = 1 z biegu {dj:+.3f} MHz | wzor z mu {full:+.3f} (roznica {dj - full:+.3f}) | z mu^2 {full * mu:+.3f} (roznica {dj - full * mu:+.3f})")
pr(f"linia 2P (a_e): poprawka mu^2 zamiast mu {(AE(2, 2., .5) - AE(2, 1., -.5)) * (mu - 1):+.4f} MHz; 3D: {(AE(3, 3., .5) - AE(3, 2., -.5)) * (mu - 1):+.4f} MHz")
