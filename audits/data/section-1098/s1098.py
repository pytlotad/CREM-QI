# Audit 1098 POST HOC: S states, dependence on a (both signs) and on C of shift / law; window centred on the a = 0 level; R0F (start radius c / R0F) varied.
import dp1098 as d
for n in (2, 3):
    law = .5 / (n ** 3 * .5)
    for a in (.001, .01, .1, .5, -.001, -.01, -.05, -.1, -.2, -.5):
        o = []
        for C in (137., 548.):
            for f in (25, 40): d.R0F = f; u = 1 / C ** 2; D0 = d.ES(n, 1., C); o.append((d.level(n, -1, C, a, D0, 6 * abs(a) * law * u) - D0) / (a * law * u))
        print(f'{n}S a {a:+.3f}: przesuniecie / prawo  C 137: {o[0]:.5f} ({o[1]:.5f})  C 548: {o[2]:.5f} ({o[3]:.5f})', flush=True)
