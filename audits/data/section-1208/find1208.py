# Audit 1208: in-scope occurrences of Ps results possibly carrying the S-state deficit of line 923 (no runs).
# Scope: Model.md block from "**Bilans prototypu pola lokalnego" to the end of the import table after "**Importy prototypu w najmniejszej
# postaci" (first blank line after the table), and all of Artykul.md.  Historical audit records (rows / paragraphs / list items of single
# audits) are out of scope.  Hit: line mentions Ps / pozyton AND (a reference to an audit 906-966 OR a number 0,84-0,87x / 0,917 / 0,98x).
import os, re, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t)
M = open(os.path.join(R, 'Model.md'), encoding='utf-8').read().splitlines()
a = [i for i, l in enumerate(M) if l.startswith('**Bilans prototypu pola lokalnego')][0]
b = [i for i, l in enumerate(M) if l.startswith('**Importy prototypu w najmniejszej postaci')][0]
t0 = next(i for i in range(b, len(M)) if M[i].startswith('|')); e = next(i for i in range(t0, len(M)) if not M[i].startswith('|'))
A = open(os.path.join(R, 'Artykul.md'), encoding='utf-8').read().splitlines()
def hits(lines, lo, hi, fn):
    n = 0
    for i in range(lo, hi):
        l = lines[i]
        if not re.search(r'Ps|pozyton', l): continue
        refs = sorted({int(x) for x in re.findall(r'(?<![\d,.])(9[0-6]\d)(?![\d,])', l) if 906 <= int(x) <= 966})
        nums = re.findall(r'0(?:,|\{,\})(?:8[4-7]\d*|917|98\d*)', l)
        if not refs and not nums: continue
        flag = bool(re.search(r'120[2-8]', l)); n += 1
        P(f'{fn}:{i + 1} dl {len(l)} refs {refs} liczby {nums[:6]} odwolanie 1202-1208 {"T" if flag else "N"} | {l[:150]}')
    return n
P(f'zakres Model.md: linie {a + 1}-{e} ; Artykul.md: calosc ({len(A)} linii)')
n = hits(M, a, e, 'Model.md') + hits(A, 0, len(A), 'Artykul.md'); P(f'trafien: {n}')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', sys.argv[1] if len(sys.argv) > 1 else 'find1208.txt'), 'w').write('\n'.join(OUT) + '\n')
