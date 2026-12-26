"""usage: summarise.py out1.jsonl ...   tables per resolution and arm"""
import json, sys, numpy as np
from collections import defaultdict
D = defaultdict(list)
for f in sys.argv[1:]:
    for l in open(f):
        j = json.loads(l); D[j['cut'], j['arm'].rstrip('01')].append((np.array(j['r']), j['chance'], j['id']))
def ci(k, n, z=1.96):
    p = k/n; c = (p+z*z/2/n)/(1+z*z/n); h = z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n); return '%.0f-%.0f' % (100*max(0, c-h), 100*min(1, c+h))
print('%4s %-9s %3s %8s %-9s %8s %6s %6s %6s' % ('cut', 'arm', 'n', 'best-of', '(95%)', 'single', 'medbst', 'medsgl', 'chance'))
for cut in (2.0, 1.2):
    for a in ('measured', 'calc', 'random', 'shuffled', 'flat', 'negative'):
        v = D.get((cut, a))
        if not v: continue
        b = np.array([r.max() for r, _, _ in v]); s = np.array([r[:, -1] for r, _, _ in v]); c = np.array([x for _, x, _ in v])
        print('%4.1f %-9s %3d %7.0f%% %-9s %7.0f%% %6.2f %6.2f %5.0f%%' % (cut, a, len(v), 100*(b > .8).mean(), ci((b > .8).sum(), len(b)), 100*(s > .8).mean(), np.median(b), np.median(s), 100*(c > .8).mean()))
